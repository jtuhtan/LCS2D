"""Command-line interface: drive every LCS computation from the shell.

Run ``lcs2d --help`` (or ``python -m lcs2d --help``) for the command
list, and ``lcs2d <command> --help`` for the options of each command.

A typical first session::

    lcs2d gyre -o gyre.npz            # make the double-gyre test field
    lcs2d coast -o coast.npz          # ... or the coastal cape-and-bay field
    lcs2d ftle gyre.npz --t 10 -o out/ftle_fwd
    lcs2d fsle gyre.npz --t-max 40 -o out/fsle
    lcs2d s2 gyre.npz --t 10 -o out/s2         # stochastic sensitivity
    lcs2d ld gyre.npz --tau 10 -o out/ld       # Lagrangian descriptor
    lcs2d traj gyre.npz --t 10 -o out/traj     # TSE-bar / TRA-bar fields
    lcs2d tracks tracks.csv -o out/tracks      # TSE / TRA of observed tracks

Unsteady (time-resolved) fields::

    lcs2d gyre --unsteady -o ugyre.npz         # Shadden et al. (2005) gyre
    lcs2d ftle ugyre.npz --t 10 --t0 5 -o out/f
    lcs2d ftle-series ugyre.npz --t 10 --t0-start 0 --t0-end 20 \
        --t0-step 1 -o out/series
    lcs2d ftle "piv/frame_*.txt" --frame-dt 0.01 --t 0.5 -o out/piv
    lcs2d selftest                    # verify the install end to end
"""

from __future__ import annotations

import argparse
import os
import sys
import time

import numpy as np

from . import __version__
from ._kernels import NUMBA_AVAILABLE
from .advect import advect, resolve_backend
from .fields import (UnsteadyField, VelocityField, coastal_bay,
                     double_gyre, unsteady_double_gyre)
from .fsle import fsle_field
from .ftle import ftle_field, ftle_series
from .io import load_field, load_frames
from .result import LCSResult
from .sensitivity import robust_set, stochastic_sensitivity_field
from .trajectory import (lagrangian_descriptor_field, track_diagnostics,
                         trajectory_diagnostics_field)


# ---------------------------------------------------------------------------
# small helpers
# ---------------------------------------------------------------------------

def _say(args, *msg) -> None:
    if not args.quiet:
        print(*msg)


def _ensure_parent(path: str) -> None:
    parent = os.path.dirname(os.path.abspath(path))
    os.makedirs(parent, exist_ok=True)


def _load(args):
    mat_vars = tuple(s.strip() for s in args.mat_vars.split(","))
    if len(mat_vars) not in (4, 5):
        sys.exit("error: --mat-vars needs 4 comma-separated names "
                 "(x,y,u,v), or 5 (x,y,u,v,t) for an unsteady .mat")
    bounds = "hold" if args.hold_ends else "raise"
    try:
        if args.frame_dt is not None:
            field = load_frames(args.field, frame_dt=args.frame_dt,
                                t_start=args.t_start,
                                grid_res=args.grid_res,
                                mat_vars=mat_vars, time_bounds=bounds)
        else:
            field = load_field(args.field, grid_res=args.grid_res,
                               mat_vars=mat_vars, time_bounds=bounds)
    except Exception as exc:  # present file/format problems politely
        sys.exit(f"error loading {args.field}: {exc}")
    _say(args, field.summary())
    _say(args, "")
    return field


def _save_result(args, result: LCSResult, out: str | None = None) -> None:
    out = out or args.out
    _ensure_parent(out)
    written = []
    result.save_npz(out + ".npz")
    written.append(out + ".npz")
    if not args.no_csv:
        result.save_csv(out + ".csv")
        written.append(out + ".csv")
    if not args.no_plot:
        from .plots import plot_result
        plot_result(result, out + ".png", cmap=args.cmap)
        written.append(out + ".png")
    _say(args, "")
    _say(args, result.summary())
    _note_exited(args, result)
    _say(args, "")
    _say(args, "written:")
    for path in written:
        _say(args, f"  {path}")


def _note_exited(args, result: LCSResult) -> None:
    n = result.params.get("n_exited", 0)
    if n:
        frac = n / result.values.size
        _say(args, f"note: {n} seeds ({frac:.1%}) had a particle reach the "
                   f"domain edge, where particles freeze; their values "
                   f"describe the boundary, not the flow (flagged in "
                   f"extra_exited of the .npz; use --margin to keep seeds "
                   f"inside, or --on-exit nan for FTLE to blank them)")


def _add_field_arg(p: argparse.ArgumentParser) -> None:
    p.add_argument("field",
                   help="velocity-field file (.npz, .csv/.txt/.dat with "
                        "x,y,u,v columns, or .mat), or with --frame-dt a "
                        "quoted glob of per-frame files")
    p.add_argument("--grid-res", type=float, default=None,
                   help="grid spacing used when resampling scattered "
                        "input (default: automatic)")
    p.add_argument("--mat-vars", default="x,y,u,v",
                   help="for .mat input: comma-separated names of the "
                        "x,y,u,v variables, plus t for an unsteady file "
                        "(default: %(default)s)")
    p.add_argument("--frame-dt", type=float, default=None,
                   help="treat FIELD as a glob of per-frame files this far "
                        "apart in time (an unsteady field)")
    p.add_argument("--t-start", type=float, default=0.0,
                   help="time of the first frame with --frame-dt "
                        "(default: %(default)s)")
    p.add_argument("--hold-ends", action="store_true",
                   help="unsteady fields: freeze the first/last frame "
                        "beyond the recording instead of refusing")


def _add_common_lcs_args(p: argparse.ArgumentParser) -> None:
    p.add_argument("--t0", type=float, default=None,
                   help="start time in an unsteady field (default: first "
                        "frame forward, last frame backward)")
    p.add_argument("--dt", type=float, default=None,
                   help="advection time step (default: CFL-based - one "
                        "grid cell per step for ftle, half a cell for "
                        "fsle, where dt sets the tau resolution)")
    p.add_argument("--res", type=float, default=None,
                   help="seed-grid spacing (default: the velocity grid "
                        "spacing)")
    p.add_argument("--margin", type=float, default=0.0,
                   help="inset seeds this far from the domain edge "
                        "(default: 0; useful for resampled scattered data)")
    p.add_argument("--integrator", choices=("rk4", "euler"), default="rk4",
                   help="time integrator (default: rk4; euler reproduces "
                        "the legacy MATLAB scheme)")
    p.add_argument("--backend", choices=("auto", "numpy", "numba"),
                   default="auto",
                   help="compute backend (default: auto = numba when "
                        "installed)")
    p.add_argument("-o", "--out", default="lcs_out",
                   help="output prefix; writes <out>.npz, <out>.csv and "
                        "<out>.png (default: %(default)s)")
    p.add_argument("--no-plot", action="store_true",
                   help="skip the PNG plot")
    p.add_argument("--no-csv", action="store_true",
                   help="skip the CSV table")
    p.add_argument("--cmap", default=None,
                   help="matplotlib colormap for the plot")


# ---------------------------------------------------------------------------
# commands
# ---------------------------------------------------------------------------

def cmd_gyre(args) -> None:
    if args.unsteady:
        field = unsteady_double_gyre(
            nx=args.nx, ny=args.ny, amplitude=args.amplitude,
            epsilon=args.epsilon, omega=args.omega, t_end=args.t_end,
            frame_dt=args.frame_dt)
    else:
        field = double_gyre(nx=args.nx, ny=args.ny,
                            amplitude=args.amplitude)
    _write_field(args, field)


def cmd_coast(args) -> None:
    _write_field(args, coastal_bay(res=args.res, current=args.current))


def _write_field(args, field) -> None:
    if not args.out.lower().endswith(".npz"):
        args.out += ".npz"  # what np.savez would silently do anyway
    _ensure_parent(args.out)
    field.save(args.out)
    _say(args, field.summary())
    _say(args, "")
    _say(args, f"written:\n  {args.out}")
    if args.plot:
        from .plots import plot_velocity
        png = os.path.splitext(args.out)[0] + ".png"
        plot_velocity(field, png)
        _say(args, f"  {png}")


def cmd_info(args) -> None:
    field = _load(args)
    if field.max_speed() > 0.0:
        _say(args, f"suggested dt (CFL 0.5): {field.cfl_dt():.6g}")
    else:
        _say(args, "warning: the field has zero velocity everywhere, so "
                   "there is nothing to advect (check units and masking)")
    if args.plot:
        png = os.path.splitext(args.field)[0] + "_field.png"
        from .plots import plot_velocity
        plot_velocity(field, png)
        _say(args, f"written:\n  {png}")


def cmd_ftle(args) -> None:
    field = _load(args)
    t = -abs(args.t) if args.backward else args.t
    tic = time.perf_counter()
    result = ftle_field(field, t=t, dt=args.dt, res=args.res,
                        delta=args.delta, margin=args.margin,
                        integrator=args.integrator, backend=args.backend,
                        on_exit=args.on_exit, t0=args.t0)
    toc = time.perf_counter() - tic
    n_seeds = result.values.size
    _say(args, f"FTLE: {n_seeds} seeds x 5 particles advected in "
               f"{toc:.2f} s ({resolve_backend(args.backend)} backend)")
    _save_result(args, result)


def cmd_fsle(args) -> None:
    field = _load(args)
    t_max = -abs(args.t_max) if args.backward else args.t_max
    tic = time.perf_counter()
    result = fsle_field(field, t_max=t_max, dt=args.dt, res=args.res,
                        delta=args.delta, alpha=args.alpha,
                        margin=args.margin, integrator=args.integrator,
                        backend=args.backend, t0=args.t0)
    toc = time.perf_counter() - tic
    _say(args, f"FSLE: {result.values.size} seeds x 5 particles in "
               f"{toc:.2f} s ({resolve_backend(args.backend)} backend)")
    never = result.params["n_never_separated"]
    if never:
        _say(args, f"note: {never} seeds never reached the separation "
                   f"threshold within t_max (lambda set to 0 there — "
                   f"increase --t-max to probe them)")
    _save_result(args, result)


def cmd_s2(args) -> None:
    field = _load(args)
    t = -abs(args.t) if args.backward else args.t
    tic = time.perf_counter()
    result = stochastic_sensitivity_field(
        field, t=t, dt=args.dt, res=args.res, delta=args.delta,
        margin=args.margin, h=args.h, v_r=args.v_r,
        integrator=args.integrator, backend=args.backend, t0=args.t0)
    toc = time.perf_counter() - tic
    _say(args, f"S2: {result.values.size} seeds x 5 particles in "
               f"{toc:.2f} s ({resolve_backend(args.backend)} backend)")
    if args.robust_length is not None:
        if args.h is None:
            sys.exit("error: --robust-length needs --h and --v-r")
        mask = robust_set(result, args.robust_length)
        result.extra["robust"] = mask
        _say(args, f"robust set (S_v < {args.robust_length:g}): "
                   f"{mask.mean():.1%} of seeds")
    _save_result(args, result)


def cmd_ld(args) -> None:
    field = _load(args)
    tic = time.perf_counter()
    result = lagrangian_descriptor_field(
        field, tau=args.tau, p=args.p, direction=args.direction,
        dt=args.dt, res=args.res, margin=args.margin,
        integrator=args.integrator, backend=args.backend, t0=args.t0)
    toc = time.perf_counter() - tic
    _say(args, f"LD: {result.values.size} seeds in {toc:.2f} s "
               f"({resolve_backend(args.backend)} backend)")
    _save_result(args, result)


def cmd_traj(args) -> None:
    field = _load(args)
    t = -abs(args.t) if args.backward else args.t
    tic = time.perf_counter()
    results = trajectory_diagnostics_field(
        field, t=t, dt=args.dt, res=args.res, margin=args.margin,
        integrator=args.integrator, backend=args.backend, t0=args.t0)
    toc = time.perf_counter() - tic
    _say(args, f"TSE / TSE-bar / TRA-bar: {results['tse'].values.size} "
               f"seeds in {toc:.2f} s "
               f"({resolve_backend(args.backend)} backend)")
    for kind, result in results.items():
        _save_result(args, result, out=f"{args.out}_{kind}")


def cmd_tracks(args) -> None:
    from .io import load_tracks
    try:
        cols = load_tracks(args.tracks, columns=args.columns)
    except Exception as exc:
        sys.exit(f"error loading {args.tracks}: {exc}")
    diag = track_diagnostics(**cols)
    n_tracks = diag["id"].size
    _say(args, f"{n_tracks} tracks, {int(diag['n'].sum())} samples")
    keys = ("id", "n", "t0", "t1", "x0", "y0", "x1", "y1", "tse",
            "tse_bar", "tra_bar", "arclength", "mean_speed")
    _ensure_parent(args.out)
    path = args.out + ".csv"
    ids = diag["id"]
    with open(path, "w", encoding="utf-8") as fh:
        fh.write(",".join(keys) + "\n")
        for k in range(n_tracks):
            row = [str(ids[k])] + [f"{diag[key][k]:.10g}" for key in keys[1:]]
            fh.write(",".join(row) + "\n")
    ok = np.isfinite(diag["tra_bar"])
    if ok.any():
        _say(args, f"TRA-bar  : median {np.median(diag['tra_bar'][ok]):.4g} "
                   f"rad/time")
        _say(args, f"TSE-bar  : median "
                   f"{np.median(diag['tse_bar'][ok]):.4g} 1/time")
    if (~ok).any():
        _say(args, f"note: {int((~ok).sum())} tracks too short (< 3 fixes) "
                   f"or with repeated time stamps: left blank")
    _say(args, f"written:\n  {path}")


def cmd_ftle_series(args) -> None:
    field = _load(args)
    t = -abs(args.t) if args.backward else args.t
    if args.t0_step <= 0.0:
        sys.exit("error: --t0-step must be positive")
    t0s = np.arange(args.t0_start, args.t0_end + 0.5 * args.t0_step,
                    args.t0_step)
    tic = time.perf_counter()
    result = ftle_series(field, t=t, t0s=t0s, dt=args.dt, res=args.res,
                         delta=args.delta, margin=args.margin,
                         integrator=args.integrator, backend=args.backend,
                         on_exit=args.on_exit)
    toc = time.perf_counter() - tic
    _say(args, f"FTLE series: {t0s.size} windows of {result.values[0].size} "
               f"seeds in {toc:.2f} s "
               f"({resolve_backend(args.backend)} backend)")
    _ensure_parent(args.out)
    written = [args.out + ".npz"]
    result.save_npz(args.out + ".npz")
    if not args.no_csv:
        result.save_csv(args.out + ".csv")
        written.append(args.out + ".csv")
    if not args.no_plot:
        from .plots import plot_series
        plot_series(result, args.out + ".gif", cmap=args.cmap)
        written.append(args.out + ".gif")
    _say(args, "")
    _say(args, result.summary())
    _note_exited(args, result)
    _say(args, "")
    _say(args, "written:")
    for path in written:
        _say(args, f"  {path}")


def cmd_advect(args) -> None:
    field = _load(args)
    from .ftle import seed_grid
    sx, sy = seed_grid(field, res=args.res, margin=args.margin)
    mx, my = np.meshgrid(sx, sy)
    tic = time.perf_counter()
    traj = advect(field, mx.ravel(), my.ravel(), t=args.t, dt=args.dt,
                  integrator=args.integrator, backend=args.backend,
                  record=True, save_every=args.save_every, t0=args.t0)
    toc = time.perf_counter() - tic
    _say(args, f"advected {mx.size} particles for t={args.t} in {toc:.2f} s "
               f"({traj.t.size} snapshots kept)")
    _ensure_parent(args.out)
    traj.save(args.out + ".npz")
    written = [args.out + ".npz"]
    if not args.no_plot:
        from .plots import plot_trajectories
        plot_trajectories(traj, args.out + ".png", field=field)
        written.append(args.out + ".png")
    _say(args, "written:")
    for path in written:
        _say(args, f"  {path}")


def cmd_selftest(args) -> None:
    """End-to-end verification on analytic flows.  Exit code 0 = healthy."""
    failures = []

    def check(label, ok, detail=""):
        status = "PASS" if ok else "FAIL"
        print(f"  [{status}] {label}" + (f"  ({detail})" if detail else ""))
        if not ok:
            failures.append(label)

    print(f"lcs2d {__version__} selftest")
    print(f"  numba available: {NUMBA_AVAILABLE}")
    print()

    # 1) saddle flow u=ax, v=-ay has uniform analytic FTLE = a
    a = 0.5
    x = np.linspace(-1.0, 1.0, 101)
    y = np.linspace(-1.0, 1.0, 101)
    mx, my = np.meshgrid(x, y)
    saddle = VelocityField(x, y, a * mx, -a * my, name="saddle")
    res = ftle_field(saddle, t=1.0, dt=0.01, res=0.1, margin=0.55,
                     backend="numpy")
    err = np.abs(res.values - a).max() / a
    check("FTLE matches analytic saddle-flow value", err < 1e-4,
          f"max relative error {err:.2e}")

    # 2) double gyre: forward-FTLE ridge sits on the separatrix x = 1
    # (the domain boundary is itself a separatrix streamline, so the
    # search is restricted to the interior)
    gyre = double_gyre(nx=201, ny=101)
    res = ftle_field(gyre, t=8.0, res=0.02, backend="numpy")
    inner = (res.x > 0.3) & (res.x < 1.7)
    ridge_x = res.x[inner][np.argmax(res.values[:, inner].mean(axis=0))]
    check("double-gyre FTLE ridge at x = 1", abs(ridge_x - 1.0) < 0.1,
          f"ridge found at x = {ridge_x:.3f}")
    check("FTLE field is finite", bool(np.isfinite(res.values).all()))

    # 3) numba and numpy agree
    if NUMBA_AVAILABLE:
        res_nb = ftle_field(gyre, t=8.0, res=0.02, backend="numba")
        diff = np.abs(res_nb.values - res.values).max()
        check("numba and numpy backends agree", diff < 1e-9,
              f"max abs difference {diff:.2e}")

    # 4) FSLE on the saddle: lambda ~ a at the probed scale
    res = fsle_field(saddle, t_max=20.0, dt=0.01, res=0.1, delta=0.01,
                     alpha=2.0, margin=0.55, backend="numpy")
    lam = res.values[np.isfinite(res.values) & (res.values > 0)]
    err = abs(np.median(lam) - a) / a
    check("FSLE matches analytic saddle-flow value", err < 0.05,
          f"median relative error {err:.2e}")

    # 5) stochastic sensitivity on the saddle: S2 = (e^{2aT} - 1) / (2a)
    res = stochastic_sensitivity_field(saddle, t=1.0, dt=0.01, res=0.1,
                                       margin=0.55, backend="numpy")
    exact = (np.exp(2.0 * a) - 1.0) / (2.0 * a)
    err = np.abs(res.values - exact).max() / exact
    check("stochastic sensitivity matches analytic saddle value",
          err < 1e-4, f"max relative error {err:.2e}")

    # 6) rigid rotation: TRA-bar = angular speed, TSE-bar = 0
    rot = VelocityField(x, y, -my, mx, name="rotation")
    diag = trajectory_diagnostics_field(rot, t=3.0, dt=0.01, res=0.1,
                                        margin=0.35, backend="numpy")
    ring = np.hypot(*np.meshgrid(diag["tra_bar"].x,
                                 diag["tra_bar"].y)) > 0.05
    err = np.abs(diag["tra_bar"].values[ring] - 1.0).max()
    check("TRA-bar equals the angular speed of a rigid rotation",
          err < 1e-6, f"max abs error {err:.2e}")

    # 7) unsteady: a saddle drifting at speed c, u = c + a (x - c t),
    # v = -a y, sampled as frames; linear in x and t, so the frame
    # interpolation is exact and so is the flow map
    c = 0.5
    xs = np.linspace(-1.0, 3.0, 81)
    ts = np.linspace(0.0, 2.0, 21)
    gx, gy = np.meshgrid(xs, y)
    uu = np.stack([c + a * (gx - c * tk) for tk in ts])
    vv = np.stack([-a * gy for _ in ts])
    drift = UnsteadyField(xs, y, ts, uu, vv, name="drifting saddle")
    p0x = np.array([0.1, -0.2, 0.3])
    p0y = np.array([0.2, 0.1, -0.3])
    ex, ey = advect(drift, p0x, p0y, t=1.5, t0=0.25, dt=0.005,
                    backend="numpy")
    exact_x = c * 1.75 + (p0x - c * 0.25) * np.exp(a * 1.5)
    exact_y = p0y * np.exp(-a * 1.5)
    err = max(np.abs(ex - exact_x).max(), np.abs(ey - exact_y).max())
    check("unsteady field: drifting saddle trajectories exact", err < 1e-6,
          f"max position error {err:.2e}")

    print()
    if failures:
        sys.exit(f"selftest FAILED: {', '.join(failures)}")
    print("selftest passed - the installation is healthy.")


# ---------------------------------------------------------------------------
# parser
# ---------------------------------------------------------------------------

def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        prog="lcs2d",
        description="Lagrangian coherent structures (FTLE, FSLE, "
                    "stochastic sensitivity, Lagrangian descriptors, "
                    "single-trajectory diagnostics) from steady and "
                    "unsteady 2D velocity fields and observed tracks.",
        epilog="Start with: lcs2d gyre -o gyre.npz && "
               "lcs2d ftle gyre.npz --t 10 -o ftle_out")
    parser.add_argument("--version", action="version",
                        version=f"lcs2d {__version__}")
    sub = parser.add_subparsers(dest="command", required=True)

    p = sub.add_parser("gyre", help="generate the double-gyre test field")
    p.add_argument("--nx", type=int, default=401)
    p.add_argument("--ny", type=int, default=201)
    p.add_argument("--amplitude", type=float, default=0.1,
                   help="streamfunction amplitude A (default: %(default)s)")
    p.add_argument("--unsteady", action="store_true",
                   help="the time-periodic double gyre of Shadden et al. "
                        "(2005), written as frames")
    p.add_argument("--epsilon", type=float, default=0.25,
                   help="unsteady: separatrix oscillation amplitude "
                        "(default: %(default)s)")
    p.add_argument("--omega", type=float, default=2.0 * np.pi / 10.0,
                   help="unsteady: angular frequency (default: 2 pi / 10)")
    p.add_argument("--t-end", type=float, default=30.0,
                   help="unsteady: last frame time (default: %(default)s)")
    p.add_argument("--frame-dt", type=float, default=0.25,
                   help="unsteady: time between frames "
                        "(default: %(default)s)")
    p.add_argument("-o", "--out", default="gyre.npz",
                   help="output .npz path (default: %(default)s)")
    p.add_argument("--plot", action="store_true",
                   help="also write a PNG of the field")
    p.set_defaults(func=cmd_gyre)

    p = sub.add_parser("coast",
                       help="generate the coastal cape-and-bay field "
                            "(km, km/h)")
    p.add_argument("--res", type=float, default=0.05,
                   help="grid spacing in km (default: %(default)s)")
    p.add_argument("--current", type=float, default=0.36,
                   help="alongshore current in km/h "
                        "(default: %(default)s, i.e. 0.1 m/s)")
    p.add_argument("-o", "--out", default="coast.npz",
                   help="output .npz path (default: %(default)s)")
    p.add_argument("--plot", action="store_true",
                   help="also write a PNG of the field")
    p.set_defaults(func=cmd_coast)

    p = sub.add_parser("info", help="describe a velocity-field file")
    _add_field_arg(p)
    p.add_argument("--plot", action="store_true",
                   help="write a PNG of the field next to the input file")
    p.set_defaults(func=cmd_info)

    p = sub.add_parser("ftle",
                       help="compute a finite-time Lyapunov exponent field")
    _add_field_arg(p)
    p.add_argument("--t", type=float, required=True,
                   help="integration time; use --backward (or a negative "
                        "value, e.g. --t=-10) for attracting LCS")
    p.add_argument("--backward", action="store_true",
                   help="integrate backward in time (attracting LCS)")
    p.add_argument("--delta", type=float, default=None,
                   help="auxiliary-particle offset (default: res/100)")
    p.add_argument("--on-exit", choices=("freeze", "nan"), default="freeze",
                   help="seeds whose particles reach the domain edge: keep "
                        "their (boundary-dominated) values, or blank them "
                        "(default: %(default)s)")
    _add_common_lcs_args(p)
    p.set_defaults(func=cmd_ftle)

    p = sub.add_parser("ftle-series",
                       help="FTLE over sliding windows of an unsteady "
                            "field (npz + csv + animated gif)")
    _add_field_arg(p)
    p.add_argument("--t", type=float, required=True,
                   help="window length (negative or --backward: "
                        "attracting LCS)")
    p.add_argument("--backward", action="store_true",
                   help="backward windows [t0 - |t|, t0]")
    p.add_argument("--t0-start", type=float, required=True,
                   help="first window start time")
    p.add_argument("--t0-end", type=float, required=True,
                   help="last window start time")
    p.add_argument("--t0-step", type=float, required=True,
                   help="spacing of window start times")
    p.add_argument("--delta", type=float, default=None,
                   help="auxiliary-particle offset (default: res/100)")
    p.add_argument("--on-exit", choices=("freeze", "nan"), default="freeze")
    _add_common_lcs_args(p)
    p.set_defaults(func=cmd_ftle_series)

    p = sub.add_parser("fsle",
                       help="compute a finite-size Lyapunov exponent field")
    _add_field_arg(p)
    p.add_argument("--t-max", type=float, required=True,
                   help="longest time to wait for the separation threshold")
    p.add_argument("--backward", action="store_true",
                   help="integrate backward in time")
    p.add_argument("--alpha", type=float, default=2.0,
                   help="separation ratio df/d0 (default: %(default)s)")
    p.add_argument("--delta", type=float, default=None,
                   help="initial separation d0 (default: res/2)")
    _add_common_lcs_args(p)
    p.set_defaults(func=cmd_fsle)

    p = sub.add_parser("s2",
                       help="compute the stochastic sensitivity S2 "
                            "(uncertainty of final position)")
    _add_field_arg(p)
    p.add_argument("--t", type=float, required=True,
                   help="integration time (negative = backward)")
    p.add_argument("--backward", action="store_true",
                   help="integrate backward in time")
    p.add_argument("--delta", type=float, default=None,
                   help="auxiliary-particle offset (default: res/100)")
    p.add_argument("--h", type=float, default=None,
                   help="spatial resolution of the data, for the length "
                        "scale S_v = sqrt(h v_r S2)")
    p.add_argument("--v-r", type=float, default=None,
                   help="velocity-uncertainty scale of the data")
    p.add_argument("--robust-length", type=float, default=None,
                   help="also store the robust set S_v < L (needs --h, "
                        "--v-r)")
    _add_common_lcs_args(p)
    p.set_defaults(func=cmd_s2)

    p = sub.add_parser("ld", help="compute a Lagrangian descriptor field")
    _add_field_arg(p)
    p.add_argument("--tau", type=float, required=True,
                   help="length of each integration window")
    p.add_argument("--p", type=float, default=None,
                   help="p-norm exponent in (0, 1]; omit for the "
                        "arclength descriptor")
    p.add_argument("--direction", choices=("both", "forward", "backward"),
                   default="both",
                   help="integration window(s) (default: %(default)s)")
    _add_common_lcs_args(p)
    p.set_defaults(func=cmd_ld)

    p = sub.add_parser("traj",
                       help="compute single-trajectory TSE, TSE-bar and "
                            "TRA-bar fields")
    _add_field_arg(p)
    p.add_argument("--t", type=float, required=True,
                   help="integration time (negative = backward)")
    p.add_argument("--backward", action="store_true",
                   help="integrate backward in time")
    _add_common_lcs_args(p)
    p.set_defaults(func=cmd_traj)

    p = sub.add_parser("tracks",
                       help="TSE / TSE-bar / TRA-bar of observed tracks "
                            "(drifters, tagged fish, PTV)")
    p.add_argument("tracks",
                   help="CSV/text table of fixes with columns id,t,x,y "
                        "(optionally u,v)")
    p.add_argument("--columns", default="id,t,x,y",
                   help="comma-separated column names (or 0-based "
                        "numbers) for id,t,x,y[,u,v] "
                        "(default: %(default)s)")
    p.add_argument("-o", "--out", default="tracks_diag",
                   help="output prefix; writes <out>.csv "
                        "(default: %(default)s)")
    p.set_defaults(func=cmd_tracks)

    p = sub.add_parser("advect",
                       help="advect a particle grid and save trajectories")
    _add_field_arg(p)
    p.add_argument("--t", type=float, required=True,
                   help="integration time (negative = backward)")
    p.add_argument("--dt", type=float, default=None,
                   help="advection time step (default: CFL-based)")
    p.add_argument("--res", type=float, default=None,
                   help="particle-grid spacing (default: velocity grid "
                        "spacing)")
    p.add_argument("--margin", type=float, default=0.0,
                   help="inset particles from the domain edge")
    p.add_argument("--integrator", choices=("rk4", "euler"), default="rk4")
    p.add_argument("--backend", choices=("auto", "numpy", "numba"),
                   default="auto")
    p.add_argument("--save-every", type=int, default=1,
                   help="record every Nth step (default: every step)")
    p.add_argument("--t0", type=float, default=None,
                   help="start time in an unsteady field")
    p.add_argument("-o", "--out", default="trajectories",
                   help="output prefix (default: %(default)s)")
    p.add_argument("--no-plot", action="store_true")
    p.set_defaults(func=cmd_advect)

    p = sub.add_parser("selftest",
                       help="verify the installation against analytic flows")
    p.set_defaults(func=cmd_selftest)

    for sp in sub.choices.values():
        sp.add_argument("--quiet", action="store_true",
                        help="suppress progress output")
    return parser


def main(argv=None) -> None:
    args = build_parser().parse_args(argv)
    try:
        args.func(args)
    except (ValueError, RuntimeError) as exc:
        # bad parameters or data: a one-line message, not a traceback
        sys.exit(f"error: {exc}")


if __name__ == "__main__":
    main()
