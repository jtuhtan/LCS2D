"""Four LCS diagnostics of the coastal cape-and-bay field, side by side.

Writes ``docs/img/coastal_diagnostics.png``: forward FTLE (repelling
LCS), the arclength Lagrangian descriptor, the trajectory rotation
average TRA-bar, and the stochastic-sensitivity length scale S_v with
its robust set, all for a 12 h window over the same seeds.

Run from the repository root (about a minute with Numba)::

    python examples/make_diagnostics_figure.py [out_dir]
"""

from __future__ import annotations

import os
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
from matplotlib.colors import LinearSegmentedColormap  # noqa: E402

import lcs2d  # noqa: E402
from lcs2d.fields import _coastline  # noqa: E402

OUT_DIR = sys.argv[1] if len(sys.argv) > 1 else "docs/img"
WINDOW = (0.0, 15.0, 0.0, 7.0)  # x0, x1, y0, y1 of the view [km]
RES = 0.04          # seed spacing [km]
T = 12.0            # integration time [h]
H = 0.05            # spatial resolution of the field [km]
V_R = 0.036         # velocity uncertainty [km/h] = 1 cm/s, 10% of the current
L_ROBUST = 0.5      # robust-set length scale [km]

# TalTech night palette (as in the other showcase figures)
PAGE = "#120F26"
MAGENTA = "#E4067E"
LIGHT_BLUE = "#4DBED2"
GREY_2 = "#DADAE4"
LAND = "#252049"
SHORE = "#9396B0"
INK = "#f2f1f8"
INK_2 = "#b6b4cd"


def ramp(color: str) -> LinearSegmentedColormap:
    return LinearSegmentedColormap.from_list(color, [PAGE, color, "#ffffff"])


def crop(result: lcs2d.LCSResult, values: np.ndarray):
    x0, x1, y0, y1 = WINDOW
    i = (result.x >= x0) & (result.x <= x1)
    j = (result.y >= y0) & (result.y <= y1)
    return result.x[i], result.y[j], values[np.ix_(j, i)]


def main() -> None:
    field = lcs2d.coastal_bay()
    print(field.summary(), flush=True)
    kw = dict(res=RES, margin=0.0)
    ftle = lcs2d.ftle_field(field, t=T, **kw)
    ld = lcs2d.lagrangian_descriptor_field(field, tau=T, **kw)
    traj = lcs2d.trajectory_diagnostics_field(field, t=T, **kw)
    s2 = lcs2d.stochastic_sensitivity_field(field, t=T, h=H, v_r=V_R, **kw)
    robust = lcs2d.robust_set(s2, L_ROBUST)
    print(f"robust set at {L_ROBUST} km: {robust.mean():.1%} of seeds")

    xs = np.linspace(WINDOW[0], WINDOW[1], 600)
    coast = _coastline(xs)
    panels = [
        ("a", "Forward FTLE  (repelling LCS)", ftle, ftle.values,
         ramp(MAGENTA), "1/h"),
        ("b", "Lagrangian descriptor M  (arclength, ±12 h)", ld, ld.values,
         ramp(GREY_2), "km"),
        ("c", "Trajectory rotation average TRA-bar", traj["tra_bar"],
         traj["tra_bar"].values, ramp(LIGHT_BLUE), "rad/h"),
        ("d", f"Stochastic sensitivity S_v, robust set S_v < {L_ROBUST} km",
         s2, np.log10(s2.extra["s_v"]), ramp(LIGHT_BLUE), "log10 km"),
    ]

    fig, axes = plt.subplots(2, 2, figsize=(13, 6.6), facecolor=PAGE)
    for ax, (letter, title, res, vals, cmap, unit) in zip(axes.ravel(),
                                                          panels):
        x, y, v = crop(res, vals)
        sea = y[:, None] >= _coastline(x)[None, :]
        v = np.where(sea, v, np.nan)
        lo, hi = np.nanpercentile(v, [2, 99])
        ax.set_facecolor(PAGE)
        im = ax.pcolormesh(x, y, v, cmap=cmap, vmin=lo, vmax=hi,
                           shading="auto", rasterized=True)
        if letter == "d":
            _, _, rob = crop(res, robust.astype(float))
            ax.contour(x, y, np.where(sea, rob, 0.0), levels=[0.5],
                       colors=[MAGENTA], linewidths=1.0)
        ax.fill_between(xs, 0.0, coast, color=LAND, zorder=3)
        ax.plot(xs, coast, color=SHORE, lw=0.8, zorder=4)
        ax.set_xlim(WINDOW[0], WINDOW[1])
        ax.set_ylim(WINDOW[2], WINDOW[3])
        ax.set_aspect("equal")
        ax.set_title(f"{letter}   {title}", color=INK, loc="left",
                     fontsize=10.5, fontweight="bold")
        ax.tick_params(colors=INK_2, labelsize=8)
        for spine in ax.spines.values():
            spine.set_color(INK_2)
        cb = fig.colorbar(im, ax=ax, fraction=0.025, pad=0.015)
        cb.set_label(unit, color=INK_2, fontsize=8)
        cb.ax.tick_params(colors=INK_2, labelsize=7)
        cb.outline.set_edgecolor(INK_2)
    for ax in axes[1]:
        ax.set_xlabel("x  [km]", color=INK_2, fontsize=9)
    for ax in axes[:, 0]:
        ax.set_ylabel("y  [km]", color=INK_2, fontsize=9)
    fig.tight_layout()
    os.makedirs(OUT_DIR, exist_ok=True)
    out = os.path.join(OUT_DIR, "coastal_diagnostics.png")
    fig.savefig(out, dpi=110, facecolor=PAGE)
    print(f"written: {out}")


if __name__ == "__main__":
    main()
