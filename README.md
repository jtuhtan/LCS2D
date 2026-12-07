# LCS2D

**Fast Lagrangian coherent structures (FTLE, FSLE, stochastic sensitivity,
Lagrangian descriptors and single-trajectory diagnostics) from steady and
time-resolved 2D velocity fields and observed tracks, in Python.**

![Streamlines, particles and FTLE around a cape and a bay: the baseline forms, then a ferry crosses from east to west and its wake reshapes the LCS](docs/img/coastal_ferry.gif)

*Transport barriers of a coastal residual circulation around a cape and a
bay: first the baseline forms, with forward FTLE (repelling LCS) in magenta
and backward FTLE (attracting LCS) in light blue; then a ferry crosses from
east to west and its wake lays down new ridges that the flow bends into the
bay gyre. Top: streamlines with particles drifting along them. Regenerate it
with `python examples/make_ferry_animation.py`; see
[the coastal example](#showcase-a-coastal-cape-and-bay) below.*

LCS2D takes a two-dimensional velocity field, steady or as a time series of
frames (new in 2.2), from a hydraulic or CFD model, PIV measurements, or an
analytic test case, and computes the standard
diagnostics used to find **Lagrangian coherent structures (LCS)**: the hidden
skeleton of transport barriers and mixing regions in a flow.

* **FTLE** — finite-time Lyapunov exponent fields, forward in time
  (repelling structures) and backward (attracting structures)
* **FSLE** — finite-size Lyapunov exponent fields, with separation times
* **Stochastic sensitivity S2** (new in 2.1) — how uncertain each
  particle's final position is under velocity noise, with the robust sets
  of Badza, Mattner and Balasuriya (2023): the regions whose LCS you can
  trust given your data's resolution and error
* **Lagrangian descriptors** (new in 2.1) — arclength and p-norm forms,
  forward, backward or both (Mancho et al. 2013; Aguilar-Sanjuan et
  al. 2021)
* **Single-trajectory diagnostics** (new in 2.1) — the quasi-objective
  trajectory stretching exponent (TSE, TSE-bar) and trajectory rotation
  average (TRA-bar) of Haller, Aksamit and Encinas-Bartos (2021) and
  Encinas-Bartos, Aksamit and Haller (2022), as fields *and* for observed
  tracks (drifters, tagged fish, PTV) with no velocity field at all
* **Particle advection** — bulk trajectory computation and export
* **Unsteady fields** (new in 2.2) — time-resolved frames (PIV recordings,
  model output) interpolated linearly in time; every diagnostic above takes
  a start time `t0`, and `ftle_series` / `lcs2d ftle-series` computes
  sliding windows. Frames load from a `.npz` or `.mat` stack or from a
  folder of per-frame files

Everything runs from the command line, writes plain `.npz` / `.csv` / `.png`
outputs, and is also usable as a Python library.

> **Looking for the old MATLAB code?** It lives on, deprecated but unchanged,
> in [`matlab/`](matlab/README.md). The Python engine reproduces its method
> (and fixes two numerical issues) at **~600× to ~20,000×** the speed — see
> [the migration guide](docs/migration_from_matlab.md).

## Installation

Python 3.10+ is required.

```bash
git clone https://github.com/jtuhtan/LCS2D.git
cd LCS2D
pip install -e .            # core (NumPy engine)
pip install -e .[fast]      # optional: adds Numba for the compiled engine
```

Then verify the installation against flows with known analytic answers:

```bash
lcs2d selftest
```

## Sixty-second tour

```bash
# 1. make the classic double-gyre test field (a .npz file)
lcs2d gyre -o gyre.npz        # or: lcs2d coast -o coast.npz (km, km/h)

# 2. compute a forward FTLE field (repelling LCS) ...
lcs2d ftle gyre.npz --t 10 -o out/ftle_fwd

# 3. ... and a backward one (attracting LCS)
lcs2d ftle gyre.npz --t 10 --backward -o out/ftle_bwd

# 4. compute an FSLE field
lcs2d fsle gyre.npz --t-max 40 -o out/fsle

# 5. advect a particle grid and keep the trajectories
lcs2d advect gyre.npz --t 10 --res 0.05 --save-every 10 -o out/traj

# 6. new in 2.1: uncertainty, descriptors, single-trajectory fields
lcs2d s2 gyre.npz --t 10 --h 0.005 --v-r 0.01 --robust-length 0.05 -o out/s2
lcs2d ld gyre.npz --tau 10 -o out/ld
lcs2d traj gyre.npz --t 10 -o out/traj      # _tse, _tse_bar, _tra_bar

# 7. observed tracks (CSV of id,t,x,y fixes): one row of TSE/TRA per track
lcs2d tracks fish_tracks.csv --columns fish,time,x,y -o out/tracks

# 8. new in 2.2: time-resolved fields
lcs2d gyre --unsteady -o ugyre.npz            # Shadden et al. (2005) gyre
lcs2d ftle ugyre.npz --t 15 --t0 5 -o out/uftle
lcs2d ftle-series ugyre.npz --t 15 --t0-start 0 --t0-end 10 --t0-step 0.5 -o out/series
lcs2d ftle "piv/frame_*.txt" --frame-dt 0.01 --t 0.5 -o out/piv   # PIV export
```

Each command prints a summary and writes `<out>.npz` (arrays), `<out>.csv`
(plain table for other tools), and `<out>.png` (a ready-made figure).
Run `lcs2d <command> --help` for all options.

**Your own data** goes in the same way — as a `.npz`, a four-column
`x y u v` text file (gridded *or* scattered), or a `.mat` file:

```bash
lcs2d info  myflow.csv           # sanity-check the field + suggested dt
lcs2d ftle  myflow.csv --t 30 -o out/myflow_ftle
```

See [Using your own data](docs/your_own_data.md) for formats and for how to
choose `--t`, `--res`, and friends.

## Showcase: a coastal cape and bay

`lcs2d.coastal_bay()` (or `lcs2d coast` on the command line) builds an
idealized coastal residual circulation in kilometres and km/h: a weak
eastward current (0.1 m/s) along a shore with a cape and a bay, plus the
counter-rotating eddy pair that tides leave on either side of a headland
(Zimmerman, 1981; Pingree and Maddock, 1977, off Portland Bill) and a gyre
over the bay. The eddies are vorticity patches and the streamfunction is
solved with the coast held at zero, so the shoreline is an exact streamline
and land is a no-flow mask, as in a hydraulic model.

In the animation at the top, the upper panel shows the streamlines of the instantaneous flow, with
particles drifting along them, and the lower panel the FTLE, which traces
what the streamlines only hint at. The magenta (repelling) and light-blue
(attracting) ridges meet at saddle points offshore and fence each eddy off
from the coastal current: particles caught in the bay gyre or in the cape's
lee eddy keep circling there, while those outside are carried past. The rings
inside each eddy are its shear. Particles that graze the shore slow down in
the land mask, which leaves the speckle along the coast; read near-shore
ridges with that in mind.

**A ferry passes.** The animation first lets the baseline LCS form over a
12 h integration time. Then a 200 m ferry at 15 knots crosses from east to
west, 4.6 km offshore over the bay gyre's saddle (the icon is drawn 2.5x
size; from its arrival the animation plays at half speed). Its flow is a moving dipole (the hull pushing water aside) plus a
self-propelled, momentumless wake: a propeller jet running aft, flanked by
water dragged forward, widening and decaying behind the ship. With the flow
now unsteady, each frame takes the FTLE over sliding 12 h windows, forward
over [t, t + 12 h] and backward over [t - 12 h, t]. Forward FTLE needs
the flow ahead of t, and taken literally that includes the ferry's future
course, so its track would light up before the ferry got there. The forward
run is therefore causal: it uses only what is known at t, the residual flow
and the wake already laid down (left to widen and decay), and not where the
ferry will go. Both the repelling and the attracting ridges of the wake
grow behind the ship, and over the following hours the residual flow bends
them and draws them into the bay gyre's separatrix. The streamlines bend around the hull and along
the wake while it lasts, then relax back to the baseline. Regenerate it with
`python examples/make_ferry_animation.py` (needs Numba, about 10 minutes).

The steady flow on its own is in
[`docs/img/coastal_lcs.gif`](docs/img/coastal_lcs.gif) (the LCS forming),
[`docs/img/coastal_bay.gif`](docs/img/coastal_bay.gif) (dye stripes and FTLE) and
[`docs/img/coastal_bay.png`](docs/img/coastal_bay.png) (streamlines and the
finished LCS).

**Four views of the same flow** (`python examples/make_diagnostics_figure.py`,
about 30 s with Numba): (a) forward FTLE, (b) the arclength Lagrangian
descriptor, (c) the trajectory rotation average, whose bright cores are the
three eddies, and (d) the stochastic-sensitivity length S_v for a 1 cm/s
velocity error, with the robust set (S_v < 0.5 km, inside the magenta line)
that leaves out the stretching separatrices where the FTLE ridges cannot be
trusted to that precision.

![Forward FTLE, Lagrangian descriptor, trajectory rotation average and stochastic sensitivity of the coastal cape-and-bay field](docs/img/coastal_diagnostics.png)

**Unsteady flow.** The time-periodic double gyre of Shadden et al. (2005),
given as frames like a PIV recording, shows the folded ridges that no steady
field produces: [`docs/img/unsteady_gyre_lcs.gif`](docs/img/unsteady_gyre_lcs.gif),
one period of 15-unit forward (magenta) and backward (light blue) FTLE windows,
from `python examples/make_unsteady_gyre_animation.py`.

The double gyre stays the reference test case: `lcs2d gyre`,
`examples/run_double_gyre.sh` and `examples/make_ftle_animation.py` (its
[FTLE formation GIF](docs/img/ftle_formation.gif)) are unchanged, and the
selftest and benchmarks still use it.

## Library use

```python
import numpy as np
import lcs2d

field  = lcs2d.double_gyre()                 # or lcs2d.coastal_bay(),
                                             # or lcs2d.load_field("my.csv")
result = lcs2d.ftle_field(field, t=10.0)     # LCSResult: .x, .y, .values

s2   = lcs2d.stochastic_sensitivity_field(field, t=10.0, h=0.005, v_r=0.01)
safe = lcs2d.robust_set(s2, length=0.05)     # boolean mask of trustworthy seeds
ld   = lcs2d.lagrangian_descriptor_field(field, tau=10.0)
diag = lcs2d.trajectory_diagnostics_field(field, t=10.0)  # "tse", "tse_bar", "tra_bar"
per_track = lcs2d.track_diagnostics(t, x, y, track_id=ids)  # observed tracks

flow = lcs2d.load_frames("piv/frame_*.txt", frame_dt=0.01)  # UnsteadyField
fwd  = lcs2d.ftle_field(flow, t=0.5, t0=0.2)  # forward window [0.2, 0.7]
ser  = lcs2d.ftle_series(flow, t=0.5, t0s=np.arange(0.0, 1.0, 0.05))
```

Seeds whose particles reach the domain edge freeze there, so their values
describe the boundary rather than the flow; every result flags them in
`extra["exited"]`, and `ftle_field(..., on_exit="nan")` blanks them.

## Performance

The legacy MATLAB scripts re-evaluated a scattered-data
(`TriScatteredInterp`) interpolant for every particle at every time step —
`advect.m`'s own comments call it "a major bottleneck". The Python engine
resamples the field onto a regular grid once, then advects **all particles
simultaneously** with vectorized bilinear sampling and RK4, optionally
compiled and parallelized by Numba.

Benchmark (`python benchmarks/benchmark.py`): FTLE of the double gyre,
401×201 grid, 5,151 seeds → 25,755 particles × 1,257 time steps, all three
measured in the same session on a Windows 11 laptop (Intel Core Ultra 5,
Python 3.11):

| implementation                                        |      time | speedup |
|-------------------------------------------------------|----------:|--------:|
| legacy-style scattered interp + Euler (extrapolated)¹  |    ~1.5 h |      1× |
| **lcs2d** NumPy backend (bilinear + RK4, vectorized)  |     9.4 s |   ~590× |
| **lcs2d** Numba backend (compiled, parallel)          |    0.30 s | ~18,500× |

¹ The legacy algorithm reproduced in Python (SciPy's Delaunay-based
`LinearNDInterpolator`, the equivalent of `TriScatteredInterp`), measured on
a subsample and extrapolated. And note the new engine does 4 velocity
samples per step (RK4) where the legacy code did 1 (Euler).

The table pins the time step for a like-for-like comparison; the *default*
FTLE pipeline additionally exploits RK4's accuracy to take one-grid-cell
steps (verified to ~10⁻⁴ against a 4×-finer step), which lands the full
double-gyre FTLE at **~0.14 s (Numba)** or **~5 s (NumPy)** end to end at
the benchmark's 0.02 seed spacing (5,151 seeds). The library default seeds
every velocity-grid node (0.005 spacing, 80,601 seeds, 16× more), which
took ~2 s with Numba and ~2.5 min with NumPy on the same laptop.
The kernels compile with fused multiply-add (`fastmath`); the NumPy and
Numba backends agree to ~10⁻¹³ in particle positions, enforced by the
tests.

## Documentation

| Document | What's inside |
|---|---|
| [Quickstart](docs/quickstart.md) | Install, first FTLE field, reading the outputs |
| [Using your own data](docs/your_own_data.md) | Input formats, parameter choice, troubleshooting |
| [Theory & numerics](docs/theory.md) | FTLE/FSLE, stochastic sensitivity, Lagrangian descriptors, TSE/TRA, unsteady fields, the auxiliary-grid method, integrator, references |
| [Changelog](CHANGELOG.md) | What changed in each version |
| [Migrating from MATLAB](docs/migration_from_matlab.md) | Script-by-script mapping, numerical differences |

For background on the original method and its application to environmental
flows, see: [Investigating Lagrangian Coherent Structures in Environmental
Flows](https://www.academia.edu/5643321/Investigating_Lagrangian_Coherent_Structures_in_Environmental_Flows)
and the [double-gyre video](https://www.youtube.com/watch?v=fs92NqIVIEM) made
with the original code.

## Testing

```bash
pip install -e .[dev]
pytest
```

The suite checks the engine against flows with exact analytic answers
(uniform strain, rigid rotation, uniform stream, a drifting saddle given as
frames: FTLE, FSLE, S2, TSE, TRA-bar and both Lagrangian descriptors),
checks second-order convergence of the time interpolation, verifies that a
steady field given as frames reproduces the steady results, and
enforces agreement between the NumPy and Numba backends to near machine
precision.

## License and contact

GPL-3.0-or-later, © Jeffrey A. Tuhtan (jtuhtan@gmail.com).
The original MATLAB implementation dates to 2013; the Python engine is
version 2.2.
