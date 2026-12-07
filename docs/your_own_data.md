# Using your own data

The whole point of LCS2D is to run on *your* velocity fields — river
reaches, fishways, PIV planes, coastal models. This page covers the input
formats, how to choose each parameter, and what to do when the result looks
wrong.

## What you need

1. x, y coordinates of points in a plane, and
2. the velocity components u, v at those points,

for a 2D flow, either **steady** (time-averaged or frozen) or as a
**time series of frames** (see [Time-resolved data](#time-resolved-data-piv-recordings-model-output)).
Units are up to you: if positions are in metres and velocities in m/s,
FTLE/FSLE come out in 1/s. (LCS of an unsteady flow computed from one
frozen snapshot or from the time mean are a common but real
approximation; with the frames you no longer need it.)

## Input formats

**Text (`.csv`, `.txt`, `.dat`, `.xyz`)** — the first four columns are
`x y u v`, comma- or whitespace-separated; `#` comments, a single header
row and extra trailing columns are fine:

```
x,y,u,v
0.00,0.00,0.012,-0.034
0.05,0.00,0.015,-0.031
...
```

If the rows form a complete regular grid (every node exactly once) it is
used exactly as given; a `NaN` in `u` or `v` stays a masked no-flow node
of that grid.
Otherwise the points are treated as **scattered** and linearly resampled
onto a regular grid once, at spacing `--grid-res` (default: automatic,
about one grid node per sample). This replaces the old
`TriScatteredInterp` workflow — the expensive triangulation happens once,
not at every time step.

**MATLAB (`.mat`)** — provide the variable names if they differ from
`x,y,u,v`:

```bash
lcs2d ftle survey.mat --mat-vars xGrid,yGrid,uVel,vVel --t 30 -o out/ftle
```

`meshgrid`- or `ndgrid`-style 2D arrays, axis vectors `x (nx)`,
`y (ny)` with `u, v (ny, nx)`, and column vectors (scattered) all work.
To take one column of a matrix, write `name:k` (1-based, as in MATLAB),
for example `--mat-vars XY:1,XY:2,UV:1,UV:2` for N×2 position and
velocity matrices.

**NumPy (`.npz`)** — the native format: arrays `x (nx,)`, `y (ny,)`,
`u (ny, nx)`, `v (ny, nx)`.

**Missing data:** `NaN` velocities are treated as no-flow cells (land,
masked PIV vectors, structures). Particles entering them — or leaving the
domain — simply freeze in place.

## Always start with `info`

```bash
lcs2d info myflow.csv --plot
```

This prints the grid, domain, speed range, and masked-cell count, suggests
a CFL-safe time step, and (with `--plot`) draws the field so you can spot
unit mistakes or bad vectors *before* spending compute on them.

## Choosing the parameters

| Parameter | Meaning | Guidance |
|---|---|---|
| `--t` (FTLE) | integration time | The single most important choice. Too short: no structures yet. Too long: everything saturates or leaves the domain. Start with the time it takes the mean flow to cross ~1/4 of your domain, then double/halve and compare — ridges that persist across `t` choices are the real ones. |
| `--backward` | time direction | Forward = repelling LCS (where particles will separate *from*), backward = attracting LCS (where particles collect). For transport questions you usually want both. |
| `--dt` | advection step | Default is CFL-safe (one grid cell per step for FTLE, half a cell for FSLE/advect) and rarely needs touching. Halve it once; if the field doesn't change, it was fine. |
| `--res` | seed spacing | Sets output resolution and cost (seeds × 5 particles). Default = velocity grid spacing. Finer `--res` sharpens ridges without changing where they are. |
| `--delta` (FTLE) | auxiliary offset | Default `res/100`. Keep it well below `res`; the result should be insensitive to it (that insensitivity is a good self-check). |
| `--delta` (FSLE) | initial separation d0 | This one is *physical*: it is the scale you probe. Default `res/2`. |
| `--alpha` (FSLE) | separation ratio | 2 is standard; larger values probe larger-scale stretching and need a longer `--t-max`. |
| `--t-max` (FSLE) | search horizon | Seeds that never separate within `t-max` get λ = 0. If the printed "never separated" count is large, increase it. |
| `--margin` | seed inset | For resampled scattered data the field near the convex-hull edge is unreliable — inset the seeds by a few grid spacings (the legacy `seed.m` used `2·res`). |

## A worked example

Say `river.csv` holds scattered ADCP-derived velocities over a 40 m reach
with speeds around 0.5 m/s:

```bash
lcs2d info river.csv --grid-res 0.25 --plot
lcs2d ftle river.csv --grid-res 0.25 --t 60  --res 0.25 --margin 1.0 -o out/river_fwd
lcs2d ftle river.csv --grid-res 0.25 --t 60  --backward --res 0.25 --margin 1.0 -o out/river_bwd
lcs2d fsle river.csv --grid-res 0.25 --t-max 240 --delta 0.25 --margin 1.0 -o out/river_fsle
```

Overlaying `river_fwd` and `river_bwd` shows the full transport skeleton:
repelling ridges upstream of obstacles, attracting ridges along
recirculation boundaries and wake shear layers.

## Troubleshooting

| Symptom | Likely cause / fix |
|---|---|
| "x must be uniformly spaced" | Your grid is stretched/irregular. Load it as scattered data (rename to `.csv`-style columns) and let `--grid-res` resample it. |
| Field is ~zero everywhere | `--t` too short for your velocities, or units mismatch (mm vs m). Check `lcs2d info`'s speed range. |
| Bright band hugging the domain edge | Particles freeze at the boundary, which mimics stretching. Use `--margin` to inset the seeds, and treat near-edge ridges with suspicion. |
| Ridges move when you change `--delta` (FTLE) | `delta` is too large relative to `--res`, or too close to machine precision. Keep `res/1000 ≤ delta ≤ res/10`. |
| FSLE full of zeros | `--t-max` too short (see the "never separated" count in the output). |
| Slow | `pip install -e .[fast]` (Numba) — typically ~30× on top of NumPy. The first Numba call compiles (a few seconds); later calls are cached. |
| Scattered load looks blocky | `--grid-res` too coarse; refine it (cost grows only at load time). |

## Getting results into other tools

* `<out>.csv` — `x,y,value` rows: Excel, R, pandas, QGIS (as delimited
  text layer), Tecplot.
* `<out>.npz` — `numpy.load()`; keys `x`, `y`, `values`, JSON `params`,
  plus `extra_tau` for FSLE.
* PNG figures are 150 dpi; regenerate at other settings from the `.npz`
  with `lcs2d.plots.plot_result` or your own matplotlib code.

## Observed tracks instead of a velocity field

Drifters, tagged fish and tracked PTV particles give trajectories, not a
field. `lcs2d tracks` computes the single-trajectory diagnostics of
Haller, Aksamit and Encinas-Bartos (2021) for each track directly:

```
lcs2d tracks fixes.csv --columns fish,time,x,y -o out/tracks
```

The input has one row per fix (track id, time, x, y; optionally measured
u, v as two more columns). Velocities are otherwise taken from
second-order finite differences of the positions, so sample densely
enough to resolve the turns: TRA-bar sums the turning angle between
consecutive velocities and underestimates rotation when a track turns
by much more than about 30 degrees between fixes. The output has one row
per track with TSE (net stretching), TSE-bar (stretching strength,
hyperbolic structures), TRA-bar (rotation, eddies: high values mark eddy
cores) and the arclength. Interpolate the per-track values at the track
start points (x0, y0) to map them, as Encinas-Bartos et al. (2022) do
with drifters. These measures are quasi-objective: they approximate
observer-independent quantities when the flow changes slowly compared to
how fast particles accelerate along their paths; see
[Theory](theory.md#single-trajectory-diagnostics-tse-tra).

## How much can I trust the ridges?

Every field has measurement error. `lcs2d s2` turns the resolution `h`
of your data and its velocity error `v_r` into a length `S_v`: the
standard deviation of where each particle would end up. Seeds with
`S_v` below the size of the features you care about form the robust
set (`--robust-length`); LCS outside it are not resolved by your data.
For PIV, `h` is the vector spacing and `v_r` the velocity uncertainty
(often 1 to 5% of the mean speed).

## Time-resolved data (PIV recordings, model output)

Give LCS2D the frames and it integrates through them, linearly in time
between frames (bilinear in space, as always):

```
# a folder of per-frame exports (any format above, one file per frame)
lcs2d info "piv/frame_*.txt" --frame-dt 0.01
lcs2d ftle "piv/frame_*.txt" --frame-dt 0.01 --t 0.5 --t0 0.2 -o out/f

# or one file holding the stack
lcs2d ftle run.mat --mat-vars X,Y,U,V,T --t 0.5 -o out/f
lcs2d ftle stack.npz --t 0.5 -o out/f    # keys x, y, t, u (nt,ny,nx), v
```

* **Frame order and time.** A glob is sorted naturally (`frame_2`
  before `frame_10`); frame k is at `--t-start + k * --frame-dt`. Frames
  must share one grid and be equally spaced in time (PIV recordings
  are).
* **Start time and window.** `--t0` sets where each integration starts
  (default: the first frame forward, the last frame backward). A window
  that leaves the recording is refused with an error naming both
  intervals; `--hold-ends` instead freezes the first or last frame
  beyond it.
* **Moving LCS.** `lcs2d ftle-series` computes one window per start time
  and writes a stacked `.npz`, a CSV (`t0,x,y,ftle`) and an animated GIF.
* **Frame spacing.** Linear interpolation in time is second-order: halve
  the frame spacing and the time-interpolation error drops about
  fourfold. Frames that are far apart compared to how fast the flow
  changes blur the moving structures, exactly as a coarse grid blurs
  fine ones.
* **Memory.** The whole stack is held in memory as float64:
  `2 x 8 bytes x nx x ny x nt`. A 200 x 200 PIV field with 1,000 frames
  needs 640 MB; subsample in time if needed.
* **Masks** may change from frame to frame (NaN = no flow in that frame),
  e.g. a shore that wets and dries.
