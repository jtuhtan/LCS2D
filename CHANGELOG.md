# Changelog

## 2.1.0 (2026-12-07)

New diagnostics, each from recent literature and checked against flows
with exact answers:

* **Stochastic sensitivity** `stochastic_sensitivity_field`, CLI `lcs2d s2`:
  the uncertainty of each particle's final position under velocity noise
  (Balasuriya 2020), computed in closed form from the FTLE stencil, with
  the `S_v` length scale and robust sets of Badza, Mattner and Balasuriya
  (2023, Physica D) via `robust_set` / `--robust-length`.
* **Lagrangian descriptors** `lagrangian_descriptor_field`, CLI `lcs2d ld`:
  arclength (Mancho et al. 2013) and p-norm (`ldds`, Aguilar-Sanjuan et
  al. 2021, JOSS) forms over forward, backward or both windows.
* **Single-trajectory diagnostics** `trajectory_diagnostics_field`, CLI
  `lcs2d traj`: TSE, TSE-bar and TRA-bar fields (Haller, Aksamit and
  Encinas-Bartos 2021, Chaos; Encinas-Bartos, Aksamit and Haller 2022,
  Chaos).
* **Observed tracks** `track_diagnostics`, `io.load_tracks`, CLI
  `lcs2d tracks`: the same diagnostics for drifters, tagged fish or PTV
  tracks, with no velocity field.
* Compiled Numba kernels for all of the above, with NumPy twins held to
  agreement by the tests.
* `examples/make_diagnostics_figure.py` and
  `docs/img/coastal_diagnostics.png`: the four views of the coastal field.

Fixes found by the 2026-12-07 repository review
(`repository_review/2026-12-07-comprehensive-repository-review.md`):

* Seeds whose particles reach the domain edge are flagged in
  `extra["exited"]` and counted in `params["n_exited"]`; the CLI warns.
  `ftle_field(on_exit="nan")` / `--on-exit nan` blanks them (LCS2D-001).
* `LCSResult.save_npz` accepts NumPy scalar parameters such as a
  `np.float32` integration time (LCS2D-004).
* `LCSResult.summary` reports blank (NaN) seeds and per-kind units.
* Selftest covers stochastic sensitivity and TRA-bar.

## 2.0.0 (2026-07-18)

Python rewrite of the 2013 MATLAB scripts: vectorized NumPy and Numba
engines, FTLE and FSLE, CLI, loaders for `.npz`, text and `.mat`, the
coastal cape-and-bay showcase (added 2026-10-31 without a version bump).
