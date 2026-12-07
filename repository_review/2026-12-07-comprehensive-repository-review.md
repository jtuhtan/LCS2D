# LCS2D: comprehensive repository review

| | |
|---|---|
| Repository | [jtuhtan/LCS2D](https://github.com/jtuhtan/LCS2D) |
| Reviewed commit | `0ed31ad6c278bec5b9d5433e74c348f0a8592837` (master, 2026-10-31 08:18 +0200) |
| Review date | 2026-12-07 |
| Finding prefix | `LCS2D-###` |
| Source changes made by the review | None (remediation follows in separate commits on branch `v2.1-single-trajectory-and-uncertainty`) |

## 1. Executive assessment

**Overall risk: Medium.** LCS2D is a small, well-tested, well-documented
code-first package (64 tracked files, 21 Python modules and tests, 86
tests, a selftest against analytic flows, CI on three Python versions and
two operating systems). Every gate the project defines passes. Its core
numerics are correct to near machine precision where an exact answer
exists, and the NumPy and Numba backends agree.

**Headline finding (LCS2D-001, High):** particles that reach an open edge
of the domain freeze there, and the FTLE of their seeds then measures the
boundary instead of the flow, **silently**. In a uniform stream, whose
exact FTLE is 0, 194 of 441 seeds (44%) returned nonzero values up to
20.2, about 40 times the height of the true ridges in the analytic tests.
Rivers, fishways and PIV windows all have through-flow, so this hits the
package's intended use directly. The behaviour is documented as a rule in
`docs/theory.md`, but nothing in the output tells the user which seeds
are affected.

The second structural gap (LCS2D-002) is that the library handles steady
fields only; the README showcase needs an unsteady flow and therefore
re-implements the advection engine inside an example script.

## 2. Scope and method

* Whole tracked tree at the commit above; clean working tree confirmed.
* Project gates run: `pytest` (86 tests), `python -m lcs2d selftest`.
* Independent probes (section 6): analytic edge cases written for this
  review (uniform stream, numpy-scalar parameters, auxiliary-offset
  sensitivity, FSLE window rounding, backend parity, all-masked fields,
  default-configuration timing), inventory and binary sizes, version and
  documentation drift, link check of README and docs, em-dash count.
* Not checked: the MATLAB legacy code was not executed (no MATLAB
  licence in this environment); CI was not re-run remotely; no lint tool
  is configured, so style is reported as the absence of a gate, not as a
  violation count.

## 3. Repository inventory

| Area | Files | Notes |
|---|---:|---|
| `lcs2d/` package | 11 `.py` | advect, kernels, fields, ftle, fsle, io, result, plots, cli |
| `tests/` | 6 `.py` | 86 tests |
| `examples/`, `benchmarks/` | 4 `.py`, 1 `.sh` | showcase animations, benchmark |
| `docs/` | 4 `.md`, 9 images | quickstart, own data, theory, MATLAB migration |
| `matlab/` | 17 `.m`, 5 `.mat`, README | legacy code, deprecated, unchanged |
| root | README, LICENSE (GPL-3.0), CITATION.cff, pyproject, CI workflow, .gitignore | no CHANGELOG |

Largest tracked files: `docs/img/coastal_ferry.gif` 10.0 MB,
`ftle_formation.gif` 5.4 MB, `coastal_bay.gif` 5.1 MB, `coastal_lcs.gif`
4.4 MB (25 MB of GIFs in total).

## 4. Verification record (project gates)

| Gate | Command | Result |
|---|---|---|
| Unit tests | `PYTHONPATH=. python -m pytest -q` | 86 passed in 30.3 s |
| Selftest | `python -m lcs2d selftest` | 5/5 PASS (FTLE saddle 5.6e-12, gyre ridge at x = 1.000, numba/numpy 4.0e-13, FSLE saddle 2.7e-3) |
| CI | `.github/workflows/ci.yml` | Ubuntu 3.10 and 3.13 with Numba, Windows 3.11 without; tests, selftest, sdist and wheel build |

## 5. Positive observations

* Verification against exact answers (uniform strain, rigid rotation)
  rather than only regression snapshots; backward-time FTLE on the saddle
  reproduces a = 0.5 to 3e-12 (probe P8).
* Every compiled kernel has a NumPy twin, and the tests hold them
  together; FSLE parity measured exactly 0.0 difference (P11).
* Input validation is thorough: non-uniform grids, NaN masks, zero
  fields (P7 raises a clear error), bad `.mat` layouts, malformed text.
* Two legacy MATLAB numerical errors (operator precedence in the central
  difference, the 1/T normalisation) are documented and corrected.
* Documentation is unusually complete for a package this size,
  including parameter-choice guidance and a migration guide.
* CI tests the oldest supported Python and the NumPy-only fallback.

## 6. Independent probes

| ID | Probe | Result |
|---|---|---|
| P1 | `ftle_field(t=np.float32(5)).save_npz()` | `TypeError: Object of type float32 is not JSON serializable` (LCS2D-004) |
| P2 | FTLE of a uniform stream u = 1 on [0,1]², t = 0.3, res 0.05 | exact 0; 194 of 441 seeds nonzero, max 20.2 (LCS2D-001) |
| P5 | delta = res/100 vs res/1000, double gyre t = 8 | max relative change 31% on edge rows, 6.4% interior (LCS2D-003) |
| P6 | `advect(record=True)` with one step and `save_every=50` | correct, `[0, 0.001]` |
| P7 | all-NaN field `cfl_dt()` | clear `ValueError` |
| P8 | backward FTLE on uniform strain | 0.5 to 3e-12 |
| P9 | FSLE with `t_max` not a multiple of `dt` | consistent; all seeds correctly "never separated" |
| P11 | FSLE NumPy vs Numba | identical |
| P12 | timing of the documented default call `ftle_field(double_gyre(), t=10)` | Numba 1.8 s, NumPy 149 s, against README "~0.14 s / ~5 s" (LCS2D-005) |
| P13 | links in README and docs | all local links resolve |
| P14 | version strings | `__version__` and CITATION both 2.0.0 although a public function (`coastal_bay`) and CLI command (`coast`) were added after the 2.0.0 date; no CHANGELOG (LCS2D-006) |

## 7. Findings summary

| Severity | Count |
|---|---:|
| Critical | 0 |
| High | 1 |
| Medium | 2 |
| Low | 7 |

## 8. Findings

### LCS2D-001 (High): boundary-frozen particles silently corrupt FTLE at open edges

*Evidence:* probe P2; `lcs2d/advect.py` (zero velocity outside the grid),
`lcs2d/ftle.py` (no record of which particles left). Seeds on the
domain edge are also affected because one auxiliary particle starts
outside the grid and never moves.
*Impact:* spurious ridges stronger than the real ones along every
outflow boundary and the domain rim; users of river, fishway and PIV
data, the package's stated audience, cannot tell them from LCS.
*Recommendation:* flag affected seeds in the output, warn in the CLI,
offer to blank them; longer term, integrate up to the exit time or
extrapolate the field.

### LCS2D-002 (Medium): steady fields only; the showcase re-implements the engine

*Evidence:* `VelocityField` holds one frame; `examples/make_ferry_animation.py`
(437 lines) carries its own bilinear sampler, RK stepping and FTLE.
*Impact:* time-resolved PIV and model output cannot be analysed with the
library; the forward/backward FTLE of an unsteady flow (the general
definition) is not available; the example code can drift from the tested
engine.
*Recommendation:* a time-dependent field (stack of frames, linear in
time) through the same kernels, then port the ferry example onto it.

### LCS2D-003 (Medium): the documented insensitivity to the auxiliary offset does not hold at edges

*Evidence:* P5; `docs/theory.md` says the field "should be insensitive
to δ". Interior differences of 6.4% sit on the sharpest ridges (an
expected discretisation effect); the 31% on edge rows is LCS2D-001 again.
*Recommendation:* qualify the statement and point to the exit flag.

### LCS2D-004 (Low): NumPy scalar parameters break `save_npz`

*Evidence:* P1; `lcs2d/result.py` passes `params` to `json.dumps` with no
fallback. *Recommendation:* a `default=` converter.

### LCS2D-005 (Low): README timing claim is for the benchmark seed spacing, not the defaults

*Evidence:* P12; README Performance section. *Recommendation:* state the
seed spacing of the quoted times and the default-case times.

### LCS2D-006 (Low): version drift and no changelog

*Evidence:* P14. *Recommendation:* bump the minor version for new public
API and keep a CHANGELOG.

### LCS2D-007 (Low): 25 MB of regenerable GIFs in history

*Evidence:* section 3. Each regeneration adds its full size to every
clone. *Recommendation:* keep only the README GIF in the repository,
publish the others as release assets, or use Git LFS.

### LCS2D-008 (Low): land-mask speckle near shorelines

*Evidence:* bilinear sampling blends sea velocities with the zeros of
masked nodes, so particles grazing the shore slow down; visible in the
coastal figures and acknowledged in the README. *Recommendation:* a
no-slip-aware sampler or a mask flag analogous to LCS2D-001.

### LCS2D-009 (Low): no lint or formatting gate

*Evidence:* no ruff/flake8/black configuration or CI step; a malformed
continuation (stray spaces inside an expression) in
`lcs2d/fields.py:260` passed every gate. *Recommendation:* add ruff to
CI.

### LCS2D-010 (Low): reproducibility of the environment

*Evidence:* dependencies are lower bounds only (`numpy>=1.22`,
`numba>=0.57`), no lockfile, CI actions on floating major tags.
Acceptable for a library; worth a pinned `requirements-dev.txt` for the
figure scripts, whose look depends on matplotlib versions.

## 9. Documentation review

Accurate and thorough apart from LCS2D-003 and LCS2D-005. The README
states the steady-only scope clearly. 50 em-dashes across docs and
docstrings; no house rule against them is recorded for this repository,
so this is noted, not a finding.

## 10. Testing review

Strong analytic coverage of FTLE, FSLE and advection; missing: any test
with an open boundary (the root of LCS2D-001) and any test of parameter
serialisation with NumPy scalars (LCS2D-004).

## 11. Numerical methods review

RK4 with exact landing on t, bilinear sampling, auxiliary-grid Jacobian
with closed-form eigenvalue: all standard and correctly implemented.
`fastmath` differences are bounded by tests. The FSLE separation time is
quantised in dt, as documented.

## 12. Performance review

Numba path is excellent (1.8 s for 80,601 seeds and 630 steps of RK4).
The NumPy path is roughly 80 times slower and is the only path on the
Windows CI leg.

## 13. Licensing and citation

GPL-3.0-or-later with LICENSE file and SPDX expression in pyproject;
CITATION.cff present (version drift, LCS2D-006). No third-party code
vendored.

## 14. Opportunities from recent literature

Methods published 2021 to 2023 that fit the package's engine and its
users' data (PIV, hydraulic models, tracked fish and drifters):

| Paper | Method | Why it fits |
|---|---|---|
| Haller, Aksamit and Encinas-Bartos (2021), *Chaos* 31, 043131, doi:10.1063/5.0044151 | trajectory stretching exponents TSE, TSE-bar | need one trajectory, no field: tracked fish, drifters, PTV |
| Encinas-Bartos, Aksamit and Haller (2022), *Chaos*, doi:10.1063/5.0099859 | trajectory rotation average TRA-bar | eddy detection from sparse tracks |
| Badza, Mattner and Balasuriya (2023), *Physica D*, 133580, doi:10.1016/j.physd.2022.133580 | stochastic sensitivity and robust sets (after Balasuriya 2020, *SIAM Review* 62, 781) | tells PIV users which ridges their measurement error resolves |
| Aguilar-Sanjuan et al. (2021), *JOSS* 6(65), 3482, doi:10.21105/joss.03482 | Lagrangian descriptors (p-norm), with Mancho et al. (2013) arclength form | cheap, noise-robust (per Badza et al.) complement to FTLE |

## 15. Recommended remediation order

1. LCS2D-001 (flag, warn, optional blanking), with an open-boundary test.
2. LCS2D-004, LCS2D-005, LCS2D-006, LCS2D-009's formatting defect: quick fixes.
3. Section 14 methods as version 2.1.
4. LCS2D-002 (unsteady fields) as its own release.
5. LCS2D-007, LCS2D-008, LCS2D-009 (lint gate), LCS2D-010.

## Remediation status (version 2.1.0, same branch)

| ID | Status | Evidence |
|---|---|---|
| LCS2D-001 | Partially resolved | every field result carries `extra["exited"]` and `params["n_exited"]`; CLI warns; `ftle_field(on_exit="nan")` / `--on-exit nan` blanks them; uniform-stream test asserts no unflagged nonzero value (`tests/test_ftle.py::TestDomainExit`). Default kept at `freeze` for 2.0 compatibility; exit-time integration still open |
| LCS2D-002 | Partially resolved (2.2.0) | `UnsteadyField`, `t0` on every diagnostic, `ftle_series`, frame loaders; exact drifting-saddle and steady-equivalence tests in `tests/test_unsteady.py`. The ferry example keeps its own engine: its unsteadiness is an analytic, causal flow that frames cannot represent at a practical size |
| LCS2D-003 | Partially resolved | `docs/theory.md` now explains the exit flag; the delta statement itself unchanged |
| LCS2D-004 | Resolved | `_jsonable` fallback in `lcs2d/result.py`; `TestDomainExit::test_numpy_scalar_params_save` |
| LCS2D-005 | Resolved | README Performance states seed spacing and default-case times |
| LCS2D-006 | Resolved | version 2.1.0 in `__init__.py` and CITATION.cff; CHANGELOG.md added |
| LCS2D-007 | Open | |
| LCS2D-008 | Open | |
| LCS2D-009 | Partially resolved | the malformed continuation in `lcs2d/fields.py` fixed; no lint gate yet |
| LCS2D-010 | Accepted risk | library keeps lower-bound dependencies |

## Review history

| Date | Commit | Reviewer | Notes |
|---|---|---|---|
| 2026-12-07 | `0ed31ad` | Claude (Opus 5.5) for J. A. Tuhtan | first comprehensive review |
| 2026-12-07 | 2.2.0 branch | Claude (Opus 5.5) for J. A. Tuhtan | LCS2D-002 partially resolved (unsteady fields) |
