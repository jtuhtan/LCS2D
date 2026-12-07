"""LCS of the time-periodic double gyre, one period, from frames.

Writes ``docs/img/unsteady_gyre_lcs.gif``: forward FTLE (repelling LCS,
magenta) and backward FTLE (attracting LCS, light blue) over sliding
15-time-unit windows, for window times t0 across one period of the
Shadden et al. (2005) double gyre (A = 0.1, eps = 0.25, w = 2 pi / 10).
The flow is given as an :class:`lcs2d.UnsteadyField` of frames, exactly
as a PIV recording would be, and the animation shows the folded ridges
that only an unsteady field produces swinging back and forth.

Run from the repository root (a few minutes with Numba)::

    python examples/make_unsteady_gyre_animation.py [out.gif]
"""

from __future__ import annotations

import os
import sys

import numpy as np
from PIL import Image

import lcs2d

OUT = sys.argv[1] if len(sys.argv) > 1 else "docs/img/unsteady_gyre_lcs.gif"
T = 15.0                                   # window length
T0S = np.linspace(15.0, 25.0, 40, endpoint=False)  # one period
RES = 0.005

# TalTech night palette
PAGE = np.array([0x12, 0x0F, 0x26]) / 255
MAGENTA = np.array([0xE4, 0x06, 0x7E]) / 255
LIGHT_BLUE = np.array([0x4D, 0xBE, 0xD2]) / 255


def normalise(stack: np.ndarray) -> np.ndarray:
    # seeds whose particles hit the walls are blanked (NaN) and left dark
    lo, hi = np.nanpercentile(stack, [55.0, 99.5])
    out = np.clip((stack - lo) / (hi - lo), 0.0, 1.0) ** 0.8
    return np.nan_to_num(out, nan=0.0)


def main() -> None:
    field = lcs2d.unsteady_double_gyre(nx=301, ny=151, t_end=40.0,
                                       frame_dt=0.2)
    print(field.summary(), flush=True)
    fwd = lcs2d.ftle_series(field, t=T, t0s=T0S, res=RES, on_exit="nan")
    print("forward done", flush=True)
    bwd = lcs2d.ftle_series(field, t=-T, t0s=T0S, res=RES, on_exit="nan")
    print("backward done", flush=True)
    f = normalise(fwd.values)[..., None]
    b = normalise(bwd.values)[..., None]
    rgb = PAGE * (1.0 - np.maximum(f, b)) + MAGENTA * f + LIGHT_BLUE * b
    rgb = np.clip(rgb, 0.0, 1.0)[:, ::-1]  # y up
    # 1.5x for legibility, 48 colours to keep the GIF near 2.5 MB
    frames = [Image.fromarray((255 * im).astype(np.uint8)).resize(
        (600, 300), Image.LANCZOS).quantize(
        colors=48, method=Image.Quantize.MEDIANCUT) for im in rgb]
    os.makedirs(os.path.dirname(OUT) or ".", exist_ok=True)
    frames[0].save(OUT, save_all=True, append_images=frames[1:],
                   duration=100, loop=0, optimize=True)
    print(f"written: {OUT} ({len(frames)} frames, "
          f"{os.path.getsize(OUT) / 1e6:.1f} MB)")


if __name__ == "__main__":
    main()
