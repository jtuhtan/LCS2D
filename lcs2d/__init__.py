"""lcs2d: Lagrangian coherent structures from steady and unsteady 2D
velocity fields and observed tracks.

Fast, vectorized Python successor to the original LCS2D MATLAB scripts.

Typical library use::

    import lcs2d

    field = lcs2d.double_gyre()
    result = lcs2d.ftle_field(field, t=10.0)

or from the shell::

    lcs2d gyre -o gyre.npz
    lcs2d ftle gyre.npz --t 10 -o ftle_out
"""

from ._kernels import NUMBA_AVAILABLE
from .advect import Trajectories, advect
from .fields import (UnsteadyField, VelocityField, coastal_bay, double_gyre,
                     unsteady_double_gyre)
from .fsle import fsle_field
from .ftle import ftle_field, ftle_series, seed_grid
from .io import load_field, load_frames
from .result import LCSResult
from .sensitivity import robust_set, stochastic_sensitivity_field
from .trajectory import (lagrangian_descriptor_field, track_diagnostics,
                         trajectory_diagnostics_field)

__version__ = "2.2.0"

__all__ = [
    "VelocityField", "UnsteadyField", "double_gyre",
    "unsteady_double_gyre", "coastal_bay", "load_field", "load_frames",
    "advect", "Trajectories", "seed_grid",
    "ftle_field", "ftle_series", "fsle_field", "LCSResult",
    "stochastic_sensitivity_field", "robust_set",
    "trajectory_diagnostics_field", "lagrangian_descriptor_field",
    "track_diagnostics",
    "NUMBA_AVAILABLE", "__version__",
]
