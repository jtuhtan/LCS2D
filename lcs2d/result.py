"""Container for computed LCS scalar fields (FTLE, FSLE)."""

from __future__ import annotations

import json
from dataclasses import dataclass, field as dataclass_field

import numpy as np

__all__ = ["LCSResult"]


_UNITS = {"ftle": "1/time", "ftle_series": "1/time", "fsle": "1/time", "tse": "1/time",
          "tse_bar": "1/time", "tra_bar": "rad/time", "s2": "time",
          "ld": "length, or length^p time^(1-p) for p-norm"}


def _jsonable(obj):
    """json.dumps fallback for NumPy scalars and arrays in params."""
    if isinstance(obj, np.generic):
        return obj.item()
    if isinstance(obj, np.ndarray):
        return obj.tolist()
    raise TypeError(f"params value of type {type(obj).__name__} "
                    "is not JSON serializable")


@dataclass
class LCSResult:
    """A scalar LCS diagnostic on a regular seed grid.

    Attributes
    ----------
    kind : str
        ``"ftle"``, ``"fsle"``, ``"s2"`` (stochastic sensitivity),
        ``"ld"`` (Lagrangian descriptor), ``"tse"``, ``"tse_bar"`` or
        ``"tra_bar"`` (single-trajectory diagnostics).
    x, y : ndarray
        Seed-grid coordinates, shapes ``(nx,)`` and ``(ny,)``.
    values : ndarray, shape (ny, nx)
        The FTLE or FSLE field, units 1/time.
    params : dict
        The parameters the field was computed with (t, dt, delta, ...).
    extra : dict of ndarray
        Optional companion arrays (e.g. the FSLE separation time
        ``tau``), each shaped like ``values``.
    """

    kind: str
    x: np.ndarray
    y: np.ndarray
    values: np.ndarray
    params: dict = dataclass_field(default_factory=dict)
    extra: dict = dataclass_field(default_factory=dict)

    def save_npz(self, path: str) -> None:
        """Save to compressed ``.npz`` (arrays + JSON-encoded params)."""
        np.savez_compressed(path, kind=np.array(self.kind),
                            x=self.x, y=self.y, values=self.values,
                            params=np.array(json.dumps(self.params,
                                                       default=_jsonable)),
                            **{f"extra_{k}": v for k, v in self.extra.items()})

    @classmethod
    def load_npz(cls, path: str) -> "LCSResult":
        with np.load(path, allow_pickle=False) as data:
            extra = {k[len("extra_"):]: data[k]
                     for k in data.files if k.startswith("extra_")}
            return cls(kind=str(data["kind"]),
                       x=data["x"], y=data["y"], values=data["values"],
                       params=json.loads(str(data["params"])),
                       extra=extra)

    def save_csv(self, path: str) -> None:
        """Save as plain-text CSV with columns ``x, y, value`` (one row
        per seed), easy to load into any other tool."""
        mx, my = np.meshgrid(self.x, self.y)
        if self.values.ndim == 3:  # a series: one row per seed and window
            t0 = np.asarray(self.extra.get("t0",
                                           np.arange(self.values.shape[0])))
            nw = self.values.shape[0]
            table = np.column_stack([
                np.repeat(t0, mx.size), np.tile(mx.ravel(), nw),
                np.tile(my.ravel(), nw), self.values.ravel()])
            header = f"t0,x,y,{self.kind}"
        else:
            table = np.column_stack([mx.ravel(), my.ravel(),
                                     self.values.ravel()])
            header = f"x,y,{self.kind}"
        np.savetxt(path, table, delimiter=",", header=header, comments="")

    def summary(self) -> str:
        finite = self.values[np.isfinite(self.values)]
        lines = [
            f"{self.kind.upper()} field: {self.values.shape[-1]} x "
            f"{self.values.shape[-2]} seeds"
            + (f" x {self.values.shape[0]} windows"
               if self.values.ndim == 3 else ""),
        ]
        n_nan = int(np.isnan(self.values).sum())
        if n_nan:
            lines.append(f"blank   : {n_nan} seeds with no value (NaN)")
        if finite.size:
            lines.append(f"range   : min {finite.min():.6g}, max "
                         f"{finite.max():.6g}, mean {finite.mean():.6g}  "
                         f"[{_UNITS.get(self.kind, '1/time')}]")
        else:
            lines.append("range   : no finite values")
        for key, val in self.params.items():
            lines.append(f"{key:8}: {val}")
        return "\n".join(lines)
