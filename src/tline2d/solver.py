"""Quasi-static field of a cross-section by finite differences on a graded grid.

Grid lines run along every straight edge and the cells are small at the conductors, so thin copper and a far boundary are both
cheap. A curved conductor is met where it cuts the grid's lines, not in steps. The capacitances come from the field's energy, once
with the insulators and once without, and from them Z0 = 1 / (c sqrt(C C_vacuum)) and eps_eff = C / C_vacuum."""

from __future__ import annotations

from dataclasses import dataclass, field
from itertools import pairwise

import numpy as np
import numpy.typing as npt
import shapely
from scipy import ndimage, sparse
from scipy.sparse.linalg import splu

from .section import FLOAT, GROUND, SIGNAL2, Section

C0 = 299_792_458.0
EPS0 = 8.8541878128e-12
CELLS_PER_FEATURE = 3  # across the thinnest conductor or gap, before the last halving
CELLS_ACROSS = 80  # all the conductors, where nothing is thin
GROWTH = 1.25  # of a cell over its neighbour, away from the conductors
OPEN_SIZES = 15.0  # an open section's boundary, in sizes of the drawing
MAX_NODES = 400_000
_SAMPLES = 4  # of the permittivity, across a cell, where something is not square to the grid
_SMALLEST_CUT = 1e-3  # of a grid line left between a node and a conductor

FloatArray = npt.NDArray[np.float64]


@dataclass(frozen=True)
class Result:
    """The line's constants. `error` is how much of z0 the last halving of the cells changed, as a fraction."""

    nets: tuple[str, ...]  # the signals, in the order of the matrices
    c_f_per_m: FloatArray  # capacitance matrix against ground
    c_vacuum_f_per_m: FloatArray
    error: float
    x: FloatArray = field(repr=False)
    y: FloatArray = field(repr=False)
    potential: FloatArray = field(repr=False)  # (net, x, y) with that net at 1 V

    @property
    def l_h_per_m(self) -> FloatArray:
        return np.linalg.inv(self.c_vacuum_f_per_m) / C0**2

    def _mode(self, volts: tuple[float, ...]) -> tuple[float, float]:
        v = np.array(volts)
        c, c_vacuum = v @ self.c_f_per_m @ v / (v @ v), v @ self.c_vacuum_f_per_m @ v / (v @ v)
        return float(1.0 / (C0 * np.sqrt(c * c_vacuum))), float(c / c_vacuum)

    def _single(self) -> tuple[float, float]:
        if len(self.nets) != 1:
            raise ValueError(f"{len(self.nets)} signals {self.nets}: use z_odd, z_even, z_diff, z_common or the matrices")
        return self._mode((1.0,))

    def _pair(self, sign: float) -> tuple[float, float]:
        if len(self.nets) != 2:
            raise ValueError(f"a pair has 2 signals, this has {len(self.nets)}")
        return self._mode((1.0, sign))

    @property
    def z0(self) -> float:
        return self._single()[0]

    @property
    def eps_eff(self) -> float:
        return self._single()[1]

    @property
    def z_odd(self) -> float:
        """Of either line of a symmetric pair, the other at the opposite voltage."""
        return self._pair(-1.0)[0]

    @property
    def z_even(self) -> float:
        return self._pair(1.0)[0]

    @property
    def z_diff(self) -> float:
        return 2.0 * self.z_odd

    @property
    def z_common(self) -> float:
        return self.z_even / 2.0

    def field_strength(self, *volts: float) -> FloatArray:
        """V/mm in each cell, (x, y), with these voltages on the signals: (1, -1) is the odd mode and (1, 1) the even one."""
        if len(volts) != len(self.nets):
            raise ValueError(f"{len(volts)} voltages for {len(self.nets)} signals {self.nets}")
        v = np.tensordot(volts, self.potential, 1)
        ex, ey = np.diff(v, axis=0) / np.diff(self.x)[:, None], np.diff(v, axis=1) / np.diff(self.y)[None, :]
        return np.hypot((ex[:, 1:] + ex[:, :-1]) / 2, (ey[1:, :] + ey[:-1, :]) / 2)

    def as_dict(self) -> dict:
        out: dict = {"nets": list(self.nets), "error": self.error}
        if len(self.nets) == 1:
            out |= {"z0_ohm": self.z0, "eps_eff": self.eps_eff, "c_pf_per_m": float(self.c_f_per_m[0, 0] * 1e12)}
            return out | {"l_nh_per_m": float(self.l_h_per_m[0, 0] * 1e9), "ps_per_mm": float(np.sqrt(self.eps_eff) / C0 * 1e9)}
        if len(self.nets) == 2:
            out |= {k: getattr(self, k) for k in ("z_odd", "z_even", "z_diff", "z_common")}
            out |= {"eps_odd": self._pair(-1.0)[1], "eps_even": self._pair(1.0)[1]}
        return out | {"c_pf_per_m": (self.c_f_per_m * 1e12).tolist(), "l_nh_per_m": (self.l_h_per_m * 1e9).tolist()}


def _merged(values: np.ndarray, tolerance: float) -> np.ndarray:
    values = np.unique(values)
    return values[np.r_[True, np.diff(values) > tolerance]]


def _graded(marks: np.ndarray, fine_at: np.ndarray, fine: float, growth: float) -> np.ndarray:
    """Lines through every mark, with cells of `fine` at `fine_at` growing away from there."""
    lines = [marks[:1]]
    for a, b in pairwise(marks):
        near = np.unique(np.r_[a, b, fine_at[(fine_at > a) & (fine_at < b)]])
        # the distance to the nearest fine place, on points dense enough to integrate 1 / step over
        s = np.unique(np.concatenate([p + (q - p) * _DENSE for p, q in pairwise(near)]))
        at = np.clip(np.searchsorted(fine_at, s), 1, len(fine_at) - 1)
        step = fine + (growth - 1.0) * np.minimum(np.abs(s - fine_at[at - 1]), np.abs(s - fine_at[at]))
        count = np.r_[0.0, np.cumsum(np.diff(s) * (1 / step[1:] + 1 / step[:-1]) / 2)]
        n = max(int(np.ceil(count[-1] - 1e-6)), 1)
        lines.append(np.r_[np.interp(np.arange(1, n) * count[-1] / n, count, s), b])
    return np.concatenate(lines)


_DENSE = np.r_[0.0, np.geomspace(1e-6, 0.5, 200)]
_DENSE = np.r_[_DENSE, 1.0 - _DENSE[-2::-1]]


def _grid(section: Section, fine: float | None, max_nodes: int) -> tuple[np.ndarray, np.ndarray]:
    x0, y0, x1, y1 = section.extent
    tolerance = section.tolerance
    reach = OPEN_SIZES * max(x1 - x0, y1 - y0) if section.boundary == "open" else 0.0
    limits = ((x0 - reach, x1 + reach), (y0 - reach, y1 + reach))
    marks, fine_at, thinnest = [], [], []
    for k in (0, 1):
        low, high = limits[k]
        ends = np.concatenate([[low, high, *section.extent[k::2]], *(s._flat[1][:, k] for s in section.shapes)])
        marks.append(_merged(ends[(ends >= low) & (ends <= high)], tolerance))
        metal = [np.concatenate([s._flat[1][:, k], s._flat[2][:, k]]) for s in section.shapes if s.conductor or len(s._flat[2])]
        if section.boundary == "ground":
            metal.append(np.array(limits[k]))
        metal_ends = np.concatenate([s._flat[1][:, k] for s in section.shapes if s.conductor])
        fine_at.append(_merged(np.clip(np.concatenate(metal), low, high), tolerance))
        steps = np.diff(_merged(np.clip(metal_ends, low, high), 2 * tolerance))
        thinnest.append(steps.min() if len(steps) else high - low)
    metal_size = shapely.total_bounds(list(section.conductors.values()))
    h = fine or min(*(t / CELLS_PER_FEATURE for t in thinnest), max(metal_size[2:] - metal_size[:2]) / CELLS_ACROSS)
    while True:
        x, y = (_graded(m, f, h, GROWTH) for m, f in zip(marks, fine_at))
        if len(x) * len(y) <= max_nodes / 4 or h > max(x1 - x0, y1 - y0):
            return x, y
        h *= 1.2


def _halved(lines: np.ndarray) -> np.ndarray:
    return np.sort(np.r_[lines, (lines[1:] + lines[:-1]) / 2])


def _cell_permittivities(section: Section, metal: shapely.Geometry, x: np.ndarray, y: np.ndarray, samples: int) -> tuple[np.ndarray, np.ndarray]:
    """Each cell's permittivity to a field along x and to one along y: insulators side by side add, one behind the other they are in series.

    Only what is outside the conductors counts; a cell inside one takes its neighbours', for the grid lines along its sides."""
    at = (np.arange(samples) + 0.5) / samples
    xs, ys = (v[:-1, None] + np.diff(v)[:, None] * at for v in (x, y))
    xc, yc = np.meshgrid(xs.ravel(), ys.ravel(), indexing="ij")
    shape = (len(x) - 1, samples, len(y) - 1, samples)
    eps = section.permittivity_at(xc, yc).reshape(shape)
    if samples == 1:
        return (eps[:, 0, :, 0],) * 2
    free = ~shapely.contains_xy(metal, xc, yc).reshape(shape)
    out = []
    for across, along in ((3, 1), (1, 2)):  # the second axis is counted after the first is gone
        open_part = free.sum(axis=across)
        beside = np.where(free, eps, 0.0).sum(axis=across) / np.maximum(open_part, 1)
        length = (open_part > 0).sum(axis=along)
        series = np.where(open_part > 0, 1.0 / np.maximum(beside, 1e-9), 0.0).sum(axis=along)
        value, known = np.where(length, length / np.maximum(series, 1e-9), 0.0), (length > 0).astype(float)
        near = ndimage.uniform_filter(known, 3, mode="constant")
        out.append(np.where(known > 0, value, np.where(near > 1e-9, ndimage.uniform_filter(value, 3, mode="constant") / np.maximum(near, 1e-9), 1.0)))
    return out[0], out[1]


def _capacitances(section: Section, x: np.ndarray, y: np.ndarray, nets: list[str], reference: str) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    nx, ny = len(x), len(y)
    xn, yn = np.meshgrid(x, y, indexing="ij")
    net_of = np.full((nx, ny), -1)  # 0 is the reference
    names = [reference, *nets]
    for name, region in section.conductors.items():
        grown = region.buffer(section.tolerance, join_style="mitre")
        shapely.prepare(grown)
        on = shapely.intersects_xy(grown, xn, yn)
        net_of[on] = names.index(name)
        for part in shapely.get_parts(region):
            a, b, c, d = part.bounds
            i, j = np.searchsorted(x, [a - section.tolerance, c + section.tolerance]), np.searchsorted(y, [b - section.tolerance, d + section.tolerance])
            if not on[i[0] : i[1], j[0] : j[1]].any():
                raise ValueError(f"part of net {name!r} at {part.centroid.wkt} is thinner than the grid: give a smaller `fine`")
    if section.boundary == "ground":
        net_of[[0, -1], :] = net_of[:, [0, -1]] = 0

    dx, dy = np.diff(x), np.diff(y)
    square = all(s._flat[3] for s in section.shapes)
    metal = shapely.union_all(list(section.conductors.values()))
    shapely.prepare(metal)
    eps = _cell_permittivities(section, metal, x, y, 1 if square else _SAMPLES)

    index = np.arange(nx * ny).reshape(nx, ny)
    ends = [(index[:-1, :], index[1:, :]), (index[:, :-1], index[:, 1:])]
    lengths = [np.broadcast_to(dx[:, None], (nx - 1, ny)), np.broadcast_to(dy[None, :], (nx, ny - 1))]
    if not square:  # up to where the line meets the conductor
        flat = net_of.ravel()
        points = np.stack([xn.ravel(), yn.ravel()], axis=1)
        for k, (i, j) in enumerate(ends):
            cut = (flat[i] < 0) != (flat[j] < 0)
            inside = shapely.length(shapely.intersection(shapely.linestrings(np.stack([points[i[cut]], points[j[cut]]], axis=1)), metal))
            length = lengths[k].copy()
            length[cut] = np.maximum(length[cut] - inside, _SMALLEST_CUT * length[cut])
            lengths[k] = length

    i, j = (np.concatenate([e[k].ravel() for e in ends]) for k in (0, 1))
    fixed = net_of.ravel() >= 0
    volts = np.zeros((nx * ny, len(nets)))
    for k in range(len(nets)):
        volts[net_of.ravel() == k + 1, k] = 1.0
    out = []
    for eps_x, eps_y in (eps, (np.ones((nx - 1, ny - 1)),) * 2):
        along_x = np.pad(eps_x * dy[None, :], ((0, 0), (1, 1)))
        along_y = np.pad(eps_y * dx[:, None], ((1, 1), (0, 0)))
        w = np.concatenate([
            ((along_x[:, :-1] + along_x[:, 1:]) / 2 / lengths[0]).ravel(),
            ((along_y[:-1, :] + along_y[1:, :]) / 2 / lengths[1]).ravel(),
        ])  # fmt: skip
        a = sparse.coo_matrix((np.r_[w, w, -w, -w], (np.r_[i, j, i, j], np.r_[i, j, j, i])), shape=(nx * ny, nx * ny)).tocsr()
        v = volts.copy()
        rows = a[~fixed]
        solved = splu(rows[:, ~fixed].tocsc(), permc_spec="MMD_AT_PLUS_A", diag_pivot_thresh=0.0, options={"SymmetricMode": True})
        v[~fixed] = solved.solve(-(rows[:, fixed] @ v[fixed]))
        out.append((EPS0 * (v.T @ (a @ v)), v))
    return out[0][0], out[1][0], out[0][1].T.reshape(len(nets), nx, ny)


def solve(section: Section, *, fine: float | None = None, max_nodes: int = MAX_NODES) -> Result:
    """Solve a section. `fine` (mm) is the cell at the conductors: a third of the thinnest conductor or gap if not given, or less, and
    larger if that takes more than `max_nodes`. All cells are then halved once more, and the change is the result's `error`.

    Two signals without any ground are one line, the second (`SIGNAL2`, if it is there) the return of the other."""
    conductors = section.conductors
    signals = [n for n in conductors if n != GROUND and not n.startswith(FLOAT)]
    floats = [n for n in conductors if n.startswith(FLOAT)]
    if not signals:
        raise ValueError(f"no signal conductor among {list(conductors) or 'no conductors'}")
    reference = GROUND
    if GROUND not in conductors and section.boundary != "ground":
        if len(signals) != 2:
            raise ValueError(f"no {GROUND!r} conductor, and no grounded box")
        reference = signals.pop(signals.index(SIGNAL2) if SIGNAL2 in signals else 1)  # one is the other's return
    nets, n = signals + floats, len(signals)

    def reduced(c: np.ndarray) -> np.ndarray:
        return c[:n, :n] - c[:n, n:] @ np.linalg.solve(c[n:, n:], c[n:, :n]) if floats else c

    grids = [_grid(section, fine, max_nodes)]
    grids.append((_halved(grids[0][0]), _halved(grids[0][1])))
    z = []
    for x, y in grids:
        c, c_vacuum, v = _capacitances(section, x, y, nets, reference)
        full, c, c_vacuum = c, reduced(c), reduced(c_vacuum)
        z.append(1.0 / np.sqrt(np.diag(c) * np.diag(c_vacuum)))
    if floats:  # their voltages with each signal at 1 V
        v = v[:n] - np.einsum("fs,fxy->sxy", np.linalg.solve(full[n:, n:], full[n:, :n]), v[n:])
    return Result(tuple(signals), c, c_vacuum, float(np.max(np.abs(z[0] / z[1] - 1.0))), x, y, v)
