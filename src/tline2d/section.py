"""The drawing: shapes in mm, x to the right and y up, later ones painted over earlier ones.

A shape's material is a relative permittivity (a number) or the name of a net (a conductor). `GROUND` is the reference; every
other net is a signal, except those whose name starts with "float", which carry no charge."""

from __future__ import annotations

from collections.abc import Iterable, Sequence
from copy import deepcopy
from dataclasses import dataclass, replace
from functools import cached_property
from typing import TYPE_CHECKING, Literal, TypeAlias

import numpy as np
import shapely
from shapely.geometry import Polygon
from svgelements import Circle, Close, Line, Matrix, Move, Path, Rect

if TYPE_CHECKING:
    from .solver import Result

GROUND, SIGNAL, SIGNAL2 = "ground", "signal", "signal2"
FLOAT = "float"
Material: TypeAlias = "float | str"
Boundary = Literal["open", "ground", "mirror"]
_POINTS_PER_CURVE = 48  # flattening, for the solver only: a quarter circle is then within 1.4e-4 of its radius
_SAME = 1e-6  # x the drawing's size: closer than this is touching


def transformed(outline: Path, matrix: Matrix) -> Path:
    """svgelements only notes a product with a matrix; this carries it out."""
    out = deepcopy(outline)  # Path(outline) would share its points
    out *= matrix
    out.reify()
    return out


@dataclass(frozen=True)
class Shape:
    """An outline (arcs and curves stay what they are) filled with a material. Make them with `rect`, `circle`, `polygon`, `path`."""

    outline: Path
    material: Material
    name: str = ""
    even_odd: bool = False

    @property
    def conductor(self) -> bool:
        return isinstance(self.material, str)

    @cached_property
    def _flat(self) -> tuple[shapely.Geometry, np.ndarray, np.ndarray, bool]:
        """The filled region, the ends of its segments, points along its curves, and whether it is all horizontals and verticals."""
        ends, curve, regions, square = [], [], {}, True
        for sub in self.outline.as_subpaths():
            ring: list[tuple[float, float]] = []
            for seg in Path(sub):
                if isinstance(seg, Move) or seg.end is None:
                    continue
                a, b = seg.start, seg.end
                if a is None or (a.x == b.x and a.y == b.y and isinstance(seg, (Line, Close))):
                    continue
                if isinstance(seg, (Line, Close)):
                    points = [(b.x, b.y)]
                    square &= abs(a.x - b.x) < 1e-9 or abs(a.y - b.y) < 1e-9
                else:
                    points = [(p.x, p.y) for p in (seg.point(t) for t in np.linspace(0, 1, _POINTS_PER_CURVE + 1)[1:])]
                    curve += points
                    square = False
                if not ring:
                    ring.append((a.x, a.y))
                ring += points
                ends += [(a.x, a.y), (b.x, b.y)]
            if len(ring) < 3:
                continue
            area = Polygon(ring)
            turn = 1 if area.exterior.is_ccw else -1
            area = shapely.make_valid(area)
            # how many times each region has been gone round
            new: dict[int, list] = {turn: [area]}
            for n, g in regions.items():
                new.setdefault(n, []).append(g.difference(area))
                new.setdefault(n + turn, []).append(g.intersection(area))
                new[turn][0] = new[turn][0].difference(g)
            regions = {n: shapely.union_all(g) for n, g in new.items()}
        filled = [g for n, g in regions.items() if (n % 2 if self.even_odd else n)]
        region = shapely.union_all(filled) if filled else Polygon()
        return region, np.reshape(ends, (-1, 2)), np.reshape(curve, (-1, 2)), square

    @property
    def region(self) -> shapely.Geometry:
        return self._flat[0]

    def moved(self, dx: float = 0.0, dy: float = 0.0) -> Shape:
        return replace(self, outline=transformed(self.outline, Matrix.translate(dx, dy)))


def rect(x: float, y: float, width: float, height: float, material: Material, name: str = "") -> Shape:
    """A rectangle by its centre."""
    return Shape(Path(Rect(x - width / 2, y - height / 2, width, height)), material, name)


def circle(x: float, y: float, radius: float, material: Material, name: str = "") -> Shape:
    return Shape(Path(Circle(cx=x, cy=y, r=radius)), material, name)


def polygon(points: Iterable[tuple[float, float]], material: Material, name: str = "") -> Shape:
    return path("M" + " L".join(f"{x!r},{y!r}" for x, y in ((float(a), float(b)) for a, b in points)) + "Z", material, name)


def path(d: str, material: Material, name: str = "", even_odd: bool = False) -> Shape:
    """SVG path data, in mm with y up."""
    return Shape(Path(d), material, name, even_odd)


@dataclass(frozen=True)
class Section:
    """A cross-section.

    `background` is the permittivity where nothing is drawn. `boundary` is what lies beyond `bounds` (x0, y0, x1, y1; the
    drawing's own extent if not given): "open" is the background without end, "ground" a grounded box, and "mirror" a wall no field
    crosses, as at the edge of an atlc bitmap or on a plane of symmetry."""

    shapes: Sequence[Shape]
    background: float = 1.0
    boundary: Boundary = "open"
    bounds: tuple[float, float, float, float] | None = None

    def __post_init__(self) -> None:
        if self.boundary not in ("open", "ground", "mirror"):
            raise ValueError(f"unknown boundary {self.boundary!r}: open, ground or mirror")
        for s in self.shapes:
            if s.region.is_empty:
                raise ValueError(f"shape {s.name or s.material!r} has no area")
            if not s.conductor and not s.material >= 1:
                raise ValueError(f"permittivity {s.material} is below 1")

    @cached_property
    def extent(self) -> tuple[float, float, float, float]:
        return self.bounds or tuple(float(v) for v in shapely.total_bounds([s.region for s in self.shapes]))  # type: ignore[return-value]

    @property
    def tolerance(self) -> float:
        x0, y0, x1, y1 = self.extent
        return _SAME * max(x1 - x0, y1 - y0)

    @cached_property
    def conductors(self) -> dict[str, shapely.Geometry]:
        """What is left to see of every net."""
        nets: dict[str, shapely.Geometry] = {}
        for s in self.shapes:
            nets = {net: g if net == s.material else g.difference(s.region) for net, g in nets.items()}
            if isinstance(s.material, str):
                nets[s.material] = nets[s.material].union(s.region) if s.material in nets else s.region
        nets = {n: g for n, g in nets.items() if g.area > self.tolerance**2}
        names = list(nets)
        for i, a in enumerate(names):
            for b in names[i + 1 :]:
                if nets[a].distance(nets[b]) < self.tolerance:
                    raise ValueError(f"nets {a!r} and {b!r} touch")
        return nets

    def permittivity_at(self, x: np.ndarray, y: np.ndarray) -> np.ndarray:
        """Of the insulators, drawn or not under a conductor."""
        eps = np.full(np.shape(x), float(self.background))
        for s in self.shapes:
            if not s.conductor:
                shapely.prepare(s.region)
                eps[shapely.contains_xy(s.region, x, y)] = s.material
        return eps

    def boxed(self, margin: float | None = None) -> Section:
        """The same in a grounded box, this far (mm) outside the drawing: what atlc needs."""
        if margin is None:
            return self if self.boundary == "ground" else replace(self, boundary="ground")
        x0, y0, x1, y1 = self.extent
        return replace(self, boundary="ground", bounds=(x0 - margin, y0 - margin, x1 + margin, y1 + margin))

    def solve(self, **options) -> Result:
        """See `tline2d.solver.solve`."""
        from .solver import solve

        return solve(self, **options)
