"""Bitmaps as atlc and ATLC2 have them: 24 bits, uncompressed, one colour for each material."""

from __future__ import annotations

import warnings
from collections.abc import Mapping
from pathlib import Path

import numpy as np
import shapely
from PIL import Image
from scipy import ndimage

from .colours import TABLE, colours_for, meanings
from .section import GROUND, Material, Section, path

_NEIGHBOURS = np.ones((3, 3))


def _path_data(region: shapely.Geometry) -> str:
    rings = [r for p in shapely.get_parts(region) for r in (p.exterior, *p.interiors)]
    return " ".join("M" + " L".join(f"{x!r},{y!r}" for x, y in ((float(a), float(b)) for a, b in r.coords[:-1])) + "Z" for r in rings)


def load_bmp(file: str | Path, px_mm: float = 1.0, materials: Mapping[str | int, Material] | None = None) -> Section:
    """Read any image Pillow can. Impedances do not depend on `px_mm`; a bitmap does not say it, so give it if sizes matter.

    `materials` are colours beyond atlc's table, or instead of it: {"#d2ff00": 4.2}. The edge of the image is a mirror, as in atlc."""
    image = np.asarray(Image.open(file).convert("RGB")).astype(np.int64)[::-1]
    packed = (image[..., 0] << 16) | (image[..., 1] << 8) | image[..., 2]
    known, shapes = meanings(materials), []
    colours = [int(c) for c in np.unique(packed)]
    unknown = [f"#{c:06x} ({np.sum(packed == c)} pixels)" for c in colours if c not in known]
    if unknown:
        raise ValueError(f"{file}: no material for {', '.join(unknown[:6])}{' ...' if len(unknown) > 6 else ''}; name them in `materials`")
    for colour in sorted(colours, key=lambda c: isinstance(known[c], str)):
        if known[colour] == 1.0:
            continue
        padded = np.pad(packed == colour, ((0, 0), (1, 1))).astype(np.int8)
        row, start = np.nonzero(np.diff(padded, axis=1) == 1)
        _, stop = np.nonzero(np.diff(padded, axis=1) == -1)
        region = shapely.union_all(shapely.box(start, row, stop, row + 1)).simplify(0)
        shapes.append(path(_path_data(shapely.transform(region, lambda p: p * px_mm)), known[colour], f"#{colour:06x}"))
    return Section(shapes, boundary="mirror", bounds=(0.0, 0.0, packed.shape[1] * px_mm, packed.shape[0] * px_mm))


def resize_bmp(file: str | Path, to: str | Path, factor: int) -> tuple[int, int]:
    """Write a bitmap with every pixel as `factor` x `factor` of them, and return its new width and height.

    The drawing and its colours, known or not, stay exactly the same: only atlc's error from the size of its pixels shrinks. A slope
    or a curve keeps the steps it was drawn with; for finer steps write it anew from an SVG."""
    if factor != int(factor) or factor < 1:
        raise ValueError(f"cannot make {factor} pixels out of one: give a whole number, 1 or more")
    image = Image.open(file).convert("RGB")
    larger = image.resize((image.width * int(factor), image.height * int(factor)), Image.Resampling.NEAREST)
    larger.save(to, format="BMP")
    return larger.size


def _pieces(mask: np.ndarray) -> int:
    return int(ndimage.label(mask, _NEIGHBOURS)[1])


def _pixels(section: Section, px_mm: float) -> tuple[np.ndarray, list[Material]]:
    x0, y0, x1, y1 = section.extent
    nx, ny = (max(round((b - a) / px_mm), 1) for a, b in ((x0, x1), (y0, y1)))
    x, y = np.meshgrid(x0 + (np.arange(nx) + 0.5) * px_mm, y0 + (np.arange(ny) + 0.5) * px_mm)
    eps, metal = section.permittivity_at(x, y), section.conductors
    order: list[Material] = [float(e) for e in np.unique(eps)]
    codes = np.searchsorted(order, eps)
    view = shapely.box(x0, y0, x1, y1)
    for net, region in metal.items():
        shapely.prepare(region)
        codes[shapely.contains_xy(region, x, y)] = len(order)
        order.append(net)
        drawn, wanted = _pieces(codes == len(order) - 1), len(shapely.get_parts(region.intersection(view).buffer(section.tolerance)))
        if drawn != wanted:
            raise ValueError(f"net {net!r} has {wanted} pieces but {drawn} in pixels of {px_mm:g} mm, which are too large")
    covered = shapely.union_all(list(metal.values()))
    for s in section.shapes:
        if s.conductor:
            continue
        seen = s.region.intersection(view).difference(covered)
        thin = seen.area > 0 and seen.buffer(-0.499 * px_mm).area == 0
        if thin:
            raise ValueError(f"{s.name or 'a layer'} of permittivity {s.material:g} is thinner than a pixel of {px_mm:g} mm")
    ends = np.concatenate([(s._flat[1] - (x0, y0)) / px_mm for s in section.shapes])
    ends = ends[np.all((ends >= 0) & (ends <= (nx, ny)), axis=1)]
    off = float(np.max(np.abs(ends - np.round(ends)), initial=0.0))
    if off > 0.02:
        warnings.warn(f"edges move by up to {off * px_mm:.3g} mm to fit pixels of {px_mm:g} mm", stacklevel=3)
    return codes, order


def save_bmp(section: Section, file: str | Path, px_mm: float) -> list[str]:
    """Write atlc's kind of bitmap, with a frame of ground pixels round a grounded box, and return the definitions ("d2ff00=4.2", for
    atlc's -d) of the colours atlc does not know. Fails if something is too thin to be drawn."""
    if section.boundary == "open":
        raise ValueError("a bitmap has an edge: say what is there with section.boxed(margin), or boundary='mirror' and bounds")
    codes, order = _pixels(section, px_mm)
    if section.boundary == "ground":
        if GROUND not in order:
            order.append(GROUND)
        codes = np.pad(codes, 1, constant_values=order.index(GROUND))
    colours = colours_for(order)
    packed = np.array([colours[m] for m in order])[codes][::-1]
    Image.fromarray(np.stack([packed >> 16 & 255, packed >> 8 & 255, packed & 255], axis=-1).astype(np.uint8)).save(file, format="BMP")
    return [f"{colours[m]:06x}={m!r}" for m in order if not isinstance(m, str) and TABLE.get(colours[m]) != m]


