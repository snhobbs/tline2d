"""Cross-sections as SVG drawings, in mm.

A shape's material is, in this order: its `data-material` attribute (a permittivity or the name of a net), the caller's `materials`
for its fill colour, atlc's colour table. Attributes and colours may sit on the group around it. Sizes come from the drawing's
width and height in mm, cm or in, as Inkscape writes them. Text is left out; an outline without a fill is an error, since it is not
clear what is copper (Inkscape: Path > Stroke to Path)."""

from __future__ import annotations

import io
import re
import warnings
import xml.etree.ElementTree as ET
from collections.abc import Mapping
from pathlib import Path
from xml.sax.saxutils import quoteattr

import svgelements as se

from .colours import colours_for, meanings
from .section import Material, Section, Shape, transformed

ATTRIBUTE = "data-material"
_ROOT = {"background": "data-background", "boundary": "data-boundary", "bounds": "data-bounds"}
_MM = {"mm": 1.0, "cm": 10.0, "in": 25.4, "pt": 25.4 / 72.0, "pc": 25.4 / 6.0}
_LENGTH = re.compile(r"\s*([-+0-9.eE]+?)\s*([a-z%]*)\s*$")
_MARGIN = 0.05  # round an exported drawing, x its size


def _scale(root: ET.Element, file: str | Path) -> float:
    """mm for each of the drawing's units."""
    box = [float(v) for v in re.split(r"[\s,]+", root.get("viewBox", "").strip()) if v]
    size = []
    for k, name in enumerate(("width", "height")):
        found = _LENGTH.match(root.get(name, ""))
        if not found or found[2] not in _MM:
            raise ValueError(f"{file}: {name}={root.get(name)!r} does not say how large this is: give `mm_per_unit`")
        # without a viewBox the units are CSS pixels
        size.append(float(found[1]) * _MM[found[2]] / box[2 + k] if len(box) == 4 else 25.4 / 96.0)
    if abs(size[0] / size[1] - 1.0) > 0.01:
        raise ValueError(f"{file}: width, height and viewBox give {size[0]:g} mm across and {size[1]:g} mm up for one unit")
    return size[0]


def _material(text: str) -> Material:
    try:
        return float(text)
    except ValueError:
        return text.strip()


def load_svg(file: str | Path, materials: Mapping[str | int, Material] | None = None, *, mm_per_unit: float | None = None) -> Section:
    """Read a drawing. `materials` gives fill colours a meaning: {"#d2ff00": 4.2, "#b87333": "signal"}.

    `mm_per_unit` is for a drawing whose width and height have no physical units."""
    root = ET.fromstring(Path(file).read_bytes())
    mm = mm_per_unit or _scale(root, file)
    settings = {k: root.get(a) for k, a in _ROOT.items()}
    for name in ("width", "height", "viewBox"):  # so that everything below is in the drawing's own units
        root.attrib.pop(name, None)
    known, shapes, skipped = meanings(materials), [], 0
    to_mm = se.Matrix(f"scale({mm!r},{-mm!r})")
    for e in se.SVG.parse(io.BytesIO(ET.tostring(root)), reify=True).elements():
        if isinstance(e, se.Image):
            raise ValueError(f"{file}: holds a picture ({e.id}); load it with load_bmp")
        if isinstance(e, se.Text):
            skipped += 1
        if not isinstance(e, se.Shape) or e.values.get("display") == "none" or e.values.get("visibility") == "hidden":
            continue
        name = e.values.get("{http://www.inkscape.org/namespaces/inkscape}label") or e.id or type(e).__name__.lower()
        given, fill = e.values.get(ATTRIBUTE), e.fill.value if e.fill is not None else None
        if given is None and fill is None:
            if e.stroke is None or e.stroke.value is None:
                continue
            raise ValueError(f"{file}: {name} is an outline without a fill: fill it, or turn the stroke into a path")
        outline = se.Path(e)
        if not len(outline):
            continue
        if given is not None:
            material = _material(given)
        else:
            colour = e.fill.red << 16 | e.fill.green << 8 | e.fill.blue
            if colour not in known:
                raise ValueError(f"{file}: no material for the colour #{colour:06x} of {name}; name it in `materials`")
            material = known[colour]
        shapes.append(Shape(transformed(outline, to_mm), material, name, e.values.get("fill-rule") == "evenodd"))
    if skipped:
        warnings.warn(f"{file}: left out {skipped} pieces of text", stacklevel=2)
    if not shapes:
        raise ValueError(f"{file}: nothing to solve in it")
    bounds = tuple(float(v) for v in settings["bounds"].split()) if settings["bounds"] else None
    return Section(shapes, float(settings["background"] or 1.0), settings["boundary"] or "open", bounds)  # type: ignore[arg-type]


def save_svg(section: Section, file: str | Path) -> None:
    """Write a drawing to scale, with its arcs and curves as such. `load_svg` gives the same section back."""
    x0, y0, x1, y1 = section.extent
    margin = _MARGIN * max(x1 - x0, y1 - y0)
    x0, y0, x1, y1 = x0 - margin, y0 - margin, x1 + margin, y1 + margin
    colours = colours_for([section.background, *(s.material for s in section.shapes)])
    root = {_ROOT["background"]: f"{section.background!r}", _ROOT["boundary"]: section.boundary}
    if section.bounds:
        root[_ROOT["bounds"]] = " ".join(repr(float(v)) for v in section.bounds)
    lines = [
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{x1 - x0:.9g}mm" height="{y1 - y0:.9g}mm" '
        f'viewBox="{x0:.9g} {-y1:.9g} {x1 - x0:.9g} {y1 - y0:.9g}" ' + " ".join(f"{k}={quoteattr(v)}" for k, v in root.items()) + ">"
    ]
    for s in section.shapes:
        d = transformed(s.outline, se.Matrix("scale(1,-1)")).d()
        rule = ' fill-rule="evenodd"' if s.even_odd else ""
        title = f"<title>{(s.name or str(s.material)).replace('&', '&amp;').replace('<', '&lt;')}</title>"
        lines.append(f'  <path fill="#{colours[s.material]:06x}"{rule} {ATTRIBUTE}={quoteattr(str(s.material))} d="{d}">{title}</path>')
    Path(file).write_text("\n".join([*lines, "</svg>", ""]))
