"""Impedance of a transmission line from its cross-section.

    from tline2d import Section, rect
    line = Section([rect(0, -0.1, 10, 0.2, 4.4), rect(0, -0.2175, 10, 0.035, "ground"), rect(0, 0.0175, 0.35, 0.035, "signal")])
    line.solve().z0

Drawings come from Python (`rect`, `circle`, `polygon`, `path`), SVG (`load_svg`) or atlc's bitmaps (`load_bmp`), and go
to both. `compare_atlc` runs the real atlc on the same drawing.

SPDX-License-Identifier: GPL-2.0-or-later. The colour table is that of atlc, (C) 2002 Dr. David Kirkby; see README.md."""

from .atlc import AtlcComparison, AtlcRun, compare_atlc, find_atlc, run_atlc
from .bitmap import load_bmp, resize_bmp, save_bmp
from .section import GROUND, SIGNAL, SIGNAL2, Section, Shape, circle, path, polygon, rect
from .solver import Result
from .svg import load_svg, save_svg

__all__ = [
    "GROUND",
    "SIGNAL",
    "SIGNAL2",
    "AtlcComparison",
    "AtlcRun",
    "Result",
    "Section",
    "Shape",
    "circle",
    "compare_atlc",
    "find_atlc",
    "load_bmp",
    "load_svg",
    "path",
    "polygon",
    "rect",
    "resize_bmp",
    "run_atlc",
    "save_bmp",
    "save_svg",
]
