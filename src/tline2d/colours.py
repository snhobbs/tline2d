"""What fill colours mean, in SVG files and bitmaps alike.

The colours and permittivities are those of atlc 4.6.1 (src/Erdata.h), Copyright (C) 2002 Dr. David Kirkby, GPL-2.0-or-later."""

from __future__ import annotations

from collections.abc import Iterable, Mapping

from .section import GROUND, SIGNAL, SIGNAL2, Material

NETS: dict[int, str] = {0xFF0000: SIGNAL, 0x00FF00: GROUND, 0x0000FF: SIGNAL2}
PERMITTIVITIES: dict[int, float] = {
    0xFFFFFF: 1.0, 0xFFCACA: 1.0006, 0x8235EF: 2.1, 0x8E8E8E: 2.2, 0xFF00FF: 2.33, 0xFFFF00: 2.5, 0xEFCC1A: 3.3, 0xBC7F60: 3.335,
    0xDFF788: 3.7, 0x1AEFB3: 4.8, 0x696969: 6.15, 0xDCDCDC: 10.2, 0xD5A04D: 100.0,
}  # fmt: skip
TABLE: dict[int, Material] = {**NETS, **PERMITTIVITIES}
_SPARE = (0x4FA3E0, 0xE0A04F, 0x9C7FD0, 0x5FB08A, 0xC9708F, 0xA8B04A, 0x6F87A8, 0xB58863)  # for materials the table does not have


def parse_colour(text: str | int) -> int:
    return text if isinstance(text, int) else int(text.lower().removeprefix("0x").lstrip("#"), 16)


def meanings(materials: Mapping[str | int, Material] | None) -> dict[int, Material]:
    """The table with the caller's colours over it."""
    return TABLE | {parse_colour(k): v for k, v in (materials or {}).items()}


def colours_for(materials: Iterable[Material]) -> dict[Material, int]:
    """A colour of its own for every material: the table's if it is there."""
    known = {v: k for k, v in TABLE.items()}
    wanted = list(dict.fromkeys(materials))
    out = {m: known[m] for m in wanted if m in known}
    taken, n = set(TABLE), 0
    for m in wanted:
        if m in out:
            continue
        colour = _SPARE[n % len(_SPARE)] + 0x010307 * (n // len(_SPARE))
        while colour in taken:
            colour += 1
        out[m] = colour
        taken.add(colour)
        n += 1
    return out
