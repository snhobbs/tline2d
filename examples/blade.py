"""A 75 ohm coplanar blade under solder mask: its impedance in air, soil and water, and its drawing as SVG and for atlc."""

import sys
from dataclasses import replace
from pathlib import Path

from tline2d import Section, rect, save_bmp, save_svg

TOP, COPPER, MASK, WIDTH, GAP = 0.8, 0.035, 0.02, 1.0, 0.906
INNER, OUTER = WIDTH / 2 + GAP, 5.5
blade = Section([
    rect(0, 0, 12, 2 * TOP, 4.4, "board"),
    rect(0, TOP + (COPPER + MASK) / 2, 12, COPPER + MASK, 3.5, "solder mask"),
    rect(0, TOP + COPPER / 2, WIDTH, COPPER, "signal"),
    *(rect(q * (INNER + OUTER) / 2, TOP + COPPER / 2, OUTER - INNER, COPPER, "ground") for q in (-1, 1)),
])  # fmt: skip

if __name__ == "__main__":
    for name, er in (("air", 1.0), ("moist soil", 10.0), ("wet soil", 25.0), ("water", 80.0)):
        r = replace(blade, background=er).solve()
        print(f"{name:10} {r.z0:6.1f} ohm, eps_eff {r.eps_eff:5.2f}")
    if len(sys.argv) > 1:
        folder = Path(sys.argv[1])
        save_svg(blade, folder / "blade.svg")
        print("atlc", *(f"-d {d}" for d in save_bmp(blade.boxed(3.0), folder / "blade.bmp", 0.01)), "blade.bmp")
