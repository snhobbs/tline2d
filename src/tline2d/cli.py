"""tline2d: impedance of a cross-section drawn in SVG or as an atlc bitmap.

tline2d solve line.svg                               impedance, permittivity, capacitance, inductance
tline2d solve line.bmp --material d2ff00=4.2         a colour atlc does not know
tline2d compare line.svg --margin 5 --px 0.02        the same in a grounded box, by tline2d and by atlc
tline2d convert line.svg line.bmp --margin 5 --px 0.02
tline2d convert line.bmp line.svg --px 0.02
tline2d resize line.bmp larger.bmp 4                 every pixel becomes 4 x 4"""

from __future__ import annotations

import argparse
import json
import sys
import warnings
from pathlib import Path

from .atlc import compare_atlc
from .bitmap import load_bmp, resize_bmp, save_bmp
from .section import Section
from .svg import _material, load_svg, save_svg

FIELD_RANGE = 100.0  # strongest to weakest field in a picture


def _load(a: argparse.Namespace) -> Section:
    materials = {c: _material(m) for c, m in (d.split("=", 1) for d in a.material)}
    if a.file.suffix.lower() == ".svg":
        return load_svg(a.file, materials, mm_per_unit=a.mm_per_unit)
    return load_bmp(a.file, a.px or 1.0, materials)


def _plot(section: Section, file: Path, options: dict) -> list[Path]:
    """Field strength and lines of equal voltage: one picture, or one for each mode of a pair, on the same scale."""
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    import numpy as np
    import shapely
    from matplotlib.colors import LogNorm

    r = section.solve(**options)
    x0, y0, x1, y1 = section.extent
    pad = 0.1 * max(x1 - x0, y1 - y0) if section.boundary == "open" else 0.0
    if len(r.nets) == 2:
        drives = {"odd": ("Odd mode, +1 V and -1 V", (1.0, -1.0)), "even": ("Even mode, +1 V and +1 V", (1.0, 1.0))}
    else:
        drives = {net: (f"{net} at 1 V", tuple(float(net == n) for n in r.nets)) for net in r.nets}
    fields = {name: r.field_strength(*volts) for name, (_, volts) in drives.items()}
    top = max(float(np.quantile(f, 0.999)) for f in fields.values())
    files = []
    for name, (title, volts) in drives.items():
        fig, ax = plt.subplots(figsize=(9, 6), layout="constrained")
        shown = np.clip(fields[name], top / FIELD_RANGE, top).T
        strength = ax.pcolormesh(r.x, r.y, shown, cmap="Blues", norm=LogNorm(top / FIELD_RANGE, top))
        lines = {"levels": [k / 10 for k in range(-9, 10)], "colors": "#666666", "linewidths": 0.6, "linestyles": "solid"}
        ax.contour(r.x, r.y, np.tensordot(volts, r.potential, 1).T, **lines)
        for region in section.conductors.values():
            for part in shapely.get_parts(region):
                ax.fill(*part.exterior.xy, color="#b87333")
        ax.set(xlim=(x0 - pad, x1 + pad), ylim=(y0 - pad, y1 + pad), aspect="equal", xlabel="mm", ylabel="mm", title=title)
        fig.colorbar(strength, ax=ax, label="field strength, V/mm", shrink=0.8)
        files.append(file if len(drives) == 1 else file.with_stem(f"{file.stem}-{name}"))
        fig.savefig(files[-1], dpi=130)
        plt.close(fig)
    return files


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(prog="tline2d", description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="command", required=True)
    for name in ("solve", "compare", "convert"):
        p = sub.add_parser(name)
        p.add_argument("file", type=Path)
        if name == "convert":
            p.add_argument("to", type=Path)
        p.add_argument("--material", action="append", default=[], metavar="COLOUR=X", help="a permittivity or a net for a fill colour")
        p.add_argument("--px", type=float, help="pixel size of a bitmap, mm")
        p.add_argument("--mm-per-unit", type=float, help="for an SVG without physical units")
        p.add_argument("--margin", type=float, help="put it in a grounded box this far outside the drawing, mm")
        if name != "convert":
            p.add_argument("--fine", type=float, help="cell at the conductors, mm")
            p.add_argument("--json", action="store_true")
        if name == "solve":
            p.add_argument("--plot", type=Path, help="picture of the field strength; of a pair, FILE-odd and FILE-even")
    p = sub.add_parser("resize", help="a bitmap with more pixels")
    p.add_argument("file", type=Path)
    p.add_argument("to", type=Path)
    p.add_argument("factor", type=int, help="pixels along each side of an old one")
    a = ap.parse_args(argv)
    warnings.showwarning = lambda message, *_: print(f"tline2d: {message}", file=sys.stderr)
    try:
        if a.command == "resize":
            width, height = resize_bmp(a.file, a.to, a.factor)
            print(f"{a.to}: {width} x {height} pixels")
            return 0
        section = _load(a)
        if a.margin is not None:
            section = section.boxed(a.margin)
        if a.command == "convert":
            if a.to.suffix.lower() == ".svg":
                save_svg(section, a.to)
            elif a.px is None:
                raise ValueError("a bitmap needs --px")
            else:
                print(" ".join(f"-d {d}" for d in save_bmp(section, a.to, a.px)))
            return 0
        options = {"fine": a.fine} if a.fine else {}
        if a.command == "compare":
            if a.file.suffix.lower() != ".svg":  # a bitmap's own pixels, and finer ones
                sizes = [(a.px or 1.0) / n for n in (1, 2, 3)]
            elif a.px is None:
                raise ValueError("compare needs --px, the smallest pixel for atlc")
            else:
                sizes = a.px
            c = compare_atlc(section, sizes, solve_options=options)
            print(json.dumps(c.as_dict(), indent=1) if a.json else c)
            return 0
        out = section.solve(**options).as_dict()
        print(json.dumps(out, indent=1) if a.json else "\n".join(f"{k:12} {v:.5g}" if isinstance(v, float) else f"{k:12} {v}" for k, v in out.items()))
        if a.plot:
            print(*_plot(section, a.plot, options), sep="\n", file=sys.stderr)
    except (ValueError, FileNotFoundError, RuntimeError) as e:
        print(f"tline2d: {e}", file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
