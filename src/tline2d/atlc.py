"""The real atlc (Kirkby, atlc.sourceforge.net) on the same drawing, as an independent answer.

atlc has one potential for each pixel, so thin conductors read high, less with every halving of the pixels. `compare_atlc` runs a
few sizes and compares where they are heading. It needs ground all round: with metal on an open edge atlc settles on a wrong answer."""

from __future__ import annotations

import os
import re
import shutil
import subprocess
import tempfile
import warnings
from collections.abc import Mapping, Sequence
from dataclasses import asdict, dataclass
from pathlib import Path

import numpy as np
from PIL import Image

from .bitmap import save_bmp
from .section import Section

_NUMBER = r"\s*([-+0-9.eE]+|inf|nan)"
_GREEN = (0, 255, 0)
ENVIRONMENT = "ATLC"  # names the program, or where it was installed


@dataclass(frozen=True)
class AtlcRun:
    values: dict[str, float]  # as atlc names them: Zo, Er, C, L; Zodd, Zeven, Zdiff, Zcomm for a pair
    output: str
    command: str
    px_mm: float | None = None

    @property
    def z(self) -> float:
        """Z0, or a pair's differential impedance."""
        return self.values["Zdiff"] if "Zdiff" in self.values else self.values["Zo"]


@dataclass(frozen=True)
class AtlcComparison:
    z_ohm: float  # tline2d's
    error: float  # and its own estimate of how far that is off, as a fraction
    runs: tuple[AtlcRun, ...]  # the pixels from large to small

    @property
    def atlc_limit_ohm(self) -> float:
        """Where atlc is heading as the pixels shrink: a parabola in the pixel's size through the last three, or a line through two."""
        last = self.runs[-3:]
        return float(np.polyfit([r.px_mm for r in last], [r.z for r in last], len(last) - 1)[-1])

    @property
    def difference(self) -> float:
        return self.z_ohm / self.atlc_limit_ohm - 1.0

    def as_dict(self) -> dict:
        return {"z_ohm": self.z_ohm, "error": self.error, "atlc_limit_ohm": self.atlc_limit_ohm, "difference": self.difference,
                "runs": [asdict(r) for r in self.runs]}  # fmt: skip

    def __str__(self) -> str:
        rows = [f"atlc, {r.px_mm:.4g} mm pixels  {r.z:8.3f} ohm" for r in self.runs]
        ours = f"tline2d                  {self.z_ohm:8.3f} ohm  ({100 * self.difference:+.2f} %)"
        return "\n".join([*rows, f"atlc, heading for        {self.atlc_limit_ohm:8.3f} ohm", ours])


def find_atlc() -> str | None:
    """The atlc that $ATLC names, or the one on the PATH."""
    given = os.environ.get(ENVIRONMENT)
    for c in (Path(given), Path(given) / "bin/atlc", Path(given) / "atlc") if given else ():
        if c.is_file() and os.access(c, os.X_OK):
            return str(c.resolve())
    return shutil.which("atlc")


def run_atlc(bmp: str | Path, definitions: Sequence[str] = (), *, cutoff: float | None = None, timeout_s: float = 3600.0) -> AtlcRun:
    """atlc's answer for a bitmap."""
    exe = find_atlc()
    if exe is None:
        raise FileNotFoundError(f"atlc is not on the PATH, and ${ENVIRONMENT} does not name it")
    image = np.asarray(Image.open(bmp).convert("RGB"))
    if not all((edge == _GREEN).all() for edge in (image[0], image[-1], image[:, 0], image[:, -1])):
        warnings.warn(f"{bmp} is not enclosed by ground: atlc can be far off", stacklevel=2)
    with tempfile.TemporaryDirectory(prefix="tline2d-") as folder:  # atlc writes beside its input
        shutil.copy(bmp, Path(folder) / "section.bmp")
        options = ["-s", "-S", *(["-c", str(cutoff)] if cutoff else []), *(o for d in definitions for o in ("-d", d))]
        done = subprocess.run([exe, *options, "section.bmp"], cwd=folder, capture_output=True, text=True, timeout=timeout_s, check=False)
    line = next((s for s in reversed(done.stdout.splitlines()) if "VERSION" in s), None)
    if done.returncode or line is None:
        raise RuntimeError(f"atlc failed ({done.returncode}): {(done.stderr or done.stdout).strip()}")
    values = {k: float(v) for k, v in re.findall(r"(\w+)=" + _NUMBER, line) if k != "VERSION"}
    return AtlcRun(values, line.strip(), " ".join(["atlc", *options, "section.bmp"]))


def compare_atlc(section: Section, px_mm: float | Sequence[float], *, margin: float | None = None, cutoff: float | None = None,
                 solve_options: Mapping | None = None) -> AtlcComparison:
    """Both solvers on this section in a grounded box, `margin` mm outside the drawing (at its bounds if not given).

    A single `px_mm` is the smallest pixel; atlc is then run at four times and twice that too."""
    sizes = sorted([4.0 * px_mm, 2.0 * px_mm, px_mm] if isinstance(px_mm, (int, float)) else px_mm, reverse=True)
    boxed = section.boxed(margin)
    ours = boxed.solve(**(solve_options or {}))
    runs = []
    with tempfile.TemporaryDirectory(prefix="tline2d-") as folder:
        for px in sizes:
            bmp = Path(folder) / "section.bmp"
            try:
                definitions = save_bmp(boxed, bmp, px)
            except ValueError as e:
                raise ValueError(f"{e}. atlc is run at {', '.join(f'{s:g}' for s in sizes)} mm: give smaller pixels") from e
            r = run_atlc(bmp, definitions, cutoff=cutoff)
            runs.append(AtlcRun(r.values, r.output, r.command, px))
    return AtlcComparison(ours.z_diff if len(ours.nets) == 2 else ours.z0, ours.error, tuple(runs))
