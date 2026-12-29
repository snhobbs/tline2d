"""Against atlc 4.6.1. data/atlc.json holds what it answered, so this needs no atlc; with one ($ATLC, or on the PATH) it is asked again.

    ATLC=/path/to/atlc python tests/test_atlc.py        # write the file again"""

import json
from pathlib import Path

import pytest

from tline2d import AtlcComparison, AtlcRun, Section, circle, compare_atlc, find_atlc, rect

RECORD = Path(__file__).parent / "data/atlc.json"
AGREE = 0.007
# a drawing, and pixels that fit it
SECTIONS = {
    "microstrip": (
        Section([rect(0, -0.105, 2.8, 0.21, 4.8), rect(0, 0.0175, 0.35, 0.035, "signal")], boundary="ground", bounds=(-1.4, -0.21, 1.4, 0.98)),
        (0.0175, 0.00875, 0.004375),
    ),
    "coupled microstrip": (
        Section(
            [rect(0, -0.42, 5.88, 0.84, 4.4), rect(-0.7, 0.07, 0.98, 0.14, "signal"), rect(0.7, 0.07, 0.98, 0.14, "signal2")],
            boundary="ground",
            bounds=(-2.94, -0.84, 2.94, 2.1),
        ),
        (0.07, 0.035, 0.0175),
    ),
    "wire in a box, half in an insulator": (
        Section([rect(0, -1, 8, 2, 6.0), circle(0, 0, 0.8, "signal")], boundary="ground", bounds=(-4, -2, 4, 2)),
        (0.08, 0.04, 0.02),
    ),
}


@pytest.mark.parametrize("name", SECTIONS)
def test_agrees_with_what_atlc_said(name):
    section, _ = SECTIONS[name]
    r = section.solve()
    recorded = tuple(AtlcRun(**run) for run in json.loads(RECORD.read_text())[name])
    c = AtlcComparison(r.z_diff if len(r.nets) == 2 else r.z0, r.error, recorded)
    print(f"{name}\n{c}")
    assert abs(c.difference) < AGREE


@pytest.mark.skipif(find_atlc() is None, reason="needs atlc")
def test_atlc_still_says_so():
    section, sizes = SECTIONS["microstrip"]
    c = compare_atlc(section, sizes[:2])
    for run, recorded in zip(c.runs, json.loads(RECORD.read_text())["microstrip"]):
        assert run.z == pytest.approx(recorded["values"]["Zo"], rel=1e-3)


if __name__ == "__main__":
    out = {}
    for name, (section, sizes) in SECTIONS.items():
        c = compare_atlc(section, sizes)
        print(f"{name}\n{c}\n")
        out[name] = c.as_dict()["runs"]
    RECORD.write_text(json.dumps(out, indent=1) + "\n")
