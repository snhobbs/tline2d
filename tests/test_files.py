"""Bitmaps and SVG drawings, in and out."""

import math
from dataclasses import replace
from pathlib import Path

import numpy as np
import pytest
import svgelements as se
from PIL import Image

from tline2d import Section, circle, load_bmp, load_svg, path, rect, resize_bmp, save_bmp, save_svg
from tline2d.cli import main

DATA = Path(__file__).parent / "data"
MICROSTRIP = Section(
    [rect(0, -0.1, 3, 0.2, 4.4, "core"), rect(0, 0.0175, 0.35, 0.035, "signal")], boundary="ground", bounds=(-1.505, -0.2, 1.505, 0.85)
)
COAX = Section([circle(0, 0, 3, "ground"), circle(0, 0, 2.3, 2.1), circle(0, 0, 0.7, "signal")])
INKSCAPE = """<svg xmlns="http://www.w3.org/2000/svg" xmlns:inkscape="http://www.inkscape.org/namespaces/inkscape"
  width="{w}" height="{h}" viewBox="{box}">{body}</svg>"""


def drawing(tmp_path, body, w="20mm", h="10mm", box="0 0 200 100"):
    file = tmp_path / "in.svg"
    file.write_text(INKSCAPE.format(w=w, h=h, box=box, body=body))
    return file


def test_bitmap_and_back(tmp_path):
    defs = save_bmp(MICROSTRIP, tmp_path / "a.bmp", 0.005 / 2)
    assert defs[0].endswith("=4.4")
    head = (tmp_path / "a.bmp").read_bytes()[:34]
    assert head[:2] == b"BM"
    assert (head[28], head[30]) == (24, 0)  # bits, compression
    again = load_bmp(tmp_path / "a.bmp", 0.0025, {defs[0].split("=")[0]: 4.4})
    assert again.solve().z0 == pytest.approx(MICROSTRIP.solve().z0, rel=5e-3)


def test_atlc2_drawing():
    """The user's 1.6 mm board, drawn for ATLC2: which way up it is, what it holds, and a size that does not matter."""
    file = DATA / "atlc2-pcb.bmp"
    a, b = load_bmp(file), load_bmp(file, 0.1)
    assert {s.material for s in a.shapes} == {4.8, "ground", "signal"}
    pixels = np.asarray(Image.open(file).convert("RGB"))
    for s, colour in zip(a.shapes, [(0x1A, 0xEF, 0xB3), None, None]):
        if colour:
            rows, cols = np.nonzero((pixels == colour).all(axis=-1))
            assert s.region.area == len(rows)
            assert s.region.centroid.y == pytest.approx(pixels.shape[0] - rows.mean() - 0.5)
            assert s.region.centroid.x == pytest.approx(cols.mean() + 0.5)
    assert a.solve().z0 == pytest.approx(b.solve().z0, rel=1e-6)


def test_resize(tmp_path):
    """The same drawing with more pixels, whatever its colours mean."""
    before = np.asarray(Image.open(DATA / "atlc2-pcb.bmp").convert("RGB"))
    assert resize_bmp(DATA / "atlc2-pcb.bmp", tmp_path / "a.bmp", 3) == (873, 453)
    after = np.asarray(Image.open(tmp_path / "a.bmp"))
    np.testing.assert_array_equal(after, before.repeat(3, axis=0).repeat(3, axis=1))
    a, b = load_bmp(DATA / "atlc2-pcb.bmp", 0.3), load_bmp(tmp_path / "a.bmp", 0.1)
    assert [s.region.area for s in a.shapes] == pytest.approx([s.region.area for s in b.shapes])
    assert a.extent == pytest.approx(b.extent)
    for factor in (0, 1.5):
        with pytest.raises(ValueError, match="whole number"):
            resize_bmp(DATA / "atlc2-pcb.bmp", tmp_path / "b.bmp", factor)


def test_unknown_colour(tmp_path):
    Image.new("RGB", (4, 4), (1, 2, 3)).save(tmp_path / "a.bmp")
    with pytest.raises(ValueError, match="#010203"):
        load_bmp(tmp_path / "a.bmp")


def test_too_thin_for_the_pixels(tmp_path):
    film = replace(MICROSTRIP, shapes=[*MICROSTRIP.shapes[:1], rect(0, 0.0275, 3, 0.055, 3.5, "mask"), MICROSTRIP.shapes[1]])
    save_bmp(film, tmp_path / "a.bmp", 0.005)
    with pytest.raises(ValueError, match="too large|thinner"):
        save_bmp(film, tmp_path / "a.bmp", 0.1)
    with pytest.raises(ValueError, match="edge"):
        save_bmp(replace(MICROSTRIP, boundary="open"), tmp_path / "a.bmp", 0.01)


@pytest.mark.parametrize("section", [MICROSTRIP, COAX, replace(COAX, background=3.3)])
def test_svg_and_back(tmp_path, section):
    save_svg(section, tmp_path / "a.svg")
    again = load_svg(tmp_path / "a.svg")
    assert (again.background, again.boundary, again.bounds) == (section.background, section.boundary, section.bounds)
    assert [s.material for s in again.shapes] == [s.material for s in section.shapes]
    assert again.solve().z0 == pytest.approx(section.solve().z0, rel=1e-4)


def test_arcs_stay_arcs(tmp_path):
    save_svg(COAX, tmp_path / "a.svg")
    for s in load_svg(tmp_path / "a.svg").shapes:
        assert sum(isinstance(seg, se.Arc) for seg in s.outline) == 4


def test_inkscape_drawing_of_three_tines():
    """The user's: two red tines and a blue one between them, without a ground, in an insulator that ends with the page."""
    s = load_svg(DATA / "three-tines.svg")
    assert [x.material for x in s.shapes] == [4.8, "signal", "signal2", "signal"]
    assert s.shapes[1].region.bounds[2] - s.shapes[1].region.bounds[0] == pytest.approx(3.14, rel=1e-6)
    everywhere = replace(s, shapes=s.shapes[1:])
    # thin wires, half the current back in each outer one
    d, r = 12.70, 1.57
    assert everywhere.solve().z0 == pytest.approx(59.9585 * (1.5 * math.log(d / r) - 0.5 * math.log(2)), rel=1.5e-2)
    assert 0.8 * 4.8 < s.solve().eps_eff < 4.8


def test_sizes_transforms_and_colours(tmp_path):
    body = """<g transform="translate(10,20) scale(2)"><rect x="5" y="5" width="20" height="10" style="fill:#ff0000"/></g>
      <g fill="#00ff00"><circle cx="150" cy="50" r="10"/></g><rect data-material="4.4" x="0" y="90" width="200" height="10" fill="#123456"/>
      <rect width="9" height="9" style="fill:#ff0000;display:none"/>"""
    signal, ground, board = load_svg(drawing(tmp_path, body)).shapes
    assert signal.material, ground.material == ("signal", "ground")
    assert signal.region.bounds == pytest.approx((2, -5, 6, -3))  # 0.1 mm for a unit, y up
    assert ground.region.area == pytest.approx(math.pi, rel=1e-3)
    assert board.material == 4.4


def test_sizes_without_a_viewbox(tmp_path):
    file = tmp_path / "a.svg"
    file.write_text('<svg xmlns="http://www.w3.org/2000/svg" width="1in" height="1in"><rect width="96" height="48" fill="#f00"/></svg>')
    assert load_svg(file).shapes[0].region.bounds == pytest.approx((0, -12.7, 25.4, 0))


def test_sizes_have_to_be_given(tmp_path):
    file = drawing(tmp_path, '<rect width="10" height="10" fill="red"/>', w="200", h="100")
    with pytest.raises(ValueError, match="mm_per_unit"):
        load_svg(file)
    assert load_svg(file, mm_per_unit=0.5).shapes[0].region.bounds == pytest.approx((0, -5, 5, 0))


@pytest.mark.parametrize(
    ("body", "message"),
    [
        ('<rect width="9" height="9" fill="#123456"/>', "#123456"),
        ('<path d="M0,0 L9,9" fill="none" stroke="#f00"/>', "outline"),
        ('<image width="9" height="9" href="a.png"/>', "picture"),
        ("", "nothing"),
    ],
)
def test_what_an_svg_cannot_hold(tmp_path, body, message):
    with pytest.raises(ValueError, match=message):
        load_svg(drawing(tmp_path, body))


def test_text_is_left_out(tmp_path):
    with pytest.warns(UserWarning, match="text"):
        s = load_svg(drawing(tmp_path, '<rect width="9" height="9" fill="#f00"/><text x="1" y="1">75 ohm</text>'))
    assert len(s.shapes) == 1


def test_command_line(tmp_path, capsys):
    save_svg(MICROSTRIP, tmp_path / "a.svg")
    assert main(["convert", str(tmp_path / "a.svg"), str(tmp_path / "a.bmp"), "--px", "0.005"]) == 0
    material = capsys.readouterr().out.split()[1]
    z = []
    for args in (["a.svg"], ["a.bmp", "--px", "0.005", "--material", material]):
        assert main(["solve", str(tmp_path / args[0]), *args[1:]]) == 0
        z.append(float(capsys.readouterr().out.split("z0_ohm")[1].split()[0]))
    assert z[0] == pytest.approx(z[1], rel=1e-2)
    assert main(["resize", str(tmp_path / "a.bmp"), str(tmp_path / "b.bmp"), "2"]) == 0
    assert "pixels" in capsys.readouterr().out
    assert main(["solve", str(tmp_path / "a.bmp")]) == 1
    assert "no material" in capsys.readouterr().err


def test_path_data_is_y_up():
    assert path("M0,0 L2,0 L2,1 L0,1 Z", 2.0).region.bounds == (0, 0, 2, 1)


def test_bitmap_of_shapes_a_rounding_error_apart(tmp_path):
    """0.035 + 0.5 / 2 - 0.5 / 2 is not 0.035: a block drawn on a strip is still one conductor with it."""
    strip, block = rect(0, 0.0175, 0.6, 0.035, "signal"), rect(0, 0.035 + 0.25 + 1e-15, 0.5, 0.5, "signal")
    line = Section([strip, block], boundary="ground", bounds=(-2, -1, 2, 2))
    assert len(line.conductors["signal"].geoms) == 2
    save_bmp(line, tmp_path / "line.bmp", 0.035)


def test_saving_and_moving_leave_the_drawing_alone(tmp_path):
    section = Section([rect(3, 1, 2, 1, "signal"), circle(1, 5, 0.5, "ground")])
    before = [s.outline.d() for s in section.shapes]
    for name in ("a.svg", "b.svg"):
        save_svg(section, tmp_path / name)
    assert (tmp_path / "a.svg").read_text() == (tmp_path / "b.svg").read_text()
    section.shapes[0].moved(1, 1)
    assert [s.outline.d() for s in section.shapes] == before
