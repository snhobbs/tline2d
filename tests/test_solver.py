"""Against exact answers, and a blade against a separately written solver."""

import math
from dataclasses import replace

import numpy as np
import pytest
from scipy.special import ellipk

from tline2d import Section, circle, path, polygon, rect

ETA_OVER_2PI = 59.9585


@pytest.mark.parametrize("er", [1.0, 2.1])
@pytest.mark.parametrize("centre", [(0.0, 0.0), (0.13, 0.07)])
def test_coax(er, centre):
    r = Section([circle(*centre, 3, "ground"), circle(*centre, 2.3, er), circle(*centre, 0.7, "signal")]).solve()
    assert r.z0 == pytest.approx(ETA_OVER_2PI / math.sqrt(er) * math.log(2.3 / 0.7), rel=2e-3)
    assert r.eps_eff == pytest.approx(er, rel=1e-4)
    assert r.l_h_per_m[0, 0] == pytest.approx(2e-7 * math.log(2.3 / 0.7), rel=2e-3)


def test_coax_with_two_insulators():
    """Capacitors in series, met along a circle that no grid line follows."""
    r = Section([circle(0, 0, 3, "ground"), circle(0, 0, 2.3, 2.0), circle(0, 0, 1.3, 9.0), circle(0, 0, 0.7, "signal")]).solve()
    eps = math.log(2.3 / 0.7) / (math.log(2.3 / 1.3) / 2.0 + math.log(1.3 / 0.7) / 9.0)
    assert r.eps_eff == pytest.approx(eps, rel=1e-2)


@pytest.mark.parametrize("back", ["ground", "signal2"])
def test_two_wires_in_the_open(back):
    r = Section([circle(-2, 0, 1, back), circle(2, 0, 1, "signal")]).solve()
    assert r.z0 == pytest.approx(2 * ETA_OVER_2PI * math.acosh(2), rel=2e-3)


def test_very_thin_stripline():
    k, k1 = 1 / math.cosh(math.pi / 2), math.tanh(math.pi / 2)
    line = Section([rect(0, 0, 1, 1e-4, "signal")], boundary="ground", bounds=(-6, -0.5, 6, 0.5))
    assert line.solve().z0 == pytest.approx(ETA_OVER_2PI * math.pi / 2 * ellipk(k**2) / ellipk(k1**2), rel=2e-3)


def test_slanted_edges():
    """A square coax twice as wide outside as inside has C = 10.2341 eps0, whichever way it is turned."""

    def square(half, turn, material):
        c, s = math.cos(turn), math.sin(turn)
        return polygon([(x * c - y * s, x * s + y * c) for x, y in ((-half, -half), (half, -half), (half, half), (-half, half))], material)

    z = [Section([square(3, t, "ground"), square(2, t, 1.0), square(1, t, "signal")]).solve().z0 for t in (0.0, math.pi / 6)]
    assert z == pytest.approx([376.7303 / 10.2341] * 2, rel=5e-3)


def blade(width, gap, er):
    """Coplanar line on 1.6 mm of FR4 under 20 um of solder mask."""
    top, copper, film, half, edge = 0.8, 0.035, 0.02, 6.0, 0.5
    inner, outer = width / 2 + gap, half - edge
    grounds = [rect(q * (inner + outer) / 2, top + copper / 2, outer - inner, copper, "ground") for q in (-1, 1)]
    board, mask = rect(0, 0, 2 * half, 2 * top, 4.4), rect(0, top + (copper + film) / 2, 2 * half, copper + film, 3.5)
    return Section([board, mask, rect(0, top + copper / 2, width, copper, "signal"), *grounds], background=er)


@pytest.mark.parametrize(("gap", "z0", "eps_eff"), [(0.906, 42.357, 10.502), (0.259, 30.069, 9.282)])
def test_blade_under_solder_mask(gap, z0, eps_eff):
    """probesim.cpw2d of tdr-tines, which has a grounded wall at 80 mm; its cells follow the copper's edges."""
    r = replace(blade(1.0, gap, 20.0), boundary="ground", bounds=(-80, -80, 80, 80)).solve()
    assert r.z0 == pytest.approx(z0, rel=5e-3)
    assert r.eps_eff == pytest.approx(eps_eff, rel=2e-3)


def test_error_covers_the_error():
    line = Section([circle(0, 0, 3, "ground"), circle(0, 0, 2.3, 1.0), circle(0, 0, 0.7, "signal")])
    for fine in (0.4, 0.1):
        r = line.solve(fine=fine)
        assert abs(r.z0 / (ETA_OVER_2PI * math.log(2.3 / 0.7)) - 1) < 1.5 * r.error


def test_pair():
    """Far apart in a shielded strip, either line is alone; and a pair is as symmetric as its drawing."""
    box = {"boundary": "ground", "bounds": (-8, -0.5, 8, 0.5)}
    alone = Section([rect(-3, 0, 1, 0.1, "signal")], **box).solve().z0
    r = Section([rect(-3, 0, 1, 0.1, "signal"), rect(3, 0, 1, 0.1, "signal2")], **box).solve()
    assert r.z_diff == pytest.approx(2 * alone, rel=4e-3)
    assert r.z_common == pytest.approx(alone / 2, rel=4e-3)
    np.testing.assert_allclose(r.c_f_per_m, r.c_f_per_m[::-1, ::-1], rtol=1e-3)
    with pytest.raises(ValueError, match="2 signals"):
        _ = r.z0


def test_floating_conductor():
    """A thin foil halfway between two plates changes nothing if it is left alone, and halves the distance if it is grounded."""

    def plates(foil):
        between = [rect(0, 0.5, 40, 0.01, foil)] if foil else []
        plate = [rect(0, 1.05, 40, 0.1, "signal"), rect(0, -0.05, 40, 0.1, "ground")]
        return Section([*plate, *between], boundary="mirror").solve().z0

    assert plates("float") == pytest.approx(plates(None) * 0.99, rel=2e-3)
    assert plates("ground") == pytest.approx(plates(None) * 0.495, rel=5e-3)


def test_later_shapes_paint_over_earlier_ones():
    hidden = Section([rect(0, 0, 1, 1, "signal"), circle(0, 0, 3, "ground"), circle(0, 0, 2.3, 1.0), circle(0, 0, 0.7, "signal")])
    assert hidden.solve().z0 == pytest.approx(ETA_OVER_2PI * math.log(2.3 / 0.7), rel=2e-3)


def test_hole():
    """A ring as one path: holes by direction and by the even-odd rule."""
    ring = "M3,0 A3,3 0 1 1 -3,0 A3,3 0 1 1 3,0 Z M2.3,0 A2.3,2.3 0 1 {0} -2.3,0 A2.3,2.3 0 1 {0} 2.3,0 Z"
    want = ETA_OVER_2PI * math.log(2.3 / 0.7)
    for shape in (path(ring.format(0), "ground"), path(ring.format(1), "ground", even_odd=True)):
        assert Section([shape, circle(0, 0, 0.7, "signal")]).solve().z0 == pytest.approx(want, rel=2e-3)


@pytest.mark.parametrize(
    ("shapes", "message"),
    [
        ([rect(0, 0, 1, 1, "signal")], "no 'ground'"),
        ([rect(0, 0, 1, 1, "ground")], "no signal"),
        ([rect(0, 0, 1, 1, "signal"), rect(1, 0, 1, 1, "ground")], "touch"),
        ([rect(0, 0, 1, 1, 0.5)], "below 1"),
        ([rect(0, 0, 1, 0, "signal")], "no area"),
    ],
)
def test_mistakes(shapes, message):
    with pytest.raises(ValueError, match=message):
        Section(shapes).solve()


def test_field_strength_of_a_pair():
    """Between two round wires, from the exact field of their line charges; none there in the even mode."""
    pitch, radius = 6.35, 1.5
    pair = Section([circle(-pitch / 2, 0, radius, "signal"), circle(pitch / 2, 0, radius, "signal2")]).boxed(80)
    r = pair.solve()
    i, j = np.searchsorted(r.x, 0.0), np.searchsorted(r.y, 0.0)
    at = math.sqrt((pitch / 2) ** 2 - radius**2)  # of the line charges
    odd = 2.0 / (at * math.acosh(pitch / 2 / radius))  # 2 V between the wires
    assert r.field_strength(1, -1)[i, j] == pytest.approx(odd, rel=0.02)
    assert r.field_strength(1, 1)[i, j] < 0.05 * odd
    with pytest.raises(ValueError, match="voltages"):
        r.field_strength(1)
