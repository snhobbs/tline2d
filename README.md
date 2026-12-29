# tline2d

Impedance of a transmission line from its cross-section. Draw it in Python, in SVG (Inkscape) or as a bitmap for
[atlc](https://atlc.sourceforge.net) or ATLC2; get Z0, effective permittivity, capacitance and inductance, for one line or a pair;
and check it against the real atlc.

```python
from tline2d import Section, circle, rect, compare_atlc, load_svg, save_svg

line = Section([rect(0, -0.1, 3, 0.2, 4.4), rect(0, 0.0175, 0.35, 0.035, "signal")], boundary="ground", bounds=(-1.5, -0.2, 1.5, 0.85))
r = line.solve()
r.z0, r.eps_eff, r.error        # error: how much the last halving of the cells changed z0, as a fraction
save_svg(line, "line.svg")
print(compare_atlc(load_svg("line.svg"), px_mm=0.005))
```

    tline2d solve line.svg --plot field.png
    tline2d solve "Edge Launch.bmp" --material d2ff00=4.2
    tline2d compare line.svg --px 0.005
    tline2d convert line.svg line.bmp --px 0.005

Install with `pip install -e .[plot,test]`; test with `pytest`. [USAGE.md](USAGE.md) is the short guide to the code and its use.

## Drawings

Millimetres, y up, later shapes over earlier ones. A material is a permittivity or the name of a net: `ground` is the reference, a
name starting with `float` is left alone, any other is a signal. Two signals are a pair (`z_diff`, `z_common`, `z_odd`, `z_even`),
or with no ground at all, one line of which the second is the return.

| Boundary | Beyond the drawing |
|---|---|
| `open` (default) | the background, without end |
| `ground` | a grounded box |
| `mirror` | nothing crosses: a plane of symmetry, or the edge of an atlc bitmap |

**Colours** are atlc's: red signal, green ground, blue second signal, white air, and its table of insulators (`colours.py`). Others are
named by the caller: `materials={"#d2ff00": 4.2}`, or `--material d2ff00=4.2`.

**SVG.** Sizes come from the drawing's width and height in mm, cm or in. Give a shape a `data-material` attribute (Inkscape: Edit > XML
Editor) to set its material whatever its colour. Fill everything: a stroke without a fill is an error, and a fill's own stroke
is not counted. Text is left out. Arcs and curves stay such, both ways.

**Bitmaps** do not hold a size, which only matters if you want one: impedances do not depend on it. Writing one fails when a layer or a gap is too thin
for the pixels, and warns when edges have to move.

## How good it is

The grid follows straight edges exactly, is fine at the copper and coarse far off, and meets curved conductors where they cut its lines.

| Case | Reference | Off by |
|---|---|---|
| Coax, on and off the grid | exact | 0.2 % at most |
| Two round wires, open | exact | 0.2 % at most |
| Very thin stripline | exact | 0.2 % at most |
| Coax with two insulators, permittivity | exact | 1 % at most |
| Boxed microstrip | atlc, pixels to zero | +0.12 % |
| Coupled microstrip, differential | atlc, pixels to zero | -0.10 % |
| Round wire half in an insulator | atlc, pixels to zero | -0.54 % |

atlc itself reads high on thin copper, 6 % on that microstrip with two pixels to its thickness, so `compare_atlc` runs a few pixel sizes and compares
where they are heading. It always puts the drawing in a grounded box: with metal on an open edge atlc settles on a wrong answer.
$ATLC names the program if it is not on the PATH. The tests hold what atlc 4.6.1 answered, so they do not need it.

Quasi-static: right while the section is small against the wavelength. No losses, no dispersion.

## Credit and licence

This follows [atlc](https://atlc.sourceforge.net), the Arbitrary Transmission Line Calculator by Dr. David Kirkby (G8WRB): the idea of a
drawing whose colours are materials, its colour table, its bitmap format, and its answers as the reference in the tests. The solver
here is written separately, and atlc is run as a program of its own. ATLC2 is a separate Windows program that draws the same way.

Like atlc, tline2d is free software under the GNU General Public License, version 2 or (at your option) any later version: see [LICENSE](LICENSE).
