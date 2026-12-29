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

```bash
tline2d solve line.svg --plot field.png
tline2d solve "Edge Launch.bmp" --material d2ff00=4.2
tline2d compare line.svg --px 0.005
tline2d convert line.svg line.bmp --px 0.005
tline2d resize line.bmp larger.bmp 4
```

Install with `pip install -e .[plot,test]`; test with `pytest`. [USAGE.md](USAGE.md) is the short guide to the code and its use.

## Drawings

Millimetres, y up, later shapes over earlier ones. A material is a permittivity or the name of a net: `ground` is the reference, a
name starting with `float` is left alone, any other is a signal. Two signals are a pair (`z_diff`, `z_common`, `z_odd`, `z_even`),
or with no ground at all, one line of which the second is the return.

| Boundary         | Beyond the drawing                                                  |
| ---------------- | ------------------------------------------------------------------- |
| `open` (default) | the background, without end                                         |
| `ground`         | a grounded box                                                      |
| `mirror`         | nothing crosses: a plane of symmetry, or the edge of an atlc bitmap |

**Colours** are atlc's: red signal, green ground, blue second signal, white air, and its table of insulators (`colours.py`). Others are
named by the caller: `materials={"#d2ff00": 4.2}`, or `--material d2ff00=4.2`.

**SVG.** Sizes come from the drawing's width and height in mm, cm or in. Give a shape a `data-material` attribute (Inkscape: Edit > XML
Editor) to set its material whatever its colour. Fill everything: a stroke without a fill is an error, and a fill's own stroke
is not counted. Text is left out. Arcs and curves stay such, both ways.

**Bitmaps** do not hold a size, which only matters if you want one: impedances do not depend on it. Writing one fails when a layer or a gap is too thin
for the pixels, and warns when edges have to move.

## How good it is

The grid follows straight edges exactly, is fine at the copper and coarse far off, and meets curved conductors where they cut its lines.

| Case                                   | Reference            | Off by        |
| -------------------------------------- | -------------------- | ------------- |
| Coax, on and off the grid              | exact                | 0.2 % at most |
| Two round wires, open                  | exact                | 0.2 % at most |
| Very thin stripline                    | exact                | 0.2 % at most |
| Coax with two insulators, permittivity | exact                | 1 % at most   |
| Six sections, two with exact answers   | finite elements      | 0.4 % at most |
| Boxed microstrip                       | atlc, pixels to zero | +0.12 %       |
| Coupled microstrip, differential       | atlc, pixels to zero | -0.10 %       |
| Round wire half in an insulator        | atlc, pixels to zero | -0.54 %       |

atlc itself reads high on thin copper, 6 % on that microstrip with two pixels to its thickness, so `compare_atlc` runs a few pixel sizes and compares
where they are heading. It always puts the drawing in a grounded box: with metal on an open edge atlc settles on a wrong answer.
$ATLC names the program if it is not on the PATH. The tests hold what atlc 4.6.1 answered, so they do not need it.

Quasi-static: right while the section is small against the wavelength. No losses, no dispersion.

## Similar projects

| Project                                                            | What it is                                                                     | Why it is not used here                                    |
| ------------------------------------------------------------------ | ------------------------------------------------------------------------------ | ---------------------------------------------------------- |
| [atlc](https://atlc.sourceforge.net)                               | the original: impedance from a bitmap, finite differences, C                   | reads high on thin layers; used as a check                 |
| [mdtlc](https://mdtlc.sourceforge.net)                             | lines with several insulators, exchanges bitmaps with atlc                     | a program, not a library                                   |
| [AlterPCB TLineSim](https://www.maartenbaert.be/alterpcb/tlinesim) | desktop program with a quasi-TEM field solver                                  | a program, not a library                                   |
| [js_2d_fields](https://github.com/Ttl/js_2d_fields)                | browser and Node: losses, full-wave, S-parameters, time domain                 | JavaScript. **Use it when losses or dispersion matter**    |
| [MMTL](https://mmtl.sourceforge.net)                               | multilayer, multiconductor lines, SPICE models                                 | a program, not a library                                   |
| [OpenParEM](https://github.com/OpenParEM/OpenParEM)                | full-wave finite elements for waveguides and lines, C++                        | far more than an impedance needs                           |
| [scikit-fem](https://github.com/kinnala/scikit-fem)                | finite elements in Python; [gmsh](https://gmsh.info) makes the triangles       | the best alternative, see below; used as a check           |
| [femwell](https://github.com/HelgeGehring/femwell)                 | mode solver on scikit-fem and gmsh, mostly photonics                           | full-wave; scikit-fem alone does what is needed            |
| [scikit-rf](https://github.com/scikit-rf/scikit-rf)                | networks and S-parameters in Python                                            | the next step, not a field solver                          |

None of them reads an SVG or a bitmap from Python, so that part is needed whatever solves the field. For the solver, scikit-fem with gmsh was tried on the
same drawings: it is more accurate (0.05 % off the exact answers, against 0.3 % here) and as quick, but adds some 90 MB and a mesh generator.
A board's impedance is seldom made to better than a few percent, so tline2d keeps its own; `tests/test_fem.py` compares the two and is the
place to start if that changes.

## Credit and licence

This follows [atlc](https://atlc.sourceforge.net), the Arbitrary Transmission Line Calculator by Dr. David Kirkby (G8WRB): the idea of a
drawing whose colours are materials, its colour table, its bitmap format, and its answers as the reference in the tests. The solver
here is written separately, and atlc is run as a program of its own. ATLC2 is a separate Windows program that draws the same way.

Like atlc, tline2d is free software under the GNU General Public License, version 2 or (at your option) any later version: see [LICENSE](LICENSE).
