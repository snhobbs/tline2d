# Using tline2d

For people and coding agents. Background and accuracy are in [README.md](README.md).

## Command line

    tline2d solve FILE.svg|.bmp [--json] [--plot out.png]    z0, eps_eff, C, L; of a pair, odd and even
    tline2d compare FILE.svg --px MM [--margin MM] [--json]  the same by the real atlc, at 4, 2 and 1 times MM
    tline2d compare FILE.bmp                                 at the bitmap's own pixels, a half and a third of them
    tline2d resize IN.bmp OUT.bmp N                          every pixel becomes N x N, colours untouched
    tline2d convert IN OUT [--px MM] [--margin MM]           svg <-> bmp; prints the -d options atlc needs

| Option | For |
|---|---|
| `--material COLOUR=X` | a fill colour's permittivity or net, `d2ff00=4.2` or `b87333=signal`; can be repeated |
| `--px MM` | pixel size of a bitmap |
| `--margin MM` | puts the drawing in a grounded box this far outside it |
| `--mm-per-unit X` | an SVG whose width and height have no mm, cm or in |
| `--fine MM` | cell at the conductors, if the default is not good enough |

Exit code 1 and a line on stderr if something is wrong. `python -m tline2d` does the same. `compare` finds atlc on the PATH or in `$ATLC`.

## Python

```python
from dataclasses import replace
from tline2d import Section, circle, polygon, rect, load_svg, save_svg, save_bmp

section = Section([
    rect(0, -0.1, 3, 0.2, 4.4),                 # x, y of the centre, width, height, permittivity
    rect(0, -0.2175, 3, 0.035, "ground"),       # or the name of a net
    rect(0, 0.0175, 0.35, 0.035, "signal"),
])
r = section.solve()
print(r.z0, r.eps_eff, r.error, r.as_dict())

wet = replace(section, background=20.0)         # everything is immutable: change a copy
pair = Section([rect(0, -0.1, 3, 0.2, 4.4), rect(0, -0.2175, 3, 0.035, "ground"),
                rect(-0.4, 0.0175, 0.35, 0.035, "signal"), rect(0.4, 0.0175, 0.35, 0.035, "signal2")])
print(wet.solve().z0, pair.solve().z_diff)

save_svg(section, "line.svg")
same = load_svg("line.svg")
definitions = save_bmp(section.boxed(1.0), "line.bmp", px_mm=0.0175)    # ["4fa3e0=4.4"], for atlc's -d
```

## Rules that matter

- Units are mm, y is up, positions are centres. SVG's y is down; `load_svg` and `save_svg` turn it over.
- Later shapes cover earlier ones, so the order of the list is part of the drawing.
- A material that is a number is an insulator, one that is a string is a conductor. `ground` is the reference; `float...` carries no
  charge; every other name is a signal. Exactly two signals and no ground: the second is the return.
- `z0` is for one signal; `z_diff`, `z_common`, `z_odd`, `z_even` are for two, and take the pair as symmetric. For more, use `c_f_per_m` and `l_h_per_m`.
- `r.field_strength(1, -1)` is the odd mode's field in each cell, V/mm, and `(1, 1)` the even mode's: one voltage per signal. `--plot out.png` draws them as `out-odd.png` and `out-even.png`, on one scale.
- `boundary="open"` is the default. `"ground"` and `"mirror"` act at `bounds`, or at the drawing's edge without them.
- `error` is a fraction, from halving the grid once. If it is too large, give a smaller `fine` and a larger `max_nodes`.
- `resize_bmp` gives atlc more pixels for the same drawing. Slopes and curves keep their steps; for finer ones write from an SVG with a smaller `px_mm`.
- Trust atlc only when ground encloses the drawing, and only its trend over pixel sizes. `compare_atlc` sees to both.
- Mistakes in a drawing (touching nets, unknown colours, unfilled outlines, layers thinner than a pixel) raise `ValueError`.

## Code

Everything goes through `Section`; files are only ways in and out of it.

| File in `src/tline2d` | Holds |
|---|---|
| `section.py` | `Shape`, `Section`, `rect` `circle` `polygon` `path`; outlines keep their arcs, `region` is the flattened area |
| `solver.py` | `solve`, `Result`: graded grid, finite differences, capacitance from the field's energy |
| `colours.py` | what fill colours mean (atlc's table), and colours for other materials |
| `svg.py`, `bitmap.py` | `load_svg` `save_svg`, `load_bmp` `save_bmp` `resize_bmp` |
| `atlc.py` | `run_atlc`, `compare_atlc`: the real program, for comparison |
| `cli.py` | the command line |

To add a file format, write a function that returns a `Section`. To change the solver, run `tests/test_solver.py` (exact answers) and
`tests/test_atlc.py` (recorded atlc answers in `tests/data/atlc.json`; run that file as a script, with `$ATLC` set, to record them again).
