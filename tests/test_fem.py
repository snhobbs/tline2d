"""Against second-order finite elements: gmsh's triangles and scikit-fem. data/fem.json holds their answers, so this needs neither.

    pip install gmsh scikit-fem; python tests/test_fem.py        # write the file again"""

import json
import math
from pathlib import Path

import numpy as np
import pytest
import shapely
from test_atlc import SECTIONS
from test_solver import blade

from tline2d import Section, circle, rect
from tline2d.solver import C0, EPS0, OPEN_SIZES

RECORD = Path(__file__).parent / "data/fem.json"
AGREE = 0.004
# a drawing, and the size of the triangles at its conductors
CASES = {
    "coax with two insulators": (
        Section([circle(0, 0, 3, "ground"), circle(0, 0, 2.3, 2.0), circle(0, 0, 1.3, 9.0), circle(0, 0, 0.7, "signal")]),
        0.05,
    ),
    "two wires in the open": (Section([circle(-2, 0, 1, "signal"), circle(2, 0, 1, "ground")]), 0.05),
    "microstrip": (SECTIONS["microstrip"][0], 0.005),
    "wire in a box, half in an insulator": (SECTIONS["wire in a box, half in an insulator"][0], 0.025),
    "blade under solder mask": (blade(1.0, 0.906, 20.0), 0.005),
    "stripline": (Section([rect(0, 0, 1, 0.05, "signal")], boundary="ground", bounds=(-4, -0.5, 4, 0.5)), 0.01),
}


@pytest.mark.parametrize("name", CASES)
def test_agrees_with_finite_elements(name):
    r, fem = CASES[name][0].solve(), json.loads(RECORD.read_text())[name]
    assert r.z0 == pytest.approx(fem["z0"], rel=AGREE)
    assert r.eps_eff == pytest.approx(fem["eps_eff"], rel=2 * AGREE)


def finite_elements(section: Section, fine: float) -> dict:
    """The same section and boundary with triangles of `fine` at the conductors, growing away from them."""
    import gmsh
    import skfem
    from skfem.helpers import dot, grad

    x0, y0, x1, y1 = section.extent
    size = max(x1 - x0, y1 - y0)
    reach = OPEN_SIZES * size if section.boundary == "open" else 0.0
    domain, touching = shapely.box(x0 - reach, y0 - reach, x1 + reach, y1 + reach), 1e-6 * size
    metal = shapely.union_all(list(section.conductors.values()))
    gmsh.initialize()
    gmsh.option.setNumber("General.Terminal", 0)
    occ, field = gmsh.model.occ, gmsh.model.mesh.field

    def surfaces(region) -> list[tuple[int, int]]:
        out = []
        for part in shapely.get_parts(region):
            loops = []
            for ring in (part.exterior, *part.interiors):
                corners = [c for c, after in zip(ring.coords[:-1], ring.coords[1:]) if math.dist(c, after) > touching]
                points = [occ.addPoint(x, y, 0) for x, y in corners]
                loops.append(occ.addCurveLoop([occ.addLine(a, b) for a, b in zip(points, points[1:] + points[:1])]))
            out.append((2, occ.addPlaneSurface(loops)))
        return out

    space, _ = occ.cut(surfaces(domain), surfaces(metal))
    insulators = [s.region.intersection(domain).difference(metal).buffer(0) for s in section.shapes if not s.conductor]
    if insulators:
        occ.fragment(space, [t for region in insulators for t in surfaces(region)])
    occ.synchronize()
    edges = [c for _, c in gmsh.model.getEntities(1) if metal.boundary.distance(shapely.Point(occ.getCenterOfMass(1, c)[:2])) < touching]
    distance, growing = field.add("Distance"), field.add("MathEval")
    field.setNumbers(distance, "CurvesList", edges)
    field.setNumber(distance, "Sampling", 60)
    field.setString(growing, "F", f"{fine} + 0.25 * F{distance}")
    field.setAsBackgroundMesh(growing)
    for source in ("ExtendFromBoundary", "FromPoints", "FromCurvature"):
        gmsh.option.setNumber("Mesh.MeshSize" + source, 0)
    gmsh.model.mesh.generate(2)
    tags, xyz, _ = gmsh.model.mesh.getNodes()
    corners = gmsh.model.mesh.getElements(2)[2][0]
    gmsh.finalize()

    used, triangles = np.unique(corners, return_inverse=True)
    points = xyz.reshape(-1, 3)[np.argsort(tags)][np.searchsorted(np.sort(tags), used), :2]
    mesh = skfem.MeshTri(np.ascontiguousarray(points.T), np.ascontiguousarray(triangles.reshape(-1, 3).T))
    basis = skfem.Basis(mesh, skfem.ElementTriP2())
    eps = section.permittivity_at(*mesh.p[:, mesh.t].mean(axis=1))[:, None]
    places = shapely.points(*basis.doflocs)
    volts, fixed = np.zeros(basis.N), np.zeros(basis.N, bool)
    if section.boundary == "ground":
        fixed |= shapely.dwithin(domain.boundary, places, touching)
    for net, region in section.conductors.items():
        on = shapely.dwithin(region, places, touching)
        fixed |= on
        volts[on] = float(net == "signal")
    form = skfem.BilinearForm(lambda u, v, w: w.eps * dot(grad(u), grad(v)))
    c = []
    for er in (eps, np.ones_like(eps)):
        k = form.assemble(basis, eps=np.broadcast_to(er, basis.dx.shape))
        v = skfem.solve(*skfem.condense(k, np.zeros(basis.N), x=volts.copy(), D=np.flatnonzero(fixed)))
        c.append(EPS0 * float(v @ (k @ v)))
    return {"z0": 1.0 / (C0 * math.sqrt(c[0] * c[1])), "eps_eff": c[0] / c[1], "unknowns": int(basis.N), "fine_mm": fine}


if __name__ == "__main__":
    out = {}
    for name, (section, fine) in CASES.items():
        out[name], ours = finite_elements(section, fine), section.solve().z0
        print(f"{name:36} finite elements {out[name]['z0']:8.3f} ohm, tline2d {ours:8.3f} ({100 * (ours / out[name]['z0'] - 1):+.2f} %)")
    RECORD.write_text(json.dumps(out, indent=1) + "\n")
