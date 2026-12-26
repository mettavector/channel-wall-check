"""One partial wall in a dimensionless Poisson test.

Run with no arguments to replay two small synthetic cases with standard Python.
Use --solve to regenerate them with NumPy, SciPy and scikit-fem.
"""

import argparse
from math import exp, expm1, fsum, isclose, pi
from typing import NamedTuple


class Face(NamedTuple):
    left: float
    right: float
    earlier: float       # integral on all preceding faces
    start: float         # inward derivative at the left endpoint
    middle: float        # same quantity at the full-face midpoint
    end: float           # same quantity at the right endpoint


CASES = {
    2.5: Face(0.8101982625193367, 1.1216594647217306, 0.27885972506511836,
              0.46808574566257727, 0.4804512870015672, 0.4880096971375247),
    3.0: Face(0.7228265556945939, 1.0463595936507657, 0.2383885602553147,
              0.45798834499065305, 0.47476159021287195, 0.4848125921107055),
}


def reference():
    """Integral over 0 <= x <= 1 of u_y(x,0) for the 16 by 1 rectangle."""
    def term(n):
        k = n*pi
        return -expm1(-k)*(1. + exp(-15*k)) / ((1. + exp(-16*k))*k**3)

    return 0.5 - 4*fsum(term(n) for n in range(1, 65536, 2))


def compare_face(face):
    """Return the estimates using a full-face mean and a restricted integral."""
    if not 0 <= face.left < 1 < face.right:
        raise ValueError("The supplied face must straddle x=1")
    width = 1 - face.left
    fraction = width/(face.right - face.left)

    # The trace is a quadratic in normalized local coordinate t.
    # Simpson's rule is exact on the full face and also on the clipped part.
    a, b, c = face.start, face.middle, face.end

    def q(t):
        return a*(1-t)*(1-2*t) + 4*b*t*(1-t) + c*t*(2*t-1)

    mean = (a + 4*b + c)/6
    partial = width*(a + 4*q(fraction/2) + q(fraction))/6
    return face.earlier + width*mean, face.earlier + partial


def solve(strength):
    """Solve -Laplacian u = 1 with zero values on the four walls."""
    import numpy as np
    import skfem as sk
    from skfem.models.poisson import laplace, unit_load

    r = np.linspace(-1., 1., 33)
    x = 8.*(1. + np.tanh(strength*r)/np.tanh(strength))
    x[0], x[-1] = 0., 16.
    mesh = sk.MeshQuad.init_tensor(x, np.linspace(0., 1., 17))
    el = sk.ElementQuad2()
    basis = sk.Basis(mesh, el, intorder=6)
    matrix = laplace.assemble(basis)
    load = unit_load.assemble(basis)
    u = sk.solve(*sk.condense(matrix, load, D=basis.get_dofs()))

    # Use the inward y direction on the bottom wall.
    bottom = mesh.facets_satisfying(lambda pt: pt[1] == 0., boundaries_only=True)
    sides = sk.FacetBasis(mesh, el, facets=bottom, intorder=5)
    spans = mesh.p[0, mesh.facets[:, sides.find]]
    lo, hi = spans.min(axis=0), spans.max(axis=0)
    integrals = (sides.interpolate(u).grad[1]*sides.dx).sum(axis=1)
    earlier = fsum(integrals[hi <= 1.])
    index, = np.flatnonzero((lo < 1.) & (hi > 1.))

    # Evaluate this element's own trace, including both endpoints.
    rule = np.array([[0., .5, 1.]]), np.array([1., 4., 1.])/6.
    cut = sk.FacetBasis(mesh, el, facets=sides.find[[index]], quadrature=rule)
    order = np.argsort(cut.global_coordinates()[0, 0])
    samples = cut.interpolate(u).grad[1, 0, order]
    return Face(float(lo[index]), float(hi[index]), earlier, *map(float, samples))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--solve", action="store_true", help="rebuild the finite element fields")
    args = parser.parse_args()
    target = reference()
    print(f"Reference integral {target:.10f}")
    print("Grid    Using full mean    Using only the overlap")
    for name, (strength, recorded) in zip(("A", "B"), CASES.items()):
        face = solve(strength) if args.solve else recorded
        if not all(isclose(x, y, abs_tol=1.e-10, rel_tol=0.) for x, y in zip(face, recorded)):
            raise AssertionError(f"Grid {name} differs from the saved trace")
        projected, restricted = compare_face(face)
        errors = [100*(v-target)/target for v in (projected, restricted)]
        print(f"  {name}       {errors[0]:+10.6f}%            {errors[1]:+10.6f}%")


if __name__ == "__main__":
    main()
