"""Rebuild every integral from the six fixture points using exact fractions."""
from contextlib import redirect_stderr, redirect_stdout
from fractions import Fraction as F
from io import StringIO
from pathlib import Path
import unittest
import xml.etree.ElementTree as ET

import check
import channel


def numbers(element):
    return [F(token) for token in element.text.split()]


def read_fields():
    mesh = ET.parse(Path(__file__).with_name("wall.vtp"))
    piece = mesh.find("PolyData/Piece")
    geometry = numbers(piece.find("Points/DataArray"))
    arrays = {}
    for loc in ("PointData", "CellData"):
        for array in piece.findall(loc + "/DataArray"):
            arrays[loc, array.get("Name")] = numbers(array)
    return piece, list(zip(*[iter(geometry)]*3, strict=True)), arrays


def partial(a, b, x, y):
    """Integral from fraction x to y between endpoint values a and b."""
    return a*(y-x) + (b-a)*(y*y-x*x)/2


def projected(values):
    a, b, c = values
    return ((a+b)/2, (b+c)/2)


def sides(values):
    a, b, c = values
    return ((a+b)/2 + partial(b, c, F(0), F(1,4)),
            partial(b, c, F(1,4), F(1)))


class Fixture(unittest.TestCase):
    def test_geometry_and_normals(self):
        piece, points, _ = read_fields()
        self.assertEqual(piece.get("NumberOfPoints"), "6")
        self.assertEqual(piece.get("NumberOfPolys"), "2")
        self.assertEqual(points, [(x, y, 0) for y in (0, 1) for x in (0, 1, 2)])
        cells = numbers(piece.find("Polys/DataArray[@Name='connectivity']"))
        self.assertEqual(cells, [0, 1, 4, 3, 1, 2, 5, 4])
        self.assertEqual(numbers(piece.find("Polys/DataArray[@Name='offsets']")), [4, 8])
        for i in (0, 4):
            loop = [points[int(t)] for t in cells[i:i+4]]
            signed = sum(x*v-y*u for (x, y, _), (u, v, _) in zip(loop, loop[1:]+loop[:1]))
            self.assertEqual(signed/2, 1)

    def test_both_point_fields(self):
        _, _, arrays = read_fields()
        mean = tuple(arrays["CellData", "face_mean"])
        self.assertEqual(mean, (1,3))
        for name in ("ramp", "bend"):
            values = arrays["PointData", name]
            self.assertEqual(len(values), 6)
            self.assertEqual(values[:3], values[3:])
            self.assertEqual(arrays["PointData", name + "_flow"],
                             [a for v in values for a in (0, 0, v)])
            self.assertEqual(projected(values[:3]), mean)
            result = sides(values[:3])
            self.assertEqual(sum(result), 4)
            self.assertEqual(result, check.PAIRS[name])

    def test_order_of_averaging(self):
        _, _, arrays = read_fields()
        a, b = arrays["CellData", "face_mean"]
        self.assertEqual((a+b/4, b*3/4), check.PAIRS["face_mean"])
        shared = (a+b)/2
        before = sides([a, shared, b])
        after = ((a+shared)/2 + (shared+b)/8, b*3/4)
        self.assertEqual(before, check.PAIRS["smooth_before"])
        self.assertEqual(after, check.PAIRS["smooth_after"])
        self.assertEqual(sum(before), 4)
        self.assertEqual(sum(after)-4, F(3,8))

    def test_vertex_means_on_clipped_triangles(self):
        # Construct the cut polygons using the diagonal (2,0) to (1,1).
        # Integrate affine fields exactly on triangles split off from vertex 0.
        _, _, arrays = read_fields()
        for name in ("ramp", "bend"):
            a, b, c = arrays["PointData", name][:3]
            for t in (F(1,4), F(1,2)):
                p, r = (1+t, 0), (1+t, 1)
                s = (1+t, 1-t)
                left = [[(1,0), p, s, (1,1)], [(1,1), s, r]]
                right = [[p, (2,0), s], [s, (2,0), (2,1), r]]
                exact = [(a+b)/2, F(0)]
                estimate = exact[:]
                for side, polygons in enumerate((left, right)):
                    for poly in polygons:
                        values = [b+(c-b)*(x-1) for x, _ in poly]
                        x0, y0 = poly[0]
                        for k in range(1, len(poly)-1):
                            x1, y1 = poly[k]
                            x2, y2 = poly[k+1]
                            area = abs((x1-x0)*(y2-y0)-(x2-x0)*(y1-y0))*F(1,2)
                            exact[side] += area*(values[0]+values[k]+values[k+1])/3
                            estimate[side] += area*sum(values)/len(values)
                self.assertEqual(sum(exact), 4)
                if t == F(1,4):
                    self.assertEqual(tuple(exact), check.PAIRS[name])
                    self.assertEqual(estimate[0]-exact[0], (c-b)/768)
                    self.assertEqual(estimate[1]-exact[1], -9*(c-b)/256)
                    self.assertEqual(tuple(map(float, estimate)), check.PAIRS[name + "_mixed"])
                else:
                    self.assertEqual(sum(estimate), 4)
                    self.assertEqual(estimate[0]-exact[0], (c-b)/96)
                    self.assertEqual(estimate[1]-exact[1], -(c-b)/96)

    def test_pairs_do_not_identify_an_unknown_field(self):
        self.assertEqual(sides((F(2,5), F(2), F(18,5))), check.PAIRS["face_mean"])
        self.assertEqual(check.PAIRS["face_mean"][1], check.PAIRS["smooth_after"][1])


class Diagnosis(unittest.TestCase):
    def test_known_pairs_are_separated(self):
        for reference, pair in check.PAIRS.items():
            for intent in check.PAIRS:
                ok, _ = check.compare(pair, check.AREA, intent)
                self.assertEqual(ok, reference == intent)
            self.assertIn("unchecked", check.compare(pair)[1])
            self.assertFalse(check.compare(pair[::-1])[0])
            self.assertFalse(check.compare([-v for v in pair])[0])
            self.assertFalse(check.compare([v/a for v,a in zip(pair, check.AREA)])[0])

    def test_geometry_before_field(self):
        for areas in [(.75, 1.25), (1.,1.), (2.,1.)]:
            self.assertFalse(check.compare(check.PAIRS["ramp"], areas, "ramp")[0])
        self.assertIn("reversed", check.compare([0.,0.], (.75,1.25))[1])

    def test_invalid_and_different_inputs(self):
        for invalid in [(), (1.,), (1.,2.,3.), (float("inf"), 0.), (1.,float("nan"))]:
            with self.assertRaises(ValueError):
                check.compare(invalid)
            with self.assertRaises(ValueError):
                check.compare((0.,0.), invalid)
        with self.assertRaises(ValueError):
            check.compare((0.,0.), expect="unknown")
        self.assertFalse(check.compare((2.,2.))[0])
        self.assertFalse(check.compare((1.7501, 2.25))[0])
        self.assertTrue(check.compare((1.750001, 2.25))[0])

    def test_command(self):
        out = StringIO()
        with redirect_stdout(out), redirect_stderr(out):
            self.assertEqual(check.main([]), 0)
            self.assertEqual(check.main(["1.75", "2.25", "--expect", "ramp"]), 1)
            self.assertEqual(check.main(["2.125", "2.25", "--areas", "1.25", ".75",
                                         "--expect", "smooth_after"]), 0)
            self.assertEqual(check.main(["1.56510417", "2.3671875", "--expect", "ramp"]), 1)
            self.assertIn("trapezoids", out.getvalue())
            with self.assertRaises(SystemExit) as stop:
                check.main(["nan", "2.25"])
            self.assertEqual(stop.exception.code, 2)
        self.assertIn("9.375%", out.getvalue())


class Channel(unittest.TestCase):
    def test_constant_and_polynomial(self):
        # A face from x=.5 to 1.5 with the first half included.
        self.assertEqual(channel.compare_face(channel.Face(.5, 1.5, .25, 3., 3., 3.)),
                         (1.75, 1.75))
        # q(t)=t^2. Full average 1/3, integral to the midpoint 1/24.
        mean, part = channel.compare_face(channel.Face(.5, 1.5, 0., 0., .25, 1.))
        self.assertAlmostEqual(mean, 1/6)
        self.assertAlmostEqual(part, 1/24)
        with self.assertRaises(ValueError):
            channel.compare_face(channel.Face(0., .5, 0., 1., 2., 3.))

    def test_saved_grid_order(self):
        ref = channel.reference()
        self.assertLess(abs(ref-.3698866178196454), 8.e-12)
        a, b = [channel.compare_face(face) for face in channel.CASES.values()]
        self.assertLess(abs(a[0]-ref), abs(b[0]-ref))
        self.assertGreater(abs(a[1]-ref), abs(b[1]-ref))
        for values, expected in [(a, (.3698981471370645, .3691855748229735)),
                                 (b, (.3696693275492484, .3692001334485254))]:
            for v, e in zip(values, expected):
                self.assertAlmostEqual(v, e, places=13)


if __name__ == "__main__":
    unittest.main()
