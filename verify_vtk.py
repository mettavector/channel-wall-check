"""Optional end-to-end verification of wall.vtp with VTK. No rendering."""

from math import isclose
from pathlib import Path

from vtkmodules.vtkCommonCore import vtkVersion
from vtkmodules.vtkCommonDataModel import vtkPlane
from vtkmodules.vtkFiltersCore import (
    vtkCellDataToPointData, vtkClipPolyData, vtkPointDataToCellData, vtkTriangleFilter,
)
from vtkmodules.vtkFiltersGeneral import (
    vtkClipDataSet, vtkDataSetTriangleFilter, vtkTableBasedClipDataSet,
)
from vtkmodules.vtkFiltersParallel import vtkIntegrateAttributes
from vtkmodules.vtkIOXML import vtkXMLPolyDataReader

from check import AREA, PAIRS, compare


def consistent(observed, wanted, label):
    if not isclose(observed, wanted, abs_tol=1e-12, rel_tol=0.):
        raise AssertionError(f"{label} expected {wanted}, got {observed}")


def read():
    reader = vtkXMLPolyDataReader()
    reader.SetFileName(str(Path(__file__).with_name("wall.vtp")))
    reader.Update()
    mesh = reader.GetOutput()
    if reader.GetErrorCode() or mesh.GetNumberOfPolys() != 2 or mesh.GetNumberOfPoints() != 6:
        raise ValueError("Expected wall.vtp with two quad faces and six points")
    return mesh


def cut(mesh, algorithm, left, x=1.25):
    plane = vtkPlane()
    plane.SetOrigin(x, 0., 0.)
    plane.SetNormal(1., 0., 0.)
    clip = algorithm()
    clip.SetInputData(mesh)
    clip.SetClipFunction(plane)
    clip.SetValue(0.)
    clip.SetInsideOut(left)
    clip.Update()
    return clip.GetOutput()


def convert(mesh, filter_type):
    converter = filter_type()
    converter.SetInputData(mesh)
    converter.Update()
    return converter.GetOutput()


def measure(mesh, normalize=False):
    integral = vtkIntegrateAttributes()
    integral.SetDivideAllCellDataByVolume(normalize)
    integral.SetInputData(mesh)
    integral.Update()
    obj = integral.GetOutput()
    arrays = {}
    for association, data in [("p", obj.GetPointData()), ("c", obj.GetCellData())]:
        for i in range(data.GetNumberOfArrays()):
            array = data.GetArray(i)
            value = array.GetTuple(0)
            if len(value) == 3:
                consistent(value[0], 0., "horizontal x")
                consistent(value[1], 0., "horizontal y")
            arrays[association, array.GetName()] = value[-1]
    return arrays


def check_clipper(mesh, algorithm):
    to_cells, to_points = vtkPointDataToCellData, vtkCellDataToPointData
    as_cells = convert(mesh, to_cells)
    as_points = convert(mesh, to_points)
    rows = []
    for j, left in enumerate((True, False)):
        part = cut(mesh, algorithm, left)
        base = measure(part)
        normalized = measure(part, True)
        before = measure(cut(as_cells, algorithm, left))
        after = measure(convert(part, to_cells))
        smoothed = measure(cut(as_points, algorithm, left))
        local = measure(convert(part, to_points))
        for obs in (base, normalized, before, after, smoothed, local):
            consistent(obs["c", "Area"], AREA[j], "area")
        for field in ("ramp", "bend"):
            for name in (field, field + "_flow"):
                consistent(base["p", name], PAIRS[field][j], name)
                consistent(normalized["p", name], PAIRS[field][j], name)
                consistent(before["c", name], PAIRS["face_mean"][j], "convert before")
                consistent(after["c", name], PAIRS[field][j], "convert after")
        consistent(normalized["c", "face_mean"], PAIRS["face_mean"][j]/AREA[j],
                   "normalized cell")
        rows.append({"ramp": base["p", "ramp"], "bend": base["p", "bend"],
                     "face_mean": base["c", "face_mean"],
                     "smooth_before": smoothed["p", "face_mean"],
                     "smooth_after": local["p", "face_mean"]})
    for name in rows[0]:
        actual = [row[name] for row in rows]
        for result, expected in zip(actual, PAIRS[name]):
            consistent(result, expected, name)
        ok, reason = compare(actual, AREA, name)
        if not ok:
            raise AssertionError(reason)
    return rows


def check_mixed(mesh, algorithm):
    """Check the effect of the polygon shapes left by clipping triangles."""
    triangles = convert(mesh, vtkTriangleFilter)
    mixed = algorithm is vtkTableBasedClipDataSet
    observed = {"ramp_mixed": [], "bend_mixed": []}
    for i in range(1, 16):
        t = i/16
        for j, left in enumerate((True, False)):
            piece = cut(triangles, algorithm, left, 1+t)
            shapes = [piece.GetCell(k).GetNumberOfPoints()
                      for k in range(piece.GetNumberOfCells())]
            if shapes.count(4) != int(mixed) or set(shapes) - {3, 4}:
                raise AssertionError(f"Check output shapes for {algorithm.__name__}: {shapes}")
            raw = measure(piece)
            vertex = measure(convert(piece, vtkPointDataToCellData))
            split = convert(piece, vtkDataSetTriangleFilter)
            recovered = measure(convert(split, vtkPointDataToCellData))
            for data in (raw, vertex, recovered):
                consistent(data["c", "Area"], 1+t if left else 1-t, "covered area")
            for field, slope in [("ramp", 2), ("bend", 4)]:
                target = (1+t)**2 if field == "ramp" else 1+t+2*t*t
                if not left:
                    target = 4-target
                # The trapezoid of width h contributes +/- slope*h^3/12.
                gap = slope*(t if left else t-1)**3/12 if mixed else 0.
                for name in (field, field + "_flow"):
                    consistent(raw["p", name], target, "point integral")
                    consistent(vertex["c", name], target+gap, "vertex average")
                    consistent(recovered["c", name], target, "triangle integral")
                if t == .25 and mixed:
                    value = vertex["c", field]
                    consistent(value, PAIRS[field + "_mixed"][j], "mixed reference")
                    observed[field + "_mixed"].append(value)
    return observed if mixed else {}


def main():
    mesh = read()
    for original in (mesh, convert(mesh, vtkCellDataToPointData),
                     convert(mesh, vtkPointDataToCellData)):
        for (_, name), result in measure(original).items():
            consistent(result, 2. if name == "Area" else 4., name)
    print("VTK", vtkVersion.GetVTKVersion())
    checks = {}
    for algorithm in (vtkClipPolyData, vtkClipDataSet, vtkTableBasedClipDataSet):
        rows = check_clipper(mesh, algorithm)
        checks.update({k: (rows[0][k], rows[1][k]) for k in rows[0]})
        checks.update(check_mixed(mesh, algorithm))
        print(algorithm.__name__, "passed on the two quads and 15 cuts of the triangles")
    print(f"{'At x=1.25':<17} {'Left':>12} {'Right':>12}")
    for key in PAIRS:
        ok, reason = compare(checks[key], AREA, key)
        if not ok:
            raise AssertionError(reason)
        left, right = checks[key]
        print(f"{key:<17} {left:12.9g} {right:12.9g}")


if __name__ == "__main__":
    main()
