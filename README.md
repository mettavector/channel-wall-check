# Channel wall check

A two-cell test for anyone integrating a field over part of a surface. **The area and the total can both be right while each side is wrong.**

Two point fields have the **same mean on every cell** and the **same total over the wall**. Clip through the second cell, and their integrals differ. Use the [two squares](wall.vtp) to test which information your postprocessing steps preserve before comparing local forces or fluxes. You can [check numbers with standard Python](#check-your-numbers-offline) without running a simulation.

## Try it in a postprocessor

1. Save the raw [wall.vtp](wall.vtp) file and open it as VTK XML PolyData. It has two unit squares in the xy plane with normals along +z. All quantities are dimensionless.
2. Integrate the full surface. Its area is 2. Both point scalars (`ramp`, `bend`) and the cell scalar (`face_mean`) should each integrate to 4.
3. Starting from the original file, clip with a plane through (1.25, 0, 0) normal to (1, 0, 0). Keep x ≤ 1.25. Use a geometric clip that cuts through cells. In ParaView, leave **Crinkle Clip** off. Use **Clip** to retain area. A **Slice** here would give lines.
4. Integrate this piece. Repeat from the original for x ≥ 1.25 by reversing the selection. Check the areas first. They should be **1.25** and **0.75**. In ParaView use **Integrate Variables** and leave **Divide Cell Data By Volume** off. Inspect both Point Data and Cell Data.

| What you integrate | Left | Right | Sum |
| --- | ---: | ---: | ---: |
| `ramp` at points | 1.5625 | 2.4375 | 4 |
| `bend` at points | 1.375 | 2.625 | 4 |
| `face_mean` on cells | 1.75 | 2.25 | 4 |
| `face_mean` averaged onto points before clipping | 2.03125 | 1.96875 | 4 |
| `face_mean` averaged onto points separately after clipping | 2.125 | 2.25 | 4.375 |

To try the last two rows, insert **Cell Data to Point Data** once before the two clips, then repeat with one conversion on each clipped piece instead. Integrate the resulting point field in each case.

Moving cell-to-point averaging after the split increases the combined integral by **9.375%**. The right piece loses a neighbor when you cut it away, so the interpolation changes. The last two rows assume an unweighted average over the cells sharing each point, with shared vertices retained within each piece.

The point vectors `ramp_flow` and `bend_flow` have only a z component. Their signed flux through the surface with +z normals equals the corresponding point scalar integral. Check normal direction before comparing signs.

## Check your numbers offline

In a local copy, use Python 3.10 or later. These commands need no third-party packages.

```sh
python3 check.py
python3 check.py 1.5625 2.4375 --areas 1.25 0.75 --expect ramp
python3 check.py 2.125 2.25
python3 -m unittest test_check
```

Try a deliberate mismatch. The total is still 4, but this command should exit with status 1 and point to the cell means.

```sh
python3 check.py 1.75 2.25 --areas 1.25 0.75 --expect ramp
```

Use `--expect` with `ramp`, `bend`, `face_mean`, `smooth_before` or `smooth_after` for the rows above. The mixed-shape test below adds `ramp_mixed` and `bend_mixed`. Without an expectation the checker reports compatible results. The absolute tolerance is 0.000005. Supply both areas to check coverage. Exit codes are 0 for a match, 1 for a discrepancy and 2 for invalid arguments.

**Matching numbers cannot identify the workflow.** Converting either point field to cells before clipping gives the same pair as `face_mean`. Converting after clipping preserves the point field's integral on these rectangular pieces. A different field could also match. This checker recognizes only the fixed fixture and cut above.

## When the covered area is right but the integral is wrong

Try **Triangulate → Clip → Point Data to Cell Data → Integrate Variables**. Check the shapes left by the clip. A cut triangle can leave a trapezoid. The [default point-to-cell conversion](https://github.com/Kitware/VTK/blob/v9.6.2/Filters/Core/vtkPointDataToCellData.cxx#L75-L84) gives each corner equal weight. On a trapezoid this can differ from the area mean, even for a linear field.

For the same cut at x = 1.25, with one trapezoid and the remaining cells triangular on each side, VTK 9.6.2 produced these integrals.

| Field | Left | Right | Right relative to the point integral |
| --- | ---: | ---: | ---: |
| `ramp_mixed` | 601/384 | 303/128 | −2.885% |
| `bend_mixed` | 265/192 | 159/64 | −5.357% |

For example, `python3 check.py 1.56510417 2.3671875 --areas 1.25 .75 --expect ramp` flags the first case.

For a control, integrate the original point field on the clipped pieces. If you need cell values, split the clipped pieces into triangles **before** averaging onto cells and integrate with area weights. Both paths recover the first two rows for these piecewise affine fields. Once only the corner averages survive, changing the shapes cannot recover the missing values.

The optional VTK script checks 15 cuts at x = 1 + i/16 for i from 1 to 15. On this triangulated input, `vtkTableBasedClipDataSet` left trapezoids. `vtkClipDataSet` and `vtkClipPolyData` left only triangles. The results depend on the output shapes, settings and version. These tests do not establish accuracy for curved cells or nonlinear fields.

**A hidden error.** Move the cut to x = 1.5. With the trapezoids, the two `ramp` integrals shift by +1/48 and −1/48. Both areas and the sum of 4 still pass. This second cut is tested by the scripts. The command-line number checker compares only against the x = 1.25 reference.

<details>
<summary>Derive the trapezoid errors</summary>

Measure distance w horizontally from the tall edge toward the short edge. In each trapezoid the vertical height is 1−w and the field is a+bw for 0 ≤ w ≤ h. Its vertex mean is a+bh/2. Multiplying by area and subtracting the exact integral leaves the integral of b(h/2−w)(1−w) from 0 to h, or bh³/12.

For a cut at x = 1+t, the left trapezoid for `ramp` has h=t and b=2. On the right, h=1−t and b=−2. For `bend`, double both slopes. The triangles contribute zero error because the fields are affine on each triangle.

</details>

## Verify the original squares by hand

Both rows of vertices have the same values.

| x | 0 | 1 | 2 |
| --- | ---: | ---: | ---: |
| `ramp` | 0 | 2 | 4 |
| `bend` | 1 | 1 | 5 |

On each square the values vary linearly in x. Average the endpoints to get the cell means 1 and 3 for both fields. The left selection includes the first square and one quarter of the second.

- For `ramp`, the values on that quarter run from 2 to 2.5. Its contribution is 0.25 × 2.25.
- For `bend`, the values run from 1 to 2. Its contribution is 0.25 × 1.5.
- With only the cell mean, the contribution is 0.25 × 3.

Add 1 to each contribution. This explains the first three rows. For cell-to-point conversion, the uncut vertex values are 1, 2, 3. After clipping separately they become 1, 2, 3 on the left and 3, 3 on the right.

## Run the software checks

- [verify_vtk.py](verify_vtk.py) reads the file and tests three clipping filters, both orders of conversion, covered area, cell normalization and scalar and vector integrals. With VTK 9.6.2 installed, run `python3 verify_vtk.py`. This runs VTK directly without a graphical interface.
- [A 16 × 1 channel example](CHANNEL.md) shows how a final partial face can reverse a close comparison between two grids. Run `python3 channel.py` to replay it. The optional finite element calculation is separate from the two-cell test.

Tested with Python 3.12 and 3.13 for the standard-library checks and Python 3.12 for the VTK and finite element checks. The VTK script checks component integrals. It does not run the ParaView GUI or its Surface Flow filter.

## Scope and sources

A [public support question](https://discourse.paraview.org/t/surface-flow-filter-gives-a-wrong-value/2571) asked for surface data small enough to check by hand. This synthetic fixture isolates data representation and filter order. It does not diagnose the reported discrepancy. The [VTK box clip example](https://github.com/Kitware/VTK/blob/v9.6.2/Filters/General/Testing/Cxx/BoxClipTriangulateAndInterpolate.cxx) visualizes interpolation on clipped pieces. Here you can check the numerical integrals on both sides and reproduce the change when you convert the field. The calculations use established [clipping](https://docs.paraview.org/en/latest/UsersGuide/filteringData.html#clip), [cell-to-point averaging](https://vtk.org/doc/nightly/html/classvtkCellDataToPointData.html) and [integration](https://www.paraview.org/paraview-docs/latest/python/paraview.simple.__init__.IntegrateVariables.html) operations.

Independent, AI-assisted numerical example. No affiliation or endorsement is implied. [MIT license](LICENSE) for the original material to the extent rights are held. Third-party software is installed separately under its own terms.
