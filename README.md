# Channel Wall Check

**A correct total can hide a measurement mistake.** In this example, the force on one part of a wall comes out 12% too high even though the total is exactly right.

Water flowing down a channel pulls on the wall. Engineers call this *drag*. If you’re comparing two designs to reduce drag near the entrance, you need to know how much of the pull falls on that section.

Channel Wall Check gives you a [tiny test file](wall.vtp) and a [Python checker](check.py). If two programs disagree on a simulation, try your usual measurement steps on this file first. You can verify the answer by hand and spot where the results diverge before rerunning a simulation.

## Where the extra force comes from

The test wall consists of two squares side by side. We want the force on the first square and the first quarter of the second. The height of each graph shows the pull per unit area. The colored area left of the dashed line gives the force on that section.

![Original pull increases from left to right. Averaging each square raises the force on the left from 1.5625 to 1.75. Both totals are 4.](wall-cut.png)

The pull gets stronger as you move right. Using one average for the whole second square gives its first quarter too much force. The force on the left goes from **1.5625 to 1.75**. The right part loses exactly what the left gained. Both totals are **4**.

**Keep the original values until you’ve cut out the section you want.** Once you have only an average for each square, you can’t tell how the force was distributed inside it.

The 12% is specific to these two squares. A [2018 artificial kidney study](https://pmc.ncbi.nlm.nih.gov/articles/PMC5809289/) inspired our [separate channel simulation](CHANNEL.md). There, the way we sum the force on part of the wall can change which calculation looks more accurate. [See what came from each source](#scope-and-sources).

[Check by hand](#verify-the-original-squares-by-hand) · [Try Python](#check-your-numbers-offline) · [Use ParaView](#try-it-in-a-postprocessor)

## Verify the original squares by hand

Each square is one unit wide and one unit high. The original pull, `ramp`, increases steadily. A second example, `bend`, starts out flat. The pull is the same from top to bottom and changes in a straight line between the positions shown.

| Position x | 0 | 1 | 2 |
| --- | ---: | ---: | ---: |
| `ramp` | 0 | 2 | 4 |
| `bend` | 1 | 1 | 5 |

The first square contributes 1 either way. For `ramp` the average of 0 and 2 is 1. For `bend` the pull stays at 1. The extra quarter has area 0.25. Multiply its average by that area and add 1.

- **Original.** A quarter of the way from 2 to 4, the pull reaches 2.5. The average across that quarter is 2.25. The result is 1 + 0.25 × 2.25 = **1.5625**.
- **Averaged.** The whole second square averages (2 + 4) ÷ 2 = 3. Using 3 for the quarter gives 1 + 0.25 × 3 = **1.75**.
- **Bend.** The pull rises from 1 to 2 in the quarter. The result is 1 + 0.25 × 1.5 = **1.375**.

The relative increase in the picture is (1.75 − 1.5625) ÷ 1.5625 = **12%**.

## Check your numbers offline

On GitHub, select **Code → Download ZIP**, unzip it and open a terminal in the folder containing [check.py](check.py). Use Python 3.10 or later. No extra packages are needed.

First try the original left and right totals. The numbers after `--areas` are the sizes of the two pieces. The `--expect ramp` option checks against the original rising line.

```sh
python3 check.py 1.5625 2.4375 --areas 1.25 0.75 --expect ramp
```

You should see `Consistent with ramp.` Now try the pair that still adds up to 4 but puts too much on the left.

```sh
python3 check.py 1.75 2.25 --areas 1.25 0.75 --expect ramp
```

This one **should fail**. The checker reports `Consistent with face_mean` and shows the pair it expected. If you see this on your own run of the example, look for a step that averaged each square before the cut.

To test your software, use its results and areas from the same example in the first command. The checker knows only this file and this cut.

## Try it in a postprocessor

A postprocessor reads simulation results. In ParaView, each square is a *cell*. A *clip* cuts the wall. An *integral* is the total over an area.

1. Open [wall.vtp](wall.vtp) as VTK XML PolyData. The two squares lie in the xy plane from x = 0 to 2. All numbers are dimensionless.
2. On the original wall, apply **Integrate Variables**. Leave **Divide Cell Data By Volume** off. In the spreadsheet view, check **Point Data** for `ramp` and `bend`, and **Cell Data** for `face_mean` and `Area`. Expect 4 for all three quantities and 2 for the area.
3. Select the original wall again. Apply **Clip** with a plane at origin `(1.25, 0, 0)` and normal `(1, 0, 0)`. Leave **Crinkle Clip** off so the cut can pass through a square. Turn **Invert** on to keep the left part (x ≤ 1.25). **Slice** would give only lines here.
4. Apply **Integrate Variables** to the clipped surface. Check that the area is **1.25**. Record the three integrals. Repeat from the original wall with the opposite **Invert** setting for the right part (x ≥ 1.25). Its area should be **0.75**.

| What you add up | Left | Right | Total |
| --- | ---: | ---: | ---: |
| `ramp` · original pull | 1.5625 | 2.4375 | 4 |
| `face_mean` · one average per square | 1.75 | 2.25 | 4 |
| `bend` · another distribution with the same square averages | 1.375 | 2.625 | 4 |

Both `ramp` and `bend` average 1 on the first square and 3 on the second. They give different answers on the left. If your software reports 1.75 for both, check whether it converted point values to cell averages before clipping.

## More checks for engineers

<details>
<summary>What happens if I average cell values onto points?</summary>

Try **Cell Data to Point Data** once before the two clips. Then start over and use it separately after each clip. Integrate the resulting point field `face_mean` in each case.

| When to average | Left | Right | Total |
| --- | ---: | ---: | ---: |
| Before cutting (`smooth_before`) | 2.03125 | 1.96875 | 4 |
| After cutting each piece (`smooth_after`) | 2.125 | 2.25 | 4.375 |

The second total is **9.375%** higher. With an unweighted average of cells sharing each point, the uncut point values are 1, 2, 3. After separate clips, the values are 1, 2, 3 on the left and 3, 3 on the right. The right piece lost a neighbor. These numbers assume shared vertices within each piece.

</details>

<details>
<summary>How should I compare signed flow through the wall?</summary>

The vectors `ramp_flow` and `bend_flow` have only a z component. For a chosen positive z direction, the z component from **Integrate Variables** equals the matching scalar integral. A signed flux also depends on which side you call positive.

With this file in ParaView 6.2.1, the [Surface Flow filter](https://www.paraview.org/paraview-docs/latest/python/paraview.simple.__init__.SurfaceFlow.html) gave −4 for each vector on the uncut wall. Reversing both faces’ vertex order changed that to +4. The [normal calculation in that version](https://github.com/Kitware/ParaView/blob/v6.2.1/VTKExtensions/FiltersGeneral/vtkSurfaceVectors.cxx#L92-L140) uses the order of the vertices. For this flat example, check the integral against your chosen direction before interpreting the sign. Other surfaces can have different orientations.

</details>

<details>
<summary>How do I read the checker's result?</summary>

Run `python3 check.py` to list all seven reference pairs for the cut at x = 1.25. You can supply two integrals without `--expect` to see which answers are compatible. For example, `python3 check.py 2.125 2.25` reports `smooth_after` and the change in the total.

Use `--expect` with `ramp`, `bend`, `face_mean`, `smooth_before`, `smooth_after`, `ramp_mixed` or `bend_mixed`. Include both areas with `--areas` to check coverage. The absolute tolerance is 0.000005. Exit codes are 0 for a match, 1 for a discrepancy and 2 for invalid arguments.

A match is a clue. Several operations can give the same numbers. Converting either point field to cells before clipping gives the `face_mean` pair. On these rectangles, converting after clipping preserves the original point integral.

</details>

<details>
<summary>What if the clip leaves trapezoids?</summary>

Try **Triangulate → Clip → Point Data to Cell Data → Integrate Variables**. Clipping a triangle can leave a trapezoid. The [default point-to-cell conversion](https://github.com/Kitware/VTK/blob/v9.6.2/Filters/Core/vtkPointDataToCellData.cxx#L75-L84) weights all corners equally. On a trapezoid that can differ from the average over its area, even for a linear field.

At x = 1.25, VTK 9.6.2 gave these results with one trapezoid per side and triangles elsewhere.

| Case | Left | Right | Right vs. original |
| --- | ---: | ---: | ---: |
| `ramp_mixed` | 601/384 | 303/128 | −2.885% |
| `bend_mixed` | 265/192 | 159/64 | −5.357% |

Try `python3 check.py 1.56510417 2.3671875 --areas 1.25 0.75 --expect ramp` to flag the first case.

Integrate the original point field on the clipped region. If you need cell values, split the clipped shapes into triangles **before** converting to cells and integrate with area weights. Both paths recover the original integrals here.

The optional VTK script tests 15 cuts at x = 1 + i/16 for i from 1 to 15. On this input, `vtkTableBasedClipDataSet` left trapezoids while `vtkClipDataSet` and `vtkClipPolyData` left only triangles. Results depend on version, settings and cell shapes. Curved cells and nonlinear fields are outside this test.

At x = 1.5, the trapezoids shift the two `ramp` answers by +1/48 and −1/48. Both areas and the sum of 4 still pass. The scripts test this second cut. The command-line checker accepts results for x = 1.25 only.

**Derivation.** Measure distance w from the tall edge toward the short edge. For 0 ≤ w ≤ h the trapezoid height is 1−w and the field is a+bw. The corner mean is a+bh/2. Its area-weighted error is the integral of b(h/2−w)(1−w), or bh³/12. For a cut at x = 1+t the left trapezoid has h=t and b=2 for `ramp`. The right has h=1−t and b=−2. Double the slopes for `bend`. On each triangle the corner mean is exact for these linear fields.

</details>

## Run the software checks

- `python3 -m unittest test_check` verifies the geometry, hand calculations, checker and channel comparison with standard Python.
- `python3 channel.py` replays the [16 × 1 channel comparison](CHANNEL.md). Solving it again is optional.
- With VTK 9.6.2 installed, `python3 verify_vtk.py` tests the file, three clipping filters, both conversion orders, area, normalization and scalar and vector integrals.

Tested with Python 3.12 and 3.13 for the standard-library checks and Python 3.12 for VTK and the optional solve. A separate run using ParaView 6.2.1’s Python interface reproduced all seven pairs and the signed flow results. The included [VTK script](verify_vtk.py) checks vector components directly.

## Scope and sources

### What came from the research?

[Platelet stress accumulation analysis to predict thrombogenicity of an artificial kidney](https://doi.org/10.1016/j.jbiomech.2018.01.014). *Journal of Biomechanics* **69** (2018), 26–33. [Open manuscript, section 2.1](https://pmc.ncbi.nlm.nih.gov/articles/PMC5809289/).

The paper describes a serpentine channel 32 mm wide and 2 mm high. We used that **16-to-1 ratio** for the [straight channel calculation](CHANNEL.md). We generated the grids and calculated the results independently. We chose the two squares and the cut for this test. The 12% comes from the arithmetic above.

[The Kidney Project’s engineering abstract](https://pharm.ucsf.edu/kidney/document/compliant-asn-hemofilter-design-based-on-computational-simulations-of-pulsatile-flowpdfpdf) explains why the location of wall shear matters. The researchers looked for regions of low shear. Our test adds up force over a chosen region. Those are different measurements. It cannot evaluate an implant or establish an error in that research.

### Why use two squares?

In a ParaView discussion, [post 2](https://discourse.paraview.org/t/surface-flow-filter-gives-a-wrong-value/2571/2) asked for data small enough to check by hand. That inspired this test. [Post 6](https://discourse.paraview.org/t/surface-flow-filter-gives-a-wrong-value/2571/6) supplied a water-flow case. [Post 12](https://discourse.paraview.org/t/surface-flow-filter-gives-a-wrong-value/2571/12) described a different pipe example. The writer reported closer agreement after multiplying each cell’s velocity through the section by its water fraction and integrating over the area.

A velocity saved by a solver for a cell can differ from the average of its corner values. Our two squares isolate that averaging step. They have no air or water fractions and cannot explain either reported discrepancy.

### How the calculations work

- ParaView documents how [Clip cuts cells](https://docs.paraview.org/en/latest/UsersGuide/filteringData.html#clip) and how [Integrate Variables computes totals](https://www.paraview.org/paraview-docs/latest/python/paraview.simple.__init__.IntegrateVariables.html).
- VTK describes how [cells contribute to point values](https://vtk.org/doc/nightly/html/classvtkCellDataToPointData.html). Its [box clip test](https://github.com/Kitware/VTK/blob/v9.6.2/Filters/General/Testing/Cxx/BoxClipTriangulateAndInterpolate.cxx) illustrates interpolation when cutting a mesh.
- The [VVF1 rectangular duct benchmark](https://help.mayahtt.com/tmg/topics/validation/VVF1_laminar_flow_through_rectangular_duct.html) compares uniform and uneven grids. Our optional channel example uses [scikit-fem](https://doi.org/10.21105/joss.02369) and checks the force on a segment that ends between grid points.

Independent, AI-assisted numerical example. No affiliation or endorsement is implied. [MIT license](LICENSE) for the original material to the extent rights are held. Third-party software is installed separately under its own terms.
