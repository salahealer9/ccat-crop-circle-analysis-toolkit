# CCAT Interior-vs-Boundary Scaffold Analysis

Input: `circles_drag_60.csv`

Number of circles: **60**

Outer boundary count: **17**

Interior circle count: **43**

Fitted boundary centre: **(774.986, 771.631) px**

Fitted boundary radius: **535.826 px**

Boundary phase: **280.404°**

Boundary regular-17 angular RMSE: **4.516°**

Outer angular gap mean/std: **21.176° / 2.949°**

Outer boundary symbol sequence: `CDDDDDDDDDDDDDCCC`

## Radius vocabulary

| symbol   |   radius_class |   count |   mean_radius |   min_radius |   max_radius |
|:---------|---------------:|--------:|--------------:|-------------:|-------------:|
| A        |              1 |      15 |        25.626 |       21.187 |       29.267 |
| B        |              2 |      10 |        34.599 |       31.569 |       38.982 |
| C        |              3 |       8 |        44.915 |       41.638 |       48.236 |
| D        |              4 |      20 |        52.300 |       49.542 |       56.420 |
| E        |              5 |       7 |        76.802 |       68.667 |       86.096 |

## Radial ring summary

|   ring |   count |   mean_rho |   min_rho |   max_rho | symbols   |
|-------:|--------:|-----------:|----------:|----------:|:----------|
|      1 |       7 |     97.911 |    56.568 |   141.732 | AB        |
|      2 |      12 |    233.251 |   193.975 |   293.897 | ABCE      |
|      3 |      12 |    370.033 |   313.882 |   403.999 | CDE       |
|      4 |      12 |    445.470 |   411.536 |   483.505 | ABC       |
|      5 |      17 |    535.808 |   527.878 |   545.994 | CD        |

## Boundary spoke summary

|   spoke |   count |   interior_count | symbols   |
|--------:|--------:|-----------------:|:----------|
|       1 |       3 |                2 | AD        |
|       2 |       5 |                4 | ABCE      |
|       3 |       3 |                2 | BCD       |
|       4 |       3 |                2 | BC        |
|       5 |       5 |                4 | ABCE      |
|       6 |       3 |                2 | ADE       |
|       7 |       4 |                3 | ACDE      |
|       8 |       3 |                2 | AD        |
|       9 |       3 |                2 | AD        |
|      10 |       4 |                3 | BCD       |
|      11 |       4 |                3 | BCDE      |
|      12 |       4 |                3 | AD        |
|      13 |       2 |                1 | AD        |
|      14 |       4 |                3 | ADE       |
|      15 |       3 |                2 | BD        |
|      16 |       3 |                2 | ABD       |
|      17 |       4 |                3 | ABDE      |

## Interior alignment metrics

Alignment tolerance: **±5.000°**

- Interior circles near C17 spokes: **12 / 43**
- Interior circles near C17 gaps: **26 / 43**
- Interior circles near either spoke or gap: **38 / 43**
- Mean absolute spoke residual: **6.071°**
- Mean absolute gap residual: **4.517°**
- Mean nearest scaffold residual: **2.905°**

## Null alignment test

| metric                              |   real |   null_mean |   null_std |       z |   p_empirical | direction   |
|:------------------------------------|-------:|------------:|-----------:|--------:|--------------:|:------------|
| interior_spoke_aligned_count        |     12 |     20.2778 |     3.2551 | -2.5430 |        0.9975 | high        |
| interior_gap_aligned_count          |     26 |     20.3337 |     3.2364 |  1.7508 |        0.0575 | high        |
| interior_spoke_or_gap_aligned_count |     38 |     40.6115 |     1.5088 | -1.7309 |        0.9685 | high        |

## Phase-scan check

The phase scan asks whether the fitted boundary phase is close to the best interior-alignment phase.

- Best phase offset for either-alignment count: **18.235°**
- Best either-alignment count: **43 / 43**
- Boundary-phase either-alignment count: **38 / 43**
- Boundary-phase rank by either-count: **647** among 720 tested offsets

## Ring × boundary-spoke symbol matrix

|    | S01   | S02   | S03   | S04   | S05   | S06   | S07   | S08   | S09   | S10   | S11   | S12   | S13   | S14   | S15   | S16   | S17   |
|:---|:------|:------|:------|:------|:------|:------|:------|:------|:------|:------|:------|:------|:------|:------|:------|:------|:------|
| R1 | .     | AA    | .     | B     | .     | .     | A     | .     | .     | .     | B     | .     | .     | A     | .     | .     | B     |
| R2 | A     | E     | .     | B     | A     | A     | E     | .     | .     | C     | .     | AA    | .     | E     | B     | A     | .     |
| R3 | D     | .     | D     | .     | E     | E     | .     | D     | D     | C     | E     | D     | .     | D     | D     | .     | E     |
| R4 | .     | B     | B     | .     | BA    | .     | C     | A     | A     | B     | C     | .     | A     | .     | .     | B     | A     |
| R5 | D     | C     | C     | C     | C     | D     | D     | D     | D     | D     | D     | D     | D     | D     | D     | D     | D     |

## Interpretation guide

- Significant spoke/gap alignment suggests the interior is constructed relative to the 17-boundary scaffold.
- Weak alignment suggests the 17-cycle may be mainly a boundary grammar, not the interior coordinate system.
- The phase scan checks whether the outer-boundary phase is special for the interior.
- This is a construction-grammar test, not a text-decoding claim.

## Outputs

- `circles_boundary_scaffold_annotated.csv`
- `interior_circles_scaffold.csv`
- `outer_boundary_scaffold.csv`
- `ring_by_spoke_symbol_matrix.csv`
- `ring_by_spoke_count_matrix.csv`
- `null_alignment_results.csv`
- `phase_scan.csv`
- `boundary_scaffold_overlay.png`
- `interior_alignment_overlay.png`
- `interior_residual_histogram.png`
- `phase_scan_alignment.png`
- `ring_by_spoke_count_heatmap.png`
