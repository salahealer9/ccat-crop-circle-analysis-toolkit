# CCAT Interior 5×12 Scaffold Analysis

Input: `circles_drag_60.csv`

Number of circles: **60**

Outer boundary excluded: **17 circles**

Interior circles tested: **43**

Coordinate centre: **(780.961, 763.546) px**

Candidate coordinate system: **5 rings × C12 sectors**

Angular phase: **27.091°**

## Radius vocabulary

| symbol   |   radius_class |   count |   mean_radius |   min_radius |   max_radius |
|:---------|---------------:|--------:|--------------:|-------------:|-------------:|
| A        |              1 |      15 |        25.626 |       21.187 |       29.267 |
| B        |              2 |      10 |        34.599 |       31.569 |       38.982 |
| C        |              3 |       8 |        44.915 |       41.638 |       48.236 |
| D        |              4 |      20 |        52.300 |       49.542 |       56.420 |
| E        |              5 |       7 |        76.802 |       68.667 |       86.096 |

## Radial ring summary

|   ring |   count |   interior_count |   mean_rho |   min_rho |   max_rho | symbols   |
|-------:|--------:|-----------------:|-----------:|----------:|----------:|:----------|
|      1 |       7 |                7 |     99.294 |    49.507 |   146.054 | AB        |
|      2 |      11 |               11 |    227.569 |   190.145 |   288.608 | ABCE      |
|      3 |      13 |               13 |    363.978 |   303.799 |   401.842 | BCDE      |
|      4 |      12 |               12 |    444.960 |   408.229 |   487.602 | ABCD      |
|      5 |      17 |                0 |    535.765 |   522.625 |   550.146 | CD        |

## 5×12 cell statistics

### All circles

|   cells |   occupied_cells |   empty_cells |   multi_circle_cells |   single_circle_cells |   occupancy_fraction |   multi_fraction_of_occupied |
|--------:|-----------------:|--------------:|---------------------:|----------------------:|---------------------:|-----------------------------:|
|  60.000 |           48.000 |        12.000 |               12.000 |                36.000 |                0.800 |                        0.250 |

### Interior only

|   cells |   occupied_cells |   empty_cells |   multi_circle_cells |   single_circle_cells |   occupancy_fraction |   multi_fraction_of_occupied |
|--------:|-----------------:|--------------:|---------------------:|----------------------:|---------------------:|-----------------------------:|
|  60.000 |           36.000 |        24.000 |                7.000 |                29.000 |                0.600 |                        0.194 |

## Interior C12 alignment metrics

Alignment tolerance: **±7.500°**

- Interior circles near C12 spokes: **21 / 43**
- Interior circles near C12 gaps: **22 / 43**
- Interior circles near either spoke or gap: **43 / 43**
- Mean absolute spoke residual: **8.005°**
- Mean absolute gap residual: **6.995°**
- Mean nearest residual: **3.639°**

## Null alignment test

| metric                            |   real |   null_mean |   null_std |       z |   p_empirical_high |
|:----------------------------------|-------:|------------:|-----------:|--------:|-------------------:|
| interior_C12_spoke_aligned        |     21 |     21.5050 |     3.2722 | -0.1543 |             0.6193 |
| interior_C12_gap_aligned          |     22 |     21.4950 |     3.2722 |  0.1543 |             0.5003 |
| interior_C12_spoke_or_gap_aligned |     43 |     43.0000 |     0.0000 |  0.0000 |             1.0000 |

## C12 phase scan

- Best phase offset for gap alignment: **25.292°**
- Best phase gap/either counts: **27 / 43**
- Selected-phase gap/either counts: **22 / 43**
- Selected-phase rank by gap-count: **310** among 720 offsets
- Selected-phase rank by either-count: **1** among 720 offsets

## Sector-count scan for the interior

|   sectors |   auto_phase_deg |   spoke_count |   gap_count |   either_count |   mean_abs_spoke_residual |   mean_abs_gap_residual |   mean_nearest_residual |   spoke_null_mean |   gap_null_mean |   either_null_mean |   gap_p_high |   either_p_high |
|----------:|-----------------:|--------------:|------------:|---------------:|--------------------------:|------------------------:|------------------------:|------------------:|----------------:|-------------------:|-------------:|----------------:|
|    7.0000 |          25.9286 |       11.0000 |     19.0000 |        30.0000 |                   13.5304 |                 12.1839 |                  5.9078 |           12.4967 |         12.5153 |            25.0120 |       0.0260 |          0.0830 |
|   11.0000 |          18.0000 |       16.0000 |     26.0000 |        42.0000 |                    8.9995 |                  7.3641 |                  4.5650 |           19.7863 |         19.6017 |            39.3880 |       0.0330 |          0.1120 |
|   17.0000 |           8.5000 |       26.0000 |     36.0000 |        43.0000 |                    6.1945 |                  4.3938 |                  2.4907 |           30.4850 |         30.4610 |            43.0000 |       0.0343 |          1.0000 |
|   12.0000 |          22.3750 |       16.0000 |     27.0000 |        43.0000 |                    8.2868 |                  6.7132 |                  3.7172 |           21.6240 |         21.3760 |            43.0000 |       0.0550 |          1.0000 |
|   20.0000 |          10.4000 |       39.0000 |     40.0000 |        43.0000 |                    4.4225 |                  4.5775 |                  2.5274 |           35.8387 |         35.7723 |            43.0000 |       0.0596 |          1.0000 |
|   19.0000 |           7.2895 |       29.0000 |     38.0000 |        43.0000 |                    5.2697 |                  4.2040 |                  2.2451 |           34.0823 |         34.0260 |            43.0000 |       0.0913 |          1.0000 |
|   13.0000 |           9.3462 |       22.0000 |     27.0000 |        43.0000 |                    7.2603 |                  6.5858 |                  3.1408 |           23.3423 |         23.2603 |            43.0000 |       0.1589 |          1.0000 |

## Interior ring × sector symbol matrix

|    | S01   | S02   | S03   | S04   | S05   | S06   | S07   | S08   | S09   | S10   | S11   | S12   |
|:---|:------|:------|:------|:------|:------|:------|:------|:------|:------|:------|:------|:------|
| R1 | A     | .     | .     | B     | .     | A     | .     | B     | A     | A     | B     | .     |
| R2 | .     | E     | C     | .     | AA    | E     | A     | .     | A     | E     | B     | AA    |
| R3 | EC    | D     | DC    | E     | D     | .     | BD    | E     | D     | .     | ED    | .     |
| R4 | .     | A     | A     | CB    | A     | D     | B     | A     | B     | B     | A     | B     |
| R5 | .     | .     | .     | .     | .     | .     | .     | .     | .     | .     | .     | .     |

## Candidate interior sequences

- Rings clockwise: `ABABAAB|AAECAAEAAEB|ECDDCEDDBEDDE|BAABCADBABBA|`
- Rings clockwise contiguous: `ABABAABAAECAAEAAEBECDDCEDDBEDDEBAABCADBABBA`
- Sectors outward: `AEC|EDA|CDCA|BECB|AADA|AED|ABDB|BEA|AADB|AEB|BBEDA|AAB`
- Sectors outward contiguous: `AECEDACDCABECBAADAAEDABDBBEAAADBAEBBBEDAAAB`
- Ring-sequence entropy norm: **0.944**
- Ring-sequence compression ratio: **0.837**
- Sector-sequence entropy norm: **0.944**
- Sector-sequence compression ratio: **0.837**

## Interpretation guide

- If C12 gives lower residuals and better cell organization than C17, the interior may use a 5×12 grammar while the exterior uses a 17-cycle boundary.
- If the selected C12 phase is not near the best phase, the 5×12 grid may be descriptive but not constructional.
- A significant gap/spoke alignment supports a real angular scaffold; cell statistics support a coordinate scaffold even when exact angular alignment is weak.
- This remains a construction-grammar test, not a text-decoding claim.

## Outputs

- `circles_5x12_annotated.csv`
- `interior_5x12_annotated.csv`
- `symbol_matrix_5x12_all.csv`
- `symbol_matrix_5x12_interior.csv`
- `count_matrix_5x12_all.csv`
- `count_matrix_5x12_interior.csv`
- `null_alignment_results.csv`
- `phase_scan_C12.csv`
- `sector_count_scan.csv`
- `interior_C12_alignment_overlay.png`
- `count_heatmap_5x12_all.png`
- `count_heatmap_5x12_interior.png`
- `phase_scan_C12.png`
- `sector_count_scan.png`
