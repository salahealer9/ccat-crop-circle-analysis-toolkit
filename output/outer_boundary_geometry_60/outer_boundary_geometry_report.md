# CCAT Outer Boundary Geometry Test
Input: `circles_drag_60.csv`
Number of circles: **60**
Estimated global centre: **(780.961, 763.546) px**
Outer band selected as ring: **5 of 5**
Outer-band circle count: **17**
Outer sequence clockwise by angle: `CDDDDDDDDDDDDDCCC`
Outer IDs clockwise: `45 48 49 52 58 56 55 10 5 4 6 12 13 16 42 43 44`

## Radius vocabulary
| symbol   |   radius_class |   count |   mean_radius |   min_radius |   max_radius |
|:---------|---------------:|--------:|--------------:|-------------:|-------------:|
| A        |              1 |      15 |        25.626 |       21.187 |       29.267 |
| B        |              2 |      10 |        34.599 |       31.569 |       38.982 |
| C        |              3 |       8 |        44.915 |       41.638 |       48.236 |
| D        |              4 |      20 |        52.300 |       49.542 |       56.420 |
| E        |              5 |       7 |        76.802 |       68.667 |       86.096 |

## Boundary angular geometry
- Ideal regular-17 angular gap: **21.176°**
- Observed mean gap: **21.176°**
- Observed gap std: **2.940°**
- Gap coefficient of variation: **0.139**
- Min / max gap: **16.462° / 25.580°**
- Best-fit regular-17 angular RMSE: **4.464°**
- Best-fit regular-17 max abs angular residual: **8.994°**

## Fitted circle through outer centres
- Fitted centre: **(774.986, 771.631) px**
- Fitted centre-ring radius: **535.826 px**
- Radial residual RMSE: **4.397 px**
- Radial residual MAE: **3.668 px**
- Normalized radial RMSE: **0.0082**

## Longest same-symbol boundary run
- Run symbol: **D**
- Run length: **13 of 17**
- Run start/end order: **2 → 14**
- Run circle IDs: `48 49 52 58 56 55 10 5 4 6 12 13 16`
- Outer sequence compression ratio: **0.8235**

## Focused null tests
| test                           | direction   |    real |   null_mean |   null_std |       z |   p_empirical |
|:-------------------------------|:------------|--------:|------------:|-----------:|--------:|--------------:|
| uniform_angles_gap_std         | low         |  2.9402 |     19.5863 |     4.0801 | -4.0798 |        0.0001 |
| uniform_angles_polygon_rmse    | low         |  4.4637 |     23.3506 |     7.1861 | -2.6283 |        0.0001 |
| symbol_permutation_longest_run | high        | 13.0000 |      7.2477 |     1.9193 |  2.9971 |        0.0071 |
| symbol_permutation_compression | low         |  0.8235 |      0.9935 |     0.0725 | -2.3435 |        0.0131 |

## Interpretation
This test asks whether the reported 17-circle external boundary behaves like a coherent geometric cycle and whether the long D-run is exceptional under a symbol-order shuffle. A low p-value for angular gap regularity supports a boundary scaffold; a low p-value for the longest run supports a deliberate boundary grammar. Neither result proves text encoding.

## Outputs
- `outer_boundary_geometry.csv`
- `angular_gaps.csv`
- `null_results.csv`
- `boundary_17gon_overlay.png`
- `angular_gap_bar.png`
- `run_sequence_strip.png`
- `null_gap_std_hist.png`
- `null_outer_run_hist.png`
