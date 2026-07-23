# CCAT Radius-Neighbourhood Motif Null Test

Input: `circles_drag_60.csv`

Circles: **60**

Rings: **5**

Radius classes: **5**

Tolerances tested: **45, 50, 55, 60 px**

Null trials per tolerance/model: **5000**

## Radius vocabulary

| symbol   |   radius_class |   count |   mean_radius |   min_radius |   max_radius |
|:---------|---------------:|--------:|--------------:|-------------:|-------------:|
| A        |              1 |      15 |        25.626 |       21.187 |       29.267 |
| B        |              2 |      10 |        34.599 |       31.569 |       38.982 |
| C        |              3 |       8 |        44.915 |       41.638 |       48.236 |
| D        |              4 |      20 |        52.300 |       49.542 |       56.420 |
| E        |              5 |       7 |        76.802 |       68.667 |       86.096 |

## Motif definition

For every centre circle X, all unordered pairs of neighbouring circles are counted as centred motifs. For example, an E circle with neighbours A, A, A, B, B contributes A-E-A, A-E-B, and B-E-B motifs.

## Observed compact metrics across tolerances

|   tolerance_px |   n_edges |   edge_AE |   E_total_A_neighbours |   E_anchors_with_A |   motif_A-E-A |   motif_A-E-B |   motif_A-E-C |   same_symbol_edges |   mean_abs_class_diff |
|---------------:|----------:|----------:|-----------------------:|-------------------:|--------------:|--------------:|--------------:|--------------------:|----------------------:|
|         45.000 |    66.000 |    12.000 |                 12.000 |              6.000 |         8.000 |        10.000 |         2.000 |               7.000 |                 2.136 |
|         50.000 |    84.000 |    14.000 |                 14.000 |              6.000 |        11.000 |        16.000 |         3.000 |              10.000 |                 1.988 |
|         55.000 |    93.000 |    18.000 |                 18.000 |              7.000 |        17.000 |        24.000 |        10.000 |              11.000 |                 2.075 |
|         60.000 |   103.000 |    18.000 |                 18.000 |              7.000 |        17.000 |        25.000 |        10.000 |              14.000 |                 1.981 |

## Default tolerance 45px: ring-shuffle summary

|   tolerance_px | null_model   | metric                 |     real |   null_mean |   null_std |        z |   p_empirical | direction   |    q_bh |
|---------------:|:-------------|:-----------------------|---------:|------------:|-----------:|---------:|--------------:|:------------|--------:|
|       45.00000 | ring_shuffle | motif_B-A-E            | 10.00000 |     2.58040 |    1.68372 |  4.40668 |       0.00040 | high        | 0.00760 |
|       45.00000 | ring_shuffle | mean_abs_class_diff    |  2.13636 |     1.74783 |    0.12536 |  3.09934 |       0.00080 | high        | 0.00760 |
|       45.00000 | ring_shuffle | motif_A-E-B            | 10.00000 |     3.00860 |    2.11628 |  3.30363 |       0.00360 | high        | 0.02280 |
|       45.00000 | ring_shuffle | motif_C-E-C            |  3.00000 |     0.21360 |    0.50082 |  5.56363 |       0.00880 | high        | 0.04179 |
|       45.00000 | ring_shuffle | motif_D-C-E            |  5.00000 |     1.22040 |    1.24633 |  3.03259 |       0.01620 | high        | 0.04221 |
|       45.00000 | ring_shuffle | E_total_A_neighbours   | 12.00000 |     6.83440 |    2.14502 |  2.40819 |       0.01760 | high        | 0.04221 |
|       45.00000 | ring_shuffle | edge_AE                | 12.00000 |     6.83440 |    2.14502 |  2.40819 |       0.01760 | high        | 0.04221 |
|       45.00000 | ring_shuffle | same_symbol_edges      |  7.00000 |    13.06540 |    2.78917 | -2.17462 |       0.02000 | low         | 0.04221 |
|       45.00000 | ring_shuffle | same_symbol_rate       |  0.10606 |     0.19796 |    0.04226 | -2.17462 |       0.02000 | low         | 0.04221 |
|       45.00000 | ring_shuffle | motif_A-E-A            |  8.00000 |     2.71820 |    2.26659 |  2.33029 |       0.03919 | high        | 0.07184 |
|       45.00000 | ring_shuffle | edge_CE                |  5.00000 |     2.16280 |    1.27711 |  2.22157 |       0.04159 | high        | 0.07184 |
|       45.00000 | ring_shuffle | E_anchors_with_2plus_A |  4.00000 |     1.68140 |    1.05836 |  2.19076 |       0.04939 | high        | 0.07820 |
|       45.00000 | ring_shuffle | motif_B-E-C            |  3.00000 |     1.00200 |    1.12599 |  1.77444 |       0.09858 | high        | 0.14408 |
|       45.00000 | ring_shuffle | motif_A-A-E            |  7.00000 |     4.32600 |    2.30980 |  1.15767 |       0.17257 | high        | 0.23420 |
|       45.00000 | ring_shuffle | motif_A-B-A            |  6.00000 |     3.79340 |    2.25533 |  0.97839 |       0.20736 | high        | 0.26265 |
|       45.00000 | ring_shuffle | E_anchors_with_A       |  6.00000 |     4.67440 |    1.15579 |  1.14692 |       0.24195 | high        | 0.28732 |
|       45.00000 | ring_shuffle | E_anchors_with_A_and_B |  3.00000 |     1.82040 |    1.10580 |  1.06674 |       0.25835 | high        | 0.28874 |
|       45.00000 | ring_shuffle | motif_B-E-B            |  1.00000 |     0.66520 |    0.88185 |  0.37966 |       0.47331 | high        | 0.48270 |
|       45.00000 | ring_shuffle | motif_A-E-C            |  2.00000 |     1.70700 |    1.56616 |  0.18708 |       0.48270 | high        | 0.48270 |

## Default tolerance 45px: global-shuffle summary

|   tolerance_px | null_model     | metric                 |     real |   null_mean |   null_std |        z |   p_empirical | direction   |    q_bh |
|---------------:|:---------------|:-----------------------|---------:|------------:|-----------:|---------:|--------------:|:------------|--------:|
|       45.00000 | global_shuffle | mean_abs_class_diff    |  2.13636 |     1.58953 |    0.14468 |  3.77966 |       0.00020 | high        | 0.00127 |
|       45.00000 | global_shuffle | motif_A-E-B            | 10.00000 |     1.31900 |    1.39371 |  6.22870 |       0.00020 | high        | 0.00127 |
|       45.00000 | global_shuffle | motif_B-A-E            | 10.00000 |     1.31820 |    1.31624 |  6.59590 |       0.00020 | high        | 0.00127 |
|       45.00000 | global_shuffle | E_total_A_neighbours   | 12.00000 |     3.90160 |    1.84895 |  4.38001 |       0.00120 | high        | 0.00456 |
|       45.00000 | global_shuffle | edge_AE                | 12.00000 |     3.90160 |    1.84895 |  4.38001 |       0.00120 | high        | 0.00456 |
|       45.00000 | global_shuffle | motif_A-E-A            |  8.00000 |     0.91980 |    1.21658 |  5.81976 |       0.00160 | high        | 0.00507 |
|       45.00000 | global_shuffle | E_anchors_with_2plus_A |  4.00000 |     0.71960 |    0.79139 |  4.14510 |       0.00360 | high        | 0.00977 |
|       45.00000 | global_shuffle | same_symbol_edges      |  7.00000 |    14.47240 |    3.26977 | -2.28530 |       0.01000 | low         | 0.02111 |
|       45.00000 | global_shuffle | same_symbol_rate       |  0.10606 |     0.21928 |    0.04954 | -2.28530 |       0.01000 | low         | 0.02111 |
|       45.00000 | global_shuffle | motif_C-E-C            |  3.00000 |     0.24580 |    0.54831 |  5.02308 |       0.01160 | high        | 0.02204 |
|       45.00000 | global_shuffle | motif_A-B-A            |  6.00000 |     1.33600 |    1.44925 |  3.21822 |       0.01880 | high        | 0.03247 |
|       45.00000 | global_shuffle | motif_A-A-E            |  7.00000 |     1.83820 |    1.80518 |  2.85944 |       0.02320 | high        | 0.03673 |
|       45.00000 | global_shuffle | E_anchors_with_A       |  6.00000 |     3.08480 |    1.27685 |  2.28313 |       0.02679 | high        | 0.03916 |
|       45.00000 | global_shuffle | motif_D-C-E            |  5.00000 |     1.42180 |    1.46871 |  2.43628 |       0.03919 | high        | 0.05319 |
|       45.00000 | global_shuffle | motif_B-E-C            |  3.00000 |     0.70400 |    0.95884 |  2.39457 |       0.05059 | high        | 0.06292 |
|       45.00000 | global_shuffle | edge_CE                |  5.00000 |     2.08160 |    1.38033 |  2.11427 |       0.05299 | high        | 0.06292 |
|       45.00000 | global_shuffle | E_anchors_with_A_and_B |  3.00000 |     0.96640 |    0.91555 |  2.22117 |       0.06059 | high        | 0.06772 |
|       45.00000 | global_shuffle | motif_A-E-C            |  2.00000 |     1.04800 |    1.21573 |  0.78307 |       0.29694 | high        | 0.29814 |
|       45.00000 | global_shuffle | motif_B-E-B            |  1.00000 |     0.39560 |    0.72966 |  0.82833 |       0.29814 | high        | 0.29814 |

## Default tolerance 45px: E-anchor neighbourhoods

|   id |   ring |   degree | neighbour_signature   |   n_A |   n_B |   n_C |   n_D |   n_E |
|-----:|-------:|---------:|:----------------------|------:|------:|------:|------:|------:|
|    1 |      2 |        4 | AAAD                  |     3 |     0 |     0 |     1 |     0 |
|   17 |      2 |        3 | AAB                   |     2 |     1 |     0 |     0 |     0 |
|   22 |      2 |        2 | AC                    |     1 |     0 |     1 |     0 |     0 |
|    8 |      3 |        3 | AAB                   |     2 |     1 |     0 |     0 |     0 |
|   23 |      3 |        4 | BCCC                  |     0 |     1 |     3 |     0 |     0 |
|   24 |      3 |        5 | AAABB                 |     3 |     2 |     0 |     0 |     0 |
|   25 |      3 |        2 | AC                    |     1 |     0 |     1 |     0 |     0 |

## Default tolerance 45px: top centred motifs

| motif   |   count |
|:--------|--------:|
| A-E-B   |      10 |
| B-A-E   |      10 |
| A-E-A   |       8 |
| A-A-E   |       7 |
| D-A-D   |       6 |
| D-B-E   |       6 |
| A-B-A   |       6 |
| A-A-B   |       6 |
| A-D-C   |       5 |
| D-C-E   |       5 |
| A-E-D   |       3 |
| A-D-D   |       3 |
| E-A-E   |       3 |
| B-E-C   |       3 |
| C-E-C   |       3 |
| A-B-B   |       3 |
| C-B-D   |       3 |
| C-A-D   |       3 |
| A-D-A   |       2 |
| B-A-B   |       2 |
| A-E-C   |       2 |
| D-C-D   |       2 |
| C-D-D   |       2 |
| D-B-D   |       2 |
| C-A-E   |       2 |

## Default tolerance 45px: leave-one-E-out sensitivity

|   removed_E_id |   edge_AE |   E_total_A_neighbours |   E_anchors_with_A |   motif_A-E-A |   motif_A-E-B |   motif_A-E-C |
|---------------:|----------:|-----------------------:|-------------------:|--------------:|--------------:|--------------:|
|              1 |         9 |                      9 |                  5 |             5 |            10 |             2 |
|              8 |        10 |                     10 |                  5 |             7 |             8 |             2 |
|             17 |        10 |                     10 |                  5 |             7 |             8 |             2 |
|             22 |        11 |                     11 |                  5 |             8 |            10 |             1 |
|             23 |        12 |                     12 |                  6 |             8 |            10 |             2 |
|             24 |         9 |                      9 |                  5 |             5 |             4 |             2 |
|             25 |        11 |                     11 |                  5 |             8 |            10 |             1 |

## Interpretation guide

- A robust motif signal should survive the ring-shuffle null across neighbouring tolerances.
- A signal dominated by one E anchor will weaken strongly in leave-one-E-out sensitivity.
- A distributed motif grammar should persist qualitatively after removing any single E circle.
- This remains a construction-grammar test, not a decoding claim.

## Outputs

- `radius_neighbourhood_motif_sweep_summary.csv`
- `radius_neighbourhood_motif_observed_compact.csv`
- `circles_motif_annotated.csv`
- `tol_*/contacts_annotated.csv`
- `tol_*/neighbourhood_signatures.csv`
- `tol_*/centered_motif_counts.csv`
- `tol_*/motif_anchor_table.csv`
- `tol_*/leave_one_E_out_metrics.csv`
- `tol_*/summary_global_shuffle.csv`
- `tol_*/summary_ring_shuffle.csv`
- `p_sweep_edge_AE.png`
- `p_sweep_motif_A-E-A.png`
- `p_sweep_motif_A-E-B.png`
