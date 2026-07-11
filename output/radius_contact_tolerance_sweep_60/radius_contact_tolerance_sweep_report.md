# CCAT Radius-Contact Tolerance Sweep

Input: `circles_drag_60.csv`

Circles: **60**

Radius classes: **5**

Rings: **5**

Tolerances tested: **30, 35, 40, 45, 50, 55, 60 px**

Null trials per tolerance/model: **5000**

## Radius vocabulary

| symbol   |   radius_class |   count |   mean_radius |   min_radius |   max_radius |
|:---------|---------------:|--------:|--------------:|-------------:|-------------:|
| A        |              1 |      15 |        25.626 |       21.187 |       29.267 |
| B        |              2 |      10 |        34.599 |       31.569 |       38.982 |
| C        |              3 |       8 |        44.915 |       41.638 |       48.236 |
| D        |              4 |      20 |        52.300 |       49.542 |       56.420 |
| E        |              5 |       7 |        76.802 |       68.667 |       86.096 |

## Pre-registered metrics

- `pair_AE`: high is interesting
- `pair_CE`: high is interesting
- `same_symbol_edges`: low is interesting
- `same_symbol_rate`: low is interesting
- `mean_abs_class_diff`: high is interesting

## Compact tolerance summary

|   tolerance_px | null_model     |   pair_AE_real |   pair_AE_p |   pair_AE_q |   pair_AE_z |   pair_CE_real |   pair_CE_p |   pair_CE_q |   pair_CE_z |   same_symbol_edges_real |   same_symbol_edges_p |   same_symbol_edges_q |   same_symbol_edges_z |   same_symbol_rate_real |   same_symbol_rate_p |   same_symbol_rate_q |   same_symbol_rate_z |   mean_abs_class_diff_real |   mean_abs_class_diff_p |   mean_abs_class_diff_q |   mean_abs_class_diff_z |
|---------------:|:---------------|---------------:|------------:|------------:|------------:|---------------:|------------:|------------:|------------:|-------------------------:|----------------------:|----------------------:|----------------------:|------------------------:|---------------------:|---------------------:|---------------------:|---------------------------:|------------------------:|------------------------:|------------------------:|
|       30.00000 | global_shuffle |        0.00000 |     1.00000 |     1.00000 |    -0.61874 |        1.00000 |     0.18516 |     0.21766 |     1.90465 |                  2.00000 |               0.88162 |               0.90755 |               0.68703 |                 0.33333 |              0.88162 |              0.90755 |              0.68703 |                    1.50000 |                 0.62527 |                 0.68389 |                -0.16141 |
|       30.00000 | ring_shuffle   |        0.00000 |     1.00000 |     1.00000 |    -1.14974 |        1.00000 |     0.24875 |     0.33424 |     1.50538 |                  2.00000 |               0.92362 |               0.95078 |               0.91943 |                 0.33333 |              0.92362 |              0.95078 |              0.91943 |                    1.50000 |                 0.80764 |                 0.88335 |                -0.76101 |
|       35.00000 | global_shuffle |        3.00000 |     0.16797 |     0.21766 |     1.33438 |        4.00000 |     0.00800 |     0.02333 |     3.70028 |                  3.00000 |               0.18656 |               0.21766 |              -1.14931 |                 0.12500 |              0.18656 |              0.21766 |             -1.14931 |                    2.08333 |                 0.03119 |                 0.04963 |                 2.01273 |
|       35.00000 | ring_shuffle   |        3.00000 |     0.59168 |     0.66803 |     0.06824 |        4.00000 |     0.01220 |     0.02846 |     3.10945 |                  3.00000 |               0.27315 |               0.33424 |              -0.89747 |                 0.12500 |              0.27315 |              0.33424 |             -0.89747 |                    2.08333 |                 0.14697 |                 0.21433 |                 1.14903 |
|       40.00000 | global_shuffle |        5.00000 |     0.09578 |     0.13968 |     1.67329 |        5.00000 |     0.00700 |     0.02227 |     3.34977 |                  4.00000 |               0.02519 |               0.04199 |              -2.02070 |                 0.09524 |              0.02519 |              0.04199 |             -2.02070 |                    2.02381 |                 0.01200 |                 0.02635 |                 2.36115 |
|       40.00000 | ring_shuffle   |        5.00000 |     0.43191 |     0.50390 |     0.40754 |        5.00000 |     0.00720 |     0.02290 |     3.21523 |                  4.00000 |               0.05719 |               0.09531 |              -1.72022 |                 0.09524 |              0.05719 |              0.09531 |             -1.72022 |                    2.02381 |                 0.06259 |                 0.09957 |                 1.61501 |
|       45.00000 | global_shuffle |       12.00000 |     0.00120 |     0.00525 |     4.38001 |        5.00000 |     0.05299 |     0.08064 |     2.11427 |                  7.00000 |               0.01000 |               0.02500 |              -2.28530 |                 0.10606 |              0.01000 |              0.02500 |             -2.28530 |                    2.13636 |                 0.00020 |                 0.00117 |                 3.77966 |
|       45.00000 | ring_shuffle   |       12.00000 |     0.01760 |     0.03849 |     2.40819 |        5.00000 |     0.04159 |     0.07662 |     2.22157 |                  7.00000 |               0.02000 |               0.03888 |              -2.17462 |                 0.10606 |              0.02000 |              0.03888 |             -2.17462 |                    2.13636 |                 0.00080 |                 0.00700 |                 3.09934 |
|       50.00000 | global_shuffle |       14.00000 |     0.00020 |     0.00117 |     4.50242 |        5.00000 |     0.11158 |     0.15621 |     1.55615 |                 10.00000 |               0.01280 |               0.02635 |              -2.26564 |                 0.11905 |              0.01280 |              0.02635 |             -2.26564 |                    1.98810 |                 0.00080 |                 0.00400 |                 3.16358 |
|       50.00000 | ring_shuffle   |       14.00000 |     0.00820 |     0.02391 |     2.66034 |        5.00000 |     0.11798 |     0.17953 |     1.53972 |                 10.00000 |               0.00480 |               0.01680 |              -2.58384 |                 0.11905 |              0.00480 |              0.01680 |             -2.58384 |                    1.98810 |                 0.00080 |                 0.00700 |                 3.16871 |
|       55.00000 | global_shuffle |       18.00000 |     0.00020 |     0.00117 |     5.87333 |        5.00000 |     0.16837 |     0.21766 |     1.27833 |                 11.00000 |               0.00640 |               0.02227 |              -2.47777 |                 0.11828 |              0.00640 |              0.02227 |             -2.47777 |                    2.07527 |                 0.00020 |                 0.00117 |                 4.18209 |
|       55.00000 | ring_shuffle   |       18.00000 |     0.00160 |     0.00933 |     3.53807 |        5.00000 |     0.19016 |     0.26623 |     1.17946 |                 11.00000 |               0.00440 |               0.01680 |              -2.70652 |                 0.11828 |              0.00440 |              0.01680 |             -2.70652 |                    2.07527 |                 0.00020 |                 0.00700 |                 3.96790 |
|       60.00000 | global_shuffle |       18.00000 |     0.00020 |     0.00117 |     5.36188 |        5.00000 |     0.21296 |     0.24044 |     1.06689 |                 14.00000 |               0.01460 |               0.02689 |              -2.18270 |                 0.13592 |              0.01460 |              0.02689 |             -2.18270 |                    1.98058 |                 0.00020 |                 0.00117 |                 3.51335 |
|       60.00000 | ring_shuffle   |       18.00000 |     0.00160 |     0.00933 |     3.24941 |        5.00000 |     0.27694 |     0.33424 |     0.86098 |                 14.00000 |               0.01020 |               0.02549 |              -2.31287 |                 0.13592 |              0.01020 |              0.02549 |             -2.31287 |                    1.98058 |                 0.00040 |                 0.00700 |                 3.54866 |

## Interpretation guide

- A signal is robust if it remains low-p or low-q across neighbouring tolerances.
- The ring-shuffle null is stricter because it preserves radial layering.
- `pair_AE` surviving ring-shuffle across tolerances supports a real A-E contact rule.
- Same-symbol depletion and elevated class-difference support heterogeneous adjacency rather than same-radius clustering.
- This remains a construction-grammar test, not a decoding claim.

## Outputs

- `radius_contact_tolerance_sweep_summary.csv`
- `radius_contact_tolerance_sweep_compact.csv`
- `all_pair_tangent_gaps.csv`
- `circles_contact_sweep_annotated.csv`
- `contact_matrices/`
- `null_global_shuffle_tol_*.csv`
- `null_ring_shuffle_tol_*.csv`
- `observed_metric_sweep.png`
- `p_sweep_pair_AE.png`
- `p_sweep_pair_CE.png`
- `p_sweep_same_symbol_edges.png`
- `p_sweep_same_symbol_rate.png`
- `p_sweep_mean_abs_class_diff.png`
