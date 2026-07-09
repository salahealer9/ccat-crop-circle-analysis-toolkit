# CCAT Phase-Optimized Sector Null Test

Input: `circles_drag_60.csv`

Total circles: **60**

Outer boundary excluded: **17**

Interior circles tested: **43**

Candidate sector counts: **5, 6, 7, 8, 9, 10, 11, 12, 13, 17, 19, 20**

Alignment tolerance: **±5.000°**

Trials per sector count: **2000**

Phase steps per optimization: **360**

Objective: **nearest_mean_deg** (low is better)

## Main result

This test optimizes the angular phase for the real data and for every null trial. Therefore the p-values account for the look-elsewhere effect from phase searching.

Best candidate by p-value: **C9**

- Real objective value: **3.9361**
- Null mean: **4.4332**
- z-score: **-1.8373**
- empirical p-value: **0.0450**

## Sector-count comparison

|   n | objective        | direction   |   real_objective_value |   real_best_phase_deg |   real_spoke_count |   real_gap_count |   real_either_count |   real_spoke_mean_abs_deg |   real_gap_mean_abs_deg |   real_nearest_mean_deg |   null_mean |   null_std |       z |   p_empirical |   trials |   phase_steps |
|----:|:-----------------|:------------|-----------------------:|----------------------:|-------------------:|-----------------:|--------------------:|--------------------------:|------------------------:|------------------------:|------------:|-----------:|--------:|--------------:|---------:|--------------:|
|   9 | nearest_mean_deg | low         |                 3.9361 |               10.8889 |                 13 |               12 |                  25 |                    9.7629 |                 10.2371 |                  3.9361 |      4.4332 |     0.2706 | -1.8373 |        0.0450 |     2000 |           360 |
|  11 | nearest_mean_deg | low         |                 3.5329 |                8.5455 |                 17 |               15 |                  32 |                    7.9378 |                  8.4258 |                  3.5329 |      3.6101 |     0.2237 | -0.3450 |        0.3378 |     2000 |           360 |
|  20 | nearest_mean_deg | low         |                 1.9619 |                5.5500 |                 21 |               22 |                  43 |                    4.7890 |                  4.2110 |                  1.9619 |      1.9866 |     0.1274 | -0.1937 |        0.3878 |     2000 |           360 |
|   6 | nearest_mean_deg | low         |                 6.5688 |                8.8333 |                  9 |                8 |                  17 |                   14.7673 |                 15.2327 |                  6.5688 |      6.6332 |     0.4242 | -0.1519 |        0.3928 |     2000 |           360 |
|   5 | nearest_mean_deg | low         |                 7.8833 |               10.6000 |                  9 |                7 |                  16 |                   17.2885 |                 18.7115 |                  7.8833 |      7.9510 |     0.5052 | -0.1340 |        0.3978 |     2000 |           360 |
|   8 | nearest_mean_deg | low         |                 5.0033 |                8.0000 |                 11 |               11 |                  22 |                   11.3941 |                 11.1059 |                  5.0033 |      4.9651 |     0.3114 |  0.1228 |        0.5022 |     2000 |           360 |
|  13 | nearest_mean_deg | low         |                 3.1283 |               22.6154 |                 19 |               14 |                  33 |                    6.5544 |                  7.2917 |                  3.1283 |      3.0516 |     0.1917 |  0.4003 |        0.6007 |     2000 |           360 |
|   7 | nearest_mean_deg | low         |                 5.8131 |               50.5714 |                 10 |                7 |                  17 |                   12.0624 |                 13.6519 |                  5.8131 |      5.6761 |     0.3608 |  0.3799 |        0.6062 |     2000 |           360 |
|  17 | nearest_mean_deg | low         |                 2.4123 |                7.6471 |                 13 |               28 |                  41 |                    6.2658 |                  4.3224 |                  2.4123 |      2.3430 |     0.1472 |  0.4715 |        0.6447 |     2000 |           360 |
|  10 | nearest_mean_deg | low         |                 4.2052 |               32.3000 |                  9 |               14 |                  23 |                    9.7681 |                  8.2319 |                  4.2052 |      3.9839 |     0.2496 |  0.8866 |        0.7921 |     2000 |           360 |
|  12 | nearest_mean_deg | low         |                 3.5138 |               25.8333 |                 11 |               17 |                  28 |                    8.2662 |                  6.7338 |                  3.5138 |      3.3093 |     0.2110 |  0.9692 |        0.8246 |     2000 |           360 |
|  19 | nearest_mean_deg | low         |                 2.2438 |                7.4737 |                 21 |               24 |                  43 |                    5.2644 |                  4.2093 |                  2.2438 |      2.0911 |     0.1328 |  1.1503 |        0.8851 |     2000 |           360 |

## Interpretation guide

- A low p-value means that the interior angular layout fits that sector count better than phase-optimized random layouts.
- If no p-value is low after phase optimization, then apparent angular fits are likely descriptive rather than constructional.
- This test does not use radius symbols; it only tests angular scaffold geometry.
- A positive result here would justify a later symbol-aware version.

## Outputs

- `phase_optimized_sector_results.csv`
- `phase_optimized_sector_summary.png`
- `circles_phase_null_annotated.csv`
- `interior_phase_null_circles.csv`
- `null_trials_n*.csv`
- `null_hist_n*_<objective>.png`
