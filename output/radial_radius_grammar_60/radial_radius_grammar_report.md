# CCAT Radial Radius-Grammar Null Test

Input: `circles_drag_60.csv`

Total circles: **60**

Outer boundary excluded for interior test: **17**

Interior circles: **43**

Rings: **5**

Radius classes: **5**

Permutation trials: **10000**

## Radius vocabulary

| symbol   |   radius_class |   count |   mean_radius |   min_radius |   max_radius |
|:---------|---------------:|--------:|--------------:|-------------:|-------------:|
| A        |              1 |      15 |        25.626 |       21.187 |       29.267 |
| B        |              2 |      10 |        34.599 |       31.569 |       38.982 |
| C        |              3 |       8 |        44.915 |       41.638 |       48.236 |
| D        |              4 |      20 |        52.300 |       49.542 |       56.420 |
| E        |              5 |       7 |        76.802 |       68.667 |       86.096 |

## All 60 circles: ring x radius-symbol matrix

|    |   A |   B |   C |   D |   E |
|:---|----:|----:|----:|----:|----:|
| R1 |   4 |   3 |   0 |   0 |   0 |
| R2 |   6 |   1 |   1 |   0 |   3 |
| R3 |   0 |   1 |   2 |   6 |   4 |
| R4 |   5 |   5 |   1 |   1 |   0 |
| R5 |   0 |   0 |   4 |  13 |   0 |

## Interior 43 circles: ring x radius-symbol matrix

|    |   A |   B |   C |   D |   E |
|:---|----:|----:|----:|----:|----:|
| R1 |   4 |   3 |   0 |   0 |   0 |
| R2 |   6 |   1 |   1 |   0 |   3 |
| R3 |   0 |   1 |   2 |   6 |   4 |
| R4 |   5 |   5 |   1 |   1 |   0 |
| R5 |   0 |   0 |   0 |   0 |   0 |

## Outer 17 circles: ring x radius-symbol matrix

|    |   A |   B |   C |   D |   E |
|:---|----:|----:|----:|----:|----:|
| R1 |   0 |   0 |   0 |   0 |   0 |
| R2 |   0 |   0 |   0 |   0 |   0 |
| R3 |   0 |   0 |   0 |   0 |   0 |
| R4 |   0 |   0 |   0 |   0 |   0 |
| R5 |   0 |   0 |   4 |  13 |   0 |

## All 60 circles: null summary

| metric                     |     real |   null_mean |   null_std |       z |   p_empirical | direction   |
|:---------------------------|---------:|------------:|-----------:|--------:|--------------:|:------------|
| cramers_v_ring_symbol      |  0.49331 |     0.25719 |    0.04223 | 5.59158 |       0.00010 | high        |
| chi_square_ring_symbol     | 58.40537 |    16.30291 |    5.33803 | 7.88727 |       0.00010 | high        |
| mi_ring_symbol_bits        |  0.86730 |     0.22884 |    0.07387 | 8.64335 |       0.00010 | high        |
| adjusted_ring_purity       |  0.35000 |     0.08161 |    0.04466 | 6.00935 |       0.00010 | high        |
| eta_squared_radius_by_ring |  0.34745 |     0.06737 |    0.04570 | 6.12924 |       0.00020 | high        |
| spearman_rho_radius_vs_rho |  0.34727 |     0.00138 |    0.13021 | 2.65646 |       0.00700 | two-sided   |

## Interior 43 circles: null summary

| metric                     |     real |   null_mean |   null_std |       z |   p_empirical | direction   |
|:---------------------------|---------:|------------:|-----------:|--------:|--------------:|:------------|
| mi_ring_symbol_bits        |  0.63074 |     0.24470 |    0.08981 | 4.29847 |       0.00050 | high        |
| cramers_v_ring_symbol      |  0.41347 |     0.26287 |    0.04944 | 3.04616 |       0.00320 | high        |
| chi_square_ring_symbol     | 29.40511 |    12.30537 |    4.59149 | 3.72423 |       0.00320 | high        |
| eta_squared_radius_by_ring |  0.30439 |     0.07285 |    0.05683 | 4.07420 |       0.00440 | high        |
| adjusted_ring_purity       |  0.21429 |     0.07266 |    0.05186 | 2.73092 |       0.01850 | high        |
| spearman_rho_radius_vs_rho |  0.09540 |     0.00009 |    0.15641 | 0.60938 |       0.54335 | two-sided   |

## Main interpretation

The permutation null preserves the number of A-E circles and shuffles them across the fixed radial positions. Low p-values indicate that radius classes are unusually concentrated by ring.

- All-circle Cramer's V p-value: **0.00010**
- Interior-only Cramer's V p-value: **0.00320**
- All-circle mutual-information p-value: **0.00010**
- Interior-only mutual-information p-value: **0.00050**
- All-circle eta-squared p-value: **0.00020**
- Interior-only eta-squared p-value: **0.00440**

A strong all-circle result but weak interior-only result means the radial grammar is mostly driven by the outer shell. A strong interior-only result means the inner body itself has a radial radius-class grammar.

## Ring sequences

- All 60: `ABABAAB|AAECAAEAAEB|ECDDCEDDBEDDE|BAABCADBABBA|CDDDDDDDDDDDDDCCC`
- Interior 43: `ABABAAB|AAECAAEAAEB|ECDDCEDDBEDDE|BAABCADBABBA`
- Outer 17: `CDDDDDDDDDDDDDCCC`

## Outputs

- `radial_radius_grammar_summary.csv`
- `circles_radial_radius_annotated.csv`
- `all_60/`
- `interior_43/`
- `outer_17/`
- each folder contains matrices, annotated circles, null summaries, histograms, and plots
