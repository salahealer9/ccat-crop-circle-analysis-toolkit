# CCAT Radius Contact / Adjacency Grammar Null Test

Input: `circles_drag_60.csv`

Circles: **60**

Contact tolerance: **abs(tangent_gap) <= 45.000 px**

Permutation trials per null model: **10000**

## Radius vocabulary

| symbol   |   radius_class |   count |   mean_radius |   min_radius |   max_radius |
|:---------|---------------:|--------:|--------------:|-------------:|-------------:|
| A        |              1 |      15 |        25.626 |       21.187 |       29.267 |
| B        |              2 |      10 |        34.599 |       31.569 |       38.982 |
| C        |              3 |       8 |        44.915 |       41.638 |       48.236 |
| D        |              4 |      20 |        52.300 |       49.542 |       56.420 |
| E        |              5 |       7 |        76.802 |       68.667 |       86.096 |

## Ring summary

|   ring |   count | symbols   |
|-------:|--------:|:----------|
|      1 |       7 | AB        |
|      2 |      11 | ABCE      |
|      3 |      13 | BCDE      |
|      4 |      12 | ABCD      |
|      5 |      17 | CD        |

## Contact graph statistics

|   nodes |   edges |   mean_degree |   median_degree |   max_degree |   isolated_nodes |   components |   largest_component |   edge_density |
|--------:|--------:|--------------:|----------------:|-------------:|-----------------:|-------------:|--------------------:|---------------:|
| 60.0000 | 66.0000 |        2.2000 |          2.0000 |       5.0000 |           7.0000 |      10.0000 |             47.0000 |         0.0373 |

## Observed contact-pair counts

| pair_symbol   |   count |
|:--------------|--------:|
| AA            |       4 |
| AB            |       8 |
| AC            |       3 |
| AD            |      10 |
| AE            |      12 |
| BB            |       1 |
| BC            |       2 |
| BD            |       8 |
| BE            |       5 |
| CC            |       0 |
| CD            |       5 |
| CE            |       5 |
| DD            |       2 |
| DE            |       1 |
| EE            |       0 |

## Observed contact matrix

|    |   A |   B |   C |   D |   E |
|:---|----:|----:|----:|----:|----:|
| A  |   4 |   8 |   3 |  10 |  12 |
| B  |   8 |   1 |   2 |   8 |   5 |
| C  |   3 |   2 |   0 |   5 |   5 |
| D  |  10 |   8 |   5 |   2 |   1 |
| E  |  12 |   5 |   5 |   1 |   0 |

## Contact-pair counts by zone

| pair_symbol   |   interior_interior |   interior_outer |   outer_outer |
|:--------------|--------------------:|-----------------:|--------------:|
| AA            |                   4 |                0 |             0 |
| AB            |                   8 |                0 |             0 |
| AC            |                   1 |                2 |             0 |
| AD            |                   4 |                6 |             0 |
| AE            |                  12 |                0 |             0 |
| BB            |                   1 |                0 |             0 |
| BC            |                   1 |                1 |             0 |
| BD            |                   4 |                4 |             0 |
| BE            |                   5 |                0 |             0 |
| CC            |                   0 |                0 |             0 |
| CD            |                   3 |                2 |             0 |
| CE            |                   5 |                0 |             0 |
| DD            |                   1 |                1 |             0 |
| DE            |                   1 |                0 |             0 |
| EE            |                   0 |                0 |             0 |

## Global-shuffle null summary

This null shuffles A-E labels globally over the fixed contact graph.

| metric              |     real |   null_mean |   null_std |        z |   p_empirical | direction   |
|:--------------------|---------:|------------:|-----------:|---------:|--------------:|:------------|
| pair_AE             | 12.00000 |     3.91680 |    1.85317 |  4.36183 |       0.00020 | two-sided   |
| pair_DD             |  2.00000 |     7.04450 |    2.33903 | -2.15666 |       0.03060 | two-sided   |
| pair_DE             |  1.00000 |     5.25410 |    2.08882 | -2.03660 |       0.05259 | two-sided   |
| pair_CE             |  5.00000 |     2.08580 |    1.37223 |  2.12369 |       0.05329 | two-sided   |
| pair_BE             |  5.00000 |     2.60630 |    1.51424 |  1.58079 |       0.17078 | two-sided   |
| pair_AB             |  8.00000 |     5.61670 |    2.14813 |  1.10948 |       0.34817 | two-sided   |
| pair_CC             |  0.00000 |     1.03860 |    0.96954 | -1.07123 |       0.40596 | two-sided   |
| pair_EE             |  0.00000 |     0.78310 |    0.84707 | -0.92448 |       0.60884 | two-sided   |
| pair_AC             |  3.00000 |     4.48150 |    1.96795 | -0.75281 |       0.61724 | two-sided   |
| pair_BB             |  1.00000 |     1.69100 |    1.24373 | -0.55559 |       0.71033 | two-sided   |
| pair_AD             | 10.00000 |    11.20460 |    2.93898 | -0.40987 |       0.74083 | two-sided   |
| pair_BC             |  2.00000 |     2.95860 |    1.61838 | -0.59232 |       0.76772 | two-sided   |
| pair_CD             |  5.00000 |     5.96790 |    2.20893 | -0.43818 |       0.82582 | two-sided   |
| pair_BD             |  8.00000 |     7.43090 |    2.43233 |  0.23397 |       0.83882 | two-sided   |
| same_symbol_edges   |  7.00000 |    14.47680 |    3.26342 | -2.29109 |       0.99610 | high        |
| same_symbol_rate    |  0.10606 |     0.21935 |    0.04945 | -2.29109 |       0.99610 | high        |
| mean_abs_class_diff |  2.13636 |     1.58930 |    0.14528 |  3.76568 |       1.00000 | low         |
| pair_AA             |  4.00000 |     3.91960 |    1.80673 |  0.04450 |       1.00000 | two-sided   |
| same_ring_rate      |  0.28788 |     0.28788 |    0.00000 | -0.00006 |       1.00000 | two-sided   |

## Ring-shuffle null summary

This stricter null shuffles A-E labels within each radial ring. Signals that survive here are not merely caused by radial layering.

| metric              |     real |   null_mean |   null_std |        z |   p_empirical | direction   |
|:--------------------|---------:|------------:|-----------:|---------:|--------------:|:------------|
| pair_AE             | 12.00000 |     6.78510 |    2.11324 |  2.46773 |       0.01710 | two-sided   |
| pair_CE             |  5.00000 |     2.17830 |    1.28214 |  2.20078 |       0.04540 | two-sided   |
| pair_DE             |  1.00000 |     3.89680 |    1.66332 | -1.74158 |       0.12779 | two-sided   |
| pair_EE             |  0.00000 |     1.67550 |    1.08394 | -1.54576 |       0.18058 | two-sided   |
| pair_AA             |  4.00000 |     5.95570 |    1.79328 | -1.09057 |       0.40776 | two-sided   |
| pair_DD             |  2.00000 |     3.16420 |    1.44819 | -0.80390 |       0.49435 | two-sided   |
| pair_CD             |  5.00000 |     3.60470 |    1.57203 |  0.88758 |       0.52905 | two-sided   |
| pair_BE             |  5.00000 |     3.90380 |    1.61530 |  0.67863 |       0.53835 | two-sided   |
| pair_BC             |  2.00000 |     3.27920 |    1.57159 | -0.81395 |       0.54095 | two-sided   |
| pair_AB             |  8.00000 |     6.92390 |    1.84072 |  0.58461 |       0.58274 | two-sided   |
| pair_AC             |  3.00000 |     4.32990 |    1.81736 | -0.73178 |       0.59374 | two-sided   |
| pair_CC             |  0.00000 |     0.72470 |    0.78509 | -0.92307 |       0.59624 | two-sided   |
| pair_BB             |  1.00000 |     1.57570 |    1.13455 | -0.50743 |       0.71413 | two-sided   |
| same_symbol_edges   |  7.00000 |    13.09580 |    2.79503 | -2.18094 |       0.99500 | high        |
| same_symbol_rate    |  0.10606 |     0.19842 |    0.04235 | -2.18094 |       0.99500 | high        |
| mean_abs_class_diff |  2.13636 |     1.74599 |    0.12492 |  3.12488 |       0.99980 | low         |
| pair_AD             | 10.00000 |     9.65780 |    2.28071 |  0.15004 |       1.00000 | two-sided   |
| pair_BD             |  8.00000 |     8.34470 |    2.03507 | -0.16938 |       1.00000 | two-sided   |
| same_ring_rate      |  0.28788 |     0.28788 |    0.00000 | -0.00006 |       1.00000 | two-sided   |

## Top centred motifs

| centered_motif   |   count |
|:-----------------|--------:|
| B-A-E            |      10 |
| A-E-B            |      10 |
| A-E-A            |       8 |
| A-A-E            |       7 |
| A-A-B            |       6 |
| D-B-E            |       6 |
| D-A-D            |       6 |
| A-B-A            |       6 |
| A-D-C            |       5 |
| D-C-E            |       5 |
| A-E-D            |       3 |
| E-A-E            |       3 |
| A-D-D            |       3 |
| B-E-C            |       3 |
| C-E-C            |       3 |
| C-B-D            |       3 |
| C-A-D            |       3 |
| A-B-B            |       3 |
| B-A-B            |       2 |
| A-D-A            |       2 |
| D-C-D            |       2 |
| D-B-D            |       2 |
| A-E-C            |       2 |
| A-C-D            |       2 |
| B-C-D            |       2 |

## Interpretation guide

- Strong global-shuffle but weak ring-shuffle results mean the contact pattern is mostly explained by radial layering.
- Strong ring-shuffle results mean there is adjacency grammar beyond radial layering.
- D-D and C-D edges are relevant for the outer boundary chain.
- A/B/E neighbourhoods are relevant for the interior construction grammar.
- This is a graph/construction-grammar test, not a decoding claim.

## Outputs

- `circles_contact_annotated.csv`
- `all_pair_tangent_gaps.csv`
- `contacts_annotated.csv`
- `contact_graph_stats.csv`
- `real_contact_metrics.csv`
- `contact_pair_counts.csv`
- `contact_pair_matrix.csv`
- `contact_pair_counts_by_zone.csv`
- `neighbourhood_signatures.csv`
- `centered_motif_counts.csv`
- `null_global_shuffle_summary.csv`
- `null_ring_shuffle_summary.csv`
- `contact_pair_matrix.png`
- `tangent_gap_histogram.png`
