# CCAT Visual-vs-Metric Classification Comparison

Geometry input: `circles_drag_60.csv`

Visual annotation input: `visual_classes.csv`

Geometry circles: **60**

Annotated circles matched: **60**

Unannotated/missing circles: **0**

Metric radius classes requested: **5**

## Metric radius classes

| metric_class   |   radius_class |   count |   mean_radius |   min_radius |   max_radius |
|:---------------|---------------:|--------:|--------------:|-------------:|-------------:|
| A              |              1 |      15 |        25.626 |       21.187 |       29.267 |
| B              |              2 |      10 |        34.599 |       31.569 |       38.982 |
| C              |              3 |       8 |        44.915 |       41.638 |       48.236 |
| D              |              4 |      20 |        52.300 |       49.542 |       56.420 |
| E              |              5 |       7 |        76.802 |       68.667 |       86.096 |

## Visual class summary

| visual_class   |   count |   mean_radius |   min_radius |   max_radius |   std_radius | metric_classes   |
|:---------------|--------:|--------------:|-------------:|-------------:|-------------:|:-----------------|
| yellow         |      23 |        51.680 |       46.850 |       56.420 |        2.344 | CD               |
| brown          |       7 |        25.024 |       23.138 |       28.192 |        1.559 | A                |
| green          |       6 |        42.611 |       38.982 |       46.320 |        2.648 | BC               |
| black          |       5 |        28.532 |       27.301 |       29.267 |        0.752 | A                |
| purple         |       5 |        35.456 |       34.558 |       36.131 |        0.825 | B                |
| blue           |       4 |        70.841 |       68.667 |       73.308 |        2.171 | E                |
| white          |       4 |        32.433 |       31.569 |       32.722 |        0.576 | B                |
| pink           |       3 |        22.188 |       21.187 |       22.688 |        0.867 | A                |
| red            |       3 |        84.751 |       82.805 |       86.096 |        1.726 | E                |

## Confusion matrix: visual class × metric radius class

| visual_class   |   A |   B |   C |   D |   E |
|:---------------|----:|----:|----:|----:|----:|
| black          |   5 |   0 |   0 |   0 |   0 |
| blue           |   0 |   0 |   0 |   0 |   4 |
| brown          |   7 |   0 |   0 |   0 |   0 |
| green          |   0 |   1 |   5 |   0 |   0 |
| pink           |   3 |   0 |   0 |   0 |   0 |
| purple         |   0 |   5 |   0 |   0 |   0 |
| red            |   0 |   0 |   0 |   0 |   3 |
| white          |   0 |   4 |   0 |   0 |   0 |
| yellow         |   0 |   0 |   3 |  20 |   0 |

## Row-normalized confusion matrix

| visual_class   |     A |     B |     C |     D |     E |
|:---------------|------:|------:|------:|------:|------:|
| black          | 1.000 | 0.000 | 0.000 | 0.000 | 0.000 |
| blue           | 0.000 | 0.000 | 0.000 | 0.000 | 1.000 |
| brown          | 1.000 | 0.000 | 0.000 | 0.000 | 0.000 |
| green          | 0.000 | 0.167 | 0.833 | 0.000 | 0.000 |
| pink           | 1.000 | 0.000 | 0.000 | 0.000 | 0.000 |
| purple         | 0.000 | 1.000 | 0.000 | 0.000 | 0.000 |
| red            | 0.000 | 0.000 | 0.000 | 0.000 | 1.000 |
| white          | 0.000 | 1.000 | 0.000 | 0.000 | 0.000 |
| yellow         | 0.000 | 0.000 | 0.130 | 0.870 | 0.000 |

## Visual class purity

| visual_class   |   count | dominant_metric_class   |   dominant_count |   purity |
|:---------------|--------:|:------------------------|-----------------:|---------:|
| brown          |       7 | A                       |                7 |    1.000 |
| black          |       5 | A                       |                5 |    1.000 |
| purple         |       5 | B                       |                5 |    1.000 |
| blue           |       4 | E                       |                4 |    1.000 |
| white          |       4 | B                       |                4 |    1.000 |
| pink           |       3 | A                       |                3 |    1.000 |
| red            |       3 | E                       |                3 |    1.000 |
| yellow         |      23 | D                       |               20 |    0.870 |
| green          |       6 | C                       |                5 |    0.833 |

## Association strength

Cramer's V between visual class and metric radius class: **0.916**

Interpretation: Cramer's V near 0 means the visual classes and metric radius classes are mostly independent. Values closer to 1 mean the visual grouping strongly tracks measured radius class.

## Interpretation guide

- If each visual class maps mostly to one metric class, the visual grouping is largely a radius classification.
- If each visual class spans several metric classes, the visual grouping is probably capturing another layer: position, boundary role, local density, or perceived function.
- This comparison does not decide which classification is better; it separates metric geometry from perceptual/functional annotation.

## Outputs

- `visual_metric_merged.csv`
- `confusion_matrix_counts.csv`
- `confusion_matrix_row_fraction.csv`
- `visual_class_summary.csv`
- `radius_class_summary.csv`
- `visual_class_purity.csv`
- `confusion_heatmap.png`
- `radius_by_visual_class.png`
- `visual_overlay.png`
- `metric_overlay.png`
