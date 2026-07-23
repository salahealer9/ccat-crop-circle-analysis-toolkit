# CCAT Pleiades Star-Map Test

## Status

Controlled hypothesis test implementation. This report is not a decoding claim.

## Inputs

- Circles: `data/circles_drag_60.csv`
- Star catalogue: `data/pleiades_catalog.csv`
- Circle subsets: `E, A_E, rings_2_3, ABE_motif_nodes_45, no_outer, all`
- Null trials per subset: `1000`
- Reflection allowed: `True`

## Method

For each predefined subset, the same number of brightest catalogue stars is projected to a local tangent plane and fitted to circle centres using translation, rotation, and uniform scale. Correspondence is assigned by Hungarian matching inside an ICP-style loop.

## Null models

- randomized star angular structure preserving star radial compactness;
- randomized circle angles preserving circle radial distribution;
- random catalogue subsets when enough stars are available;
- shuffled radius classes for the brightness-radius correspondence.

## Summary

| subset_rule        | status   |   n_circles |   n_stars |     rms | reflection_used   |   p_star_cloud_low |   p_circle_angle_low |   p_catalog_subset_low |   brightness_radius_spearman |   brightness_radius_spearman_nominal_p |   p_radius_corr_high_vs_shuffle |   null_star_cloud_mean |   null_circle_angle_mean |   null_catalog_subset_mean |
|:-------------------|:---------|------------:|----------:|--------:|:------------------|-------------------:|---------------------:|-----------------------:|-----------------------------:|---------------------------------------:|--------------------------------:|-----------------------:|-------------------------:|---------------------------:|
| E                  | ok       |           7 |         7 | 0.44350 | False             |            0.70729 |              0.62438 |                0.52747 |                    nan       |                              nan       |                       nan       |                0.40530 |                  0.42067 |                    0.43997 |
| A_E                | ok       |          22 |        22 | 0.36646 | True              |            0.69431 |              0.57443 |                0.62438 |                      0.09999 |                                0.65798 |                         0.34266 |                0.35246 |                  0.36100 |                    0.35925 |
| rings_2_3          | ok       |          24 |        24 | 0.35929 | True              |            0.47652 |              0.23377 |                0.43656 |                      0.00851 |                                0.96853 |                         0.48851 |                0.36330 |                  0.37449 |                    0.36576 |
| ABE_motif_nodes_45 | ok       |          18 |        18 | 0.33165 | True              |            0.19281 |              0.09091 |                0.17882 |                     -0.29693 |                                0.23149 |                         0.89810 |                0.35761 |                  0.37373 |                    0.36229 |
| no_outer           | ok       |          43 |        43 | 0.36681 | False             |            0.48052 |              0.13087 |                0.99401 |                     -0.12471 |                                0.42556 |                         0.80120 |                0.36887 |                  0.38096 |                    0.29189 |
| all                | ok       |          60 |        60 | 0.34603 | True              |            0.84715 |              0.40559 |                0.99301 |                      0.13548 |                                0.30201 |                         0.16484 |                0.33054 |                  0.34782 |                    0.27378 |

## Interpretation guide

A strong candidate should show both unusually low geometric RMS against nulls and positive brightness-radius correspondence against shuffled radius classes. A visual resemblance alone is not sufficient.
