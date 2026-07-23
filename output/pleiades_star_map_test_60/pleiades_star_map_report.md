# CCAT Pleiades Star-Map Test

## Status

Controlled hypothesis test implementation. This report is not a decoding claim.

## Inputs

- Circles: `data/circles_drag_60.csv`
- Star catalogue: `data/pleiades_catalog.csv`
- Circle subsets: `E, A_E, rings_2_3, ABE_motif_nodes_45, no_outer, all`
- Null trials per subset: `1000`
- Reflection allowed: `False`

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
| E                  | ok       |           7 |         7 | 0.44350 | False             |            0.63636 |              0.47053 |                0.46154 |                    nan       |                              nan       |                       nan       |                0.41866 |                  0.44383 |                    0.45246 |
| A_E                | ok       |          22 |        22 | 0.36960 | False             |            0.64336 |              0.37463 |                0.56244 |                      0.17690 |                                0.43097 |                         0.21379 |                0.36086 |                  0.37742 |                    0.36718 |
| rings_2_3          | ok       |          24 |        24 | 0.37353 | False             |            0.61638 |              0.31069 |                0.54545 |                      0.07835 |                                0.71593 |                         0.36364 |                0.36826 |                  0.38362 |                    0.37012 |
| ABE_motif_nodes_45 | ok       |          18 |        18 | 0.35685 | False             |            0.34066 |              0.15285 |                0.25375 |                     -0.06954 |                                0.78394 |                         0.61738 |                0.36900 |                  0.38901 |                    0.37689 |
| no_outer           | ok       |          43 |        43 | 0.36681 | False             |            0.41459 |              0.07393 |                0.99101 |                     -0.12471 |                                0.42556 |                         0.80120 |                0.37162 |                  0.38699 |                    0.29599 |
| all                | ok       |          60 |        60 | 0.34715 | False             |            0.83017 |              0.29570 |                0.98901 |                      0.07097 |                                0.59001 |                         0.29371 |                0.33239 |                  0.35305 |                    0.27630 |

## Interpretation guide

A strong candidate should show both unusually low geometric RMS against nulls and positive brightness-radius correspondence against shuffled radius classes. A visual resemblance alone is not sufficient.
