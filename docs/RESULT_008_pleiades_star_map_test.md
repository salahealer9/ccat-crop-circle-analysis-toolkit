# Result 008 — Pleiades star-map hypothesis test

## Status

Negative controlled hypothesis test.

This result does not support the Pleiades star-map hypothesis under the v0.5.0 decoding protocol.

## Dataset

Formation: Zeals Knoll crop circle, reported 5 July 2026  
Circle geometry: `data/circles_drag_60.csv`  
Star catalogue: `data/pleiades_catalog.csv`  
Catalogue source: Gaia DR3 cone query around M45 / Pleiades  
Brightness proxy: Gaia DR3 `phot_g_mean_mag`  
Catalogue size: 200 brightest sources within 1.5 degrees of the adopted M45 centre  

## Tested circle subsets

```text
E
A_E
rings_2_3
ABE_motif_nodes_45
no_outer
all
````

## Transformations

The point-map fit used:

```text
translation
rotation
uniform scale
```

Reflection was tested separately.

No non-uniform stretching, warping, or manual point adjustment was allowed.

## Null models

Each subset was compared against:

```text
randomized star angular structure preserving star radial compactness
randomized circle angles preserving circle radial distribution
random catalogue subsets where applicable
shuffled circle radius classes for brightness-radius correspondence
```

Each run used 1000 null trials per subset.

## No-reflection result

| Subset             |  N |      RMS | p star-cloud | p circle-angle | p catalogue-subset | brightness/radius rho | p radius-corr |
| ------------------ | -: | -------: | -----------: | -------------: | -----------------: | --------------------: | ------------: |
| E                  |  7 | 0.443495 |     0.636364 |       0.470529 |           0.461538 |                   NaN |           NaN |
| A_E                | 22 | 0.369596 |     0.643357 |       0.374625 |           0.562438 |              0.176897 |      0.213786 |
| rings_2_3          | 24 | 0.373530 |     0.616384 |       0.310689 |           0.545455 |              0.078351 |      0.363636 |
| ABE_motif_nodes_45 | 18 | 0.356855 |     0.340659 |       0.152847 |           0.253746 |             -0.069540 |      0.617383 |
| no_outer           | 43 | 0.366809 |     0.414585 |       0.073926 |           0.991009 |             -0.124712 |      0.801199 |
| all                | 60 | 0.347151 |     0.830170 |       0.295704 |           0.989011 |              0.070967 |      0.293706 |

## Reflection-allowed result

| Subset             |  N |      RMS | p star-cloud | p circle-angle | p catalogue-subset | brightness/radius rho | p radius-corr |
| ------------------ | -: | -------: | -----------: | -------------: | -----------------: | --------------------: | ------------: |
| E                  |  7 | 0.443495 |     0.707293 |       0.624376 |           0.527473 |                   NaN |           NaN |
| A_E                | 22 | 0.366459 |     0.694306 |       0.574426 |           0.624376 |              0.099985 |      0.342657 |
| rings_2_3          | 24 | 0.359286 |     0.476523 |       0.233766 |           0.436563 |              0.008507 |      0.488511 |
| ABE_motif_nodes_45 | 18 | 0.331651 |     0.192807 |       0.090909 |           0.178821 |             -0.296926 |      0.898102 |
| no_outer           | 43 | 0.366809 |     0.480519 |       0.130869 |           0.994006 |             -0.124712 |      0.801199 |
| all                | 60 | 0.346029 |     0.847153 |       0.405594 |           0.993007 |              0.135483 |      0.164835 |

## Interpretation

The Pleiades hypothesis is not supported by this controlled test.

The E-class subset is the natural Seven Sisters test, but it does not outperform the null models.

The ABE motif subset gives the lowest reflected RMS, but the result is not statistically strong and the brightness-radius correspondence is negative.

The large subsets fail especially strongly against the random catalogue-subset null, meaning that random Gaia subsets often fit as well or better.

## Conclusion

Under the predefined decoding protocol, the Pleiades/star-map hypothesis remains an interesting visual prompt but is not confirmed.

This is a useful negative result because it demonstrates that CCAT can test symbolic hypotheses without forcing an interpretation.

## Status

Freeze-worthy negative result for v0.5.1.
