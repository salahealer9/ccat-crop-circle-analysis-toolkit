# Result 001 — Zeals Knoll 2026 outer-boundary geometry

## Dataset

Formation: Zeals Knoll crop circle, reported 5 July 2026  
Digitized geometry: `data/circles_drag_60.csv`  
Number of digitized circles: 60

## Main result

The external boundary contains 17 circles. Their centres lie close to a common fitted circle and approximate a regular 17-cycle.

Outer-boundary clockwise radius-class sequence:

```text
CDDDDDDDDDDDDDCCC
````

Equivalent structure:

```text
C · D^13 · C^3
```

## Boundary geometry

* Outer-band circle count: 17
* Ideal regular-17 angular gap: 21.176°
* Observed angular gap standard deviation: 2.940°
* Best-fit regular-17 angular RMSE: 4.464°
* Best-fit regular-17 max angular residual: 8.994°
* Fitted outer-centre circle radius: 535.826 px
* Radial residual RMSE: 4.397 px
* Normalized radial RMSE: 0.0082

## Null tests

Focused null tests from `outer_boundary_geometry_test.py`:

| test                           |     result |
| ------------------------------ | ---------: |
| uniform angle gap std          | p ≈ 0.0001 |
| uniform angle polygon RMSE     | p ≈ 0.0001 |
| symbol permutation longest run | p ≈ 0.0071 |
| symbol permutation compression | p ≈ 0.0131 |

## Interpretation

This supports a construction-grammar statement: the crop circle has a near-regular 17-circle outer boundary with a non-random radius-class sequence dominated by a 13-circle same-class run.

This is not evidence of ASCII/binary decoding. The current evidence favours geometric construction structure rather than textual encoding.