# Result 003 — Radial radius-class grammar

## Dataset

Formation: Zeals Knoll crop circle, reported 5 July 2026  
Geometry: `data/circles_drag_60.csv`  
Circles: 60  
Radius classes: 5 metric classes A–E  
Radial rings: 5  
Outer boundary excluded for interior test: 17 circles  
Interior circles tested: 43

## Main result

Radius classes A–E are significantly structured by radial ring.

The result is significant for all 60 circles and remains significant after excluding the 17-circle outer boundary.

## All-circle result

| Metric | p-value |
|---|---:|
| Cramer's V ring-symbol | 0.00010 |
| Mutual information ring-symbol | 0.00010 |
| Eta-squared radius-by-ring | 0.00020 |

## Interior-only result

| Metric | p-value |
|---|---:|
| Cramer's V ring-symbol | 0.00320 |
| Mutual information ring-symbol | 0.00050 |
| Eta-squared radius-by-ring | 0.00440 |

## Interpretation

The radial radius-class grammar is not driven only by the outer boundary.  
The inner 43 circles retain significant ring/radius organization.

However, the interior Spearman correlation between radius and radial distance is not significant. This means the structure is not a simple monotonic increase of size with distance from the centre. It is better described as categorical radial layering.

## Ring sequences

All 60:

```text
ABABAAB|AAECAAEAAEB|ECDDCEDDBEDDE|BAABCADBABBA|CDDDDDDDDDDDDDCCC
````

Interior 43:

```text
ABABAAB|AAECAAEAAEB|ECDDCEDDBEDDE|BAABCADBABBA
```

Outer 17:

```text
CDDDDDDDDDDDDDCCC
```

## Status

This is a positive construction-grammar result, not a decoding claim.
