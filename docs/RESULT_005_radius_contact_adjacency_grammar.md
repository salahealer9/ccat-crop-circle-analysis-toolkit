# Result 005 — Radius-class proximity adjacency grammar

## Dataset

Formation: Zeals Knoll crop circle, reported 5 July 2026  
Geometry: `data/circles_drag_60.csv`  
Circles: 60  
Radius classes: 5 metric classes A–E  
Default adjacency tolerance: `abs(tangent_gap) <= 45 px`

## Main result

The contact/proximity graph shows a heterogeneous radius-class adjacency grammar.

The strongest rule is an enrichment of A–E adjacency: small A circles occur disproportionately near large E circles.

This signal survives the stricter ring-shuffle null model, which preserves the radial ring structure. Therefore the A–E enrichment is not only a by-product of radial layering.

## Tolerance sensitivity

The A–E enrichment is stable across neighbouring tolerances.

| Tolerance px | A–E count | Ring-shuffle p | Ring-shuffle q |
|---:|---:|---:|---:|
| 45 | 12 | 0.01760 | 0.03849 |
| 50 | 14 | 0.00820 | 0.02391 |
| 55 | 18 | 0.00160 | 0.00933 |
| 60 | 18 | 0.00160 | 0.00933 |

The same-symbol contact rate is depleted across the same tolerance range, and the mean radius-class difference between adjacent circles is elevated. This supports heterogeneous adjacency rather than same-radius clustering.

## Localized A–E contacts at 45 px

All A–E contacts at the 45 px threshold are interior–interior edges.

```text
E8  – A21
E24 – A60
E1  – A26
E17 – A35
E24 – A37
E8  – A19
E24 – A46
E25 – A60
E17 – A21
E1  – A27
E1  – A19
E22 – A33
````

The tangent gaps are positive, approximately 31.8–44.2 px, so these should be interpreted as proximity-adjacency edges rather than exact tangencies.

## E-circle neighbourhoods

| E circle | Ring | Degree | Neighbour signature |
| -------: | ---: | -----: | ------------------- |
|        1 |    2 |      4 | AAAD                |
|       17 |    2 |      3 | AAB                 |
|       22 |    2 |      2 | AC                  |
|        8 |    3 |      3 | AAB                 |
|       23 |    3 |      4 | BCCC                |
|       24 |    3 |      5 | AAABB               |
|       25 |    3 |      2 | AC                  |

Most E circles function as A/B anchors. E23 is exceptional and acts as a B/C anchor.

## Interpretation

The formation is not organized by simple same-radius contact. Instead, the graph favours heterogeneous radius-class adjacency, especially smallest–largest A–E pairings.

This complements the v0.2.0 radial grammar result:

```text
v0.2.0: radius classes are structured by radial ring
v0.3.0: radius classes are also structured by local adjacency
```

## Status

This is a positive construction-grammar result, not a decoding claim.
