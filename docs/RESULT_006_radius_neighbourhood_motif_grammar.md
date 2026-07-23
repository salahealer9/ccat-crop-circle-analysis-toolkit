# Result 006 — Radius-neighbourhood motif grammar

## Dataset

Formation: Zeals Knoll crop circle, reported 5 July 2026  
Geometry: `data/circles_drag_60.csv`  
Circles: 60  
Radius classes: 5 metric classes A–E  
Neighbourhood tolerances tested: 45, 50, 55, 60 px  
Null trials per tolerance/model: 5000

## Motif definition

For every centre circle X, all unordered pairs of neighbouring circles are counted as centred motifs.

For example, if an E circle has neighbours A, A, A, B, B, it contributes:

```text
A-E-A
A-E-B
B-E-B
````

## Main result

The local proximity graph contains a robust A/B/E motif grammar.

The strongest repeated motifs are:

```text
B-A-E
A-E-B
```

These motifs survive the stricter ring-shuffle null model, which preserves the radial radius-class grammar. Therefore the motif signal is not only a by-product of radial layering.

## Ring-shuffle tolerance stability

### A-E-B

| Tolerance px | Real | Null mean |  p-value |  q-value |
| -----------: | ---: | --------: | -------: | -------: |
|           45 |   10 |    3.0086 | 0.003599 | 0.022795 |
|           50 |   16 |    4.0828 | 0.000400 | 0.007598 |
|           55 |   24 |    6.1080 | 0.000400 | 0.003799 |
|           60 |   25 |    6.7172 | 0.000200 | 0.003799 |

### B-A-E

| Tolerance px | Real | Null mean |  p-value |  q-value |
| -----------: | ---: | --------: | -------: | -------: |
|           45 |   10 |    2.5804 | 0.000400 | 0.007598 |
|           50 |   10 |    4.0008 | 0.014197 | 0.038535 |
|           55 |   14 |    5.1564 | 0.002000 | 0.007598 |
|           60 |   16 |    6.0014 | 0.002000 | 0.007598 |

## Secondary motif

A-E-A is suggestive at 45 px and corrected-significant from 50–60 px.

| Tolerance px | Real | Null mean |  p-value |  q-value |
| -----------: | ---: | --------: | -------: | -------: |
|           45 |    8 |    2.7182 | 0.039192 | 0.071840 |
|           50 |   11 |    3.6918 | 0.018396 | 0.043691 |
|           55 |   17 |    5.4794 | 0.007598 | 0.016041 |
|           60 |   17 |    5.8534 | 0.009998 | 0.024220 |

## E-anchor neighbourhoods at 45 px

| E circle | Ring | Degree | Neighbour signature |
| -------: | ---: | -----: | ------------------- |
|        1 |    2 |      4 | AAAD                |
|       17 |    2 |      3 | AAB                 |
|       22 |    2 |      2 | AC                  |
|        8 |    3 |      3 | AAB                 |
|       23 |    3 |      4 | BCCC                |
|       24 |    3 |      5 | AAABB               |
|       25 |    3 |      2 | AC                  |

Most E circles participate in A/B/C neighbourhoods. E23 is exceptional as a B/C-centred anchor, while E24 is the strongest A/B hub.

## Leave-one-E-out sensitivity

The A-E structure is distributed across several E circles. Removing E24 weakens A-E-B most strongly, but the A-E edge structure remains present after removing any single E anchor.

## Interpretation

The v0.4.0 result strengthens the v0.3.0 adjacency grammar.

```text
v0.3.0: A-E proximity is enriched.
v0.4.0: A/B/E centred motifs are enriched.
```

The formation is therefore not only organized by radius classes and radial rings. It also contains repeated local neighbourhood modules.

## Status

This is a positive construction-grammar result, not a decoding claim.
