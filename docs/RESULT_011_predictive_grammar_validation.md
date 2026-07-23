# Result 011 — Predictive grammar validation

## Status

Mixed diagnostic predictive result.

This is not a symbolic decoding claim.

## Question

If part of the A–E radius-class pattern is hidden, can the recovered grammar predict the missing labels better than simpler baselines?

## Dataset

Formation: Zeals Knoll crop circle, reported 5 July 2026  
Circle geometry: `data/circles_drag_60.csv`  
Contact tolerance: 45 px  
Splits: 80  
Mask mode: stratified  
Mask fraction: 0.25  
Hidden labels per split: 15  

## Models tested

```text
P0_GLOBAL_PRIOR
  global visible A–E frequencies only

P1_RADIAL_PRIOR
  visible A–E frequencies within each radial ring

P2_PAIR_GRAMMAR
  radial prior plus A–E adjacency, same-symbol suppression, and class-difference preference

P3_PAIR_MOTIF_GRAMMAR
  pair grammar plus A-E-B, B-A-E, and A-E-A motif enrichment
````

## Main predictive summary

| Model                 | Accuracy mean | Macro-F1 mean | Mean abs class error | Accuracy gain vs radial | Macro-F1 gain vs radial |
| --------------------- | ------------: | ------------: | -------------------: | ----------------------: | ----------------------: |
| P1_RADIAL_PRIOR       |      0.515000 |      0.288885 |             0.708333 |                0.000000 |                0.000000 |
| P3_PAIR_MOTIF_GRAMMAR |      0.493333 |      0.419029 |             0.804167 |               -0.021667 |                0.130144 |
| P2_PAIR_GRAMMAR       |      0.480833 |      0.403204 |             0.841667 |               -0.034167 |                0.114319 |
| P0_GLOBAL_PRIOR       |      0.333333 |      0.100000 |             1.333333 |               -0.181667 |               -0.188885 |

## Interpretation of summary

The radial prior gives the best raw accuracy.

However, the pair and motif grammar models give substantially better macro-F1, meaning they recover the balanced A–E class structure better than the radial baseline.

This indicates that radial position dominates majority-class prediction, while local grammar contributes to minority-class and anchor-class recovery.

## Per-class diagnostic

| Model                 | Class |   Recall | Precision | True count | Predicted count |
| --------------------- | ----- | -------: | --------: | ---------: | --------------: |
| P1_RADIAL_PRIOR       | A     | 0.684375 |  0.511682 |        320 |             428 |
| P3_PAIR_MOTIF_GRAMMAR | A     | 0.581250 |  0.581250 |        320 |             320 |
| P1_RADIAL_PRIOR       | B     | 0.212500 |  0.209877 |        160 |             162 |
| P3_PAIR_MOTIF_GRAMMAR | B     | 0.350000 |  0.307692 |        160 |             182 |
| P1_RADIAL_PRIOR       | C     | 0.000000 |       NaN |        160 |               0 |
| P3_PAIR_MOTIF_GRAMMAR | C     | 0.075000 |  0.146341 |        160 |              82 |
| P1_RADIAL_PRIOR       | D     | 0.912500 |  0.610368 |        400 |             598 |
| P3_PAIR_MOTIF_GRAMMAR | D     | 0.540000 |  0.672897 |        400 |             321 |
| P1_RADIAL_PRIOR       | E     | 0.000000 |  0.000000 |        160 |              12 |
| P3_PAIR_MOTIF_GRAMMAR | E     | 0.762500 |  0.413559 |        160 |             295 |

## Key diagnostic finding

The radial prior wins accuracy by over-predicting dominant radial classes, especially D and A.

But it fails to recover the structurally important E class:

```text
P1_RADIAL_PRIOR E recall = 0.000000
P3_PAIR_MOTIF_GRAMMAR E recall = 0.762500
```

This is important because E is central to the previously recovered A–E adjacency and A/B/E motif grammar.

## Main conclusion

The predictive validation does not support the strongest possible claim that the full grammar improves raw hidden-label accuracy over radial priors.

It does support a more nuanced and useful claim:

```text
Radial position is the strongest majority-class predictor,
but local pair/motif grammar is necessary to recover the distinctive
minority and anchor classes, especially E.
```

## Relation to earlier results

This result is consistent with the v0.2.0 radial grammar result: radial organisation is strong.

It is also consistent with v0.3.0–v0.4.0: local A–E and A/B/E grammar contains information not captured by radial priors alone.

## Claim boundary

This result supports diagnostic predictive value of the local grammar.

It does not establish:

```text
symbolic meaning
authorship
physical construction method
a hidden message
```

## Recommended wording

A careful public statement is:

> A masked prediction test shows that radial position is the strongest predictor of the common radius classes, but the local grammar is needed to recover the distinctive E-class anchors that drive the A–E and A/B/E motif structure. This supports a layered construction model: radial grammar first, local motif grammar second.

## Status

Freeze-worthy mixed diagnostic result for v0.9.0.
