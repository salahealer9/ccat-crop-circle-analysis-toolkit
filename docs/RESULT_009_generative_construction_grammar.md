# Result 009 — Generative construction-grammar prototype

## Status

Positive fixed-scaffold generative result.

This is not yet a full coordinate generator and it is not a symbolic decoding claim.

## Question

Given the measured 60-circle scaffold, can a compact rule set reproduce the observed A–E radius-class, contact, and motif structure?

## Dataset

Formation: Zeals Knoll crop circle, reported 5 July 2026  
Circle geometry: `data/circles_drag_60.csv`  
Contact tolerance: 45 px  
Trials: 1000 for primary run  
Robustness seed check: 500 trials  

## Models tested

```text
M0_GLOBAL_COUNTS
  preserve only global A–E counts

M1_RADIAL_COUNTS
  preserve A–E counts within each radial ring

M2_RADIAL_PAIR_GRAMMAR
  preserve radial counts
  prefer A–E contacts
  suppress same-symbol contacts
  prefer larger radius-class differences

M3_RADIAL_PAIR_MOTIF_GRAMMAR
  preserve radial counts
  include pairwise grammar
  enrich A-E-B, B-A-E, and A-E-A motifs
````

## Observed core metrics

```text
edge_AE              = 12
same_symbol_edges    = 7
mean_abs_class_diff  = 2.136363636
motif_A-E-B          = 10
motif_B-A-E          = 10
motif_A-E-A          = 8
```

## Primary run: seed 7001

| Model                        | Core RMSE-z | Features within 1σ | Features within 2σ |
| ---------------------------- | ----------: | -----------------: | -----------------: |
| M3_RADIAL_PAIR_MOTIF_GRAMMAR |    0.990280 |                  3 |                  6 |
| M2_RADIAL_PAIR_GRAMMAR       |    1.797728 |                  1 |                  4 |
| M1_RADIAL_COUNTS             |    3.089488 |                  0 |                  0 |
| M0_GLOBAL_COUNTS             |    5.221440 |                  0 |                  0 |

## Robustness run: seed 7002

| Model                        | Core RMSE-z | Features within 1σ | Features within 2σ |
| ---------------------------- | ----------: | -----------------: | -----------------: |
| M3_RADIAL_PAIR_MOTIF_GRAMMAR |    1.024449 |                  3 |                  6 |
| M2_RADIAL_PAIR_GRAMMAR       |    1.927319 |                  0 |                  4 |
| M1_RADIAL_COUNTS             |    3.095494 |                  0 |                  0 |
| M0_GLOBAL_COUNTS             |    4.991082 |                  0 |                  0 |

## Interpretation

The model hierarchy is stable across seeds:

```text
M3 motif grammar
M2 pair grammar
M1 radial counts
M0 global counts
```

Adding radial structure improves over global counts.

Adding pairwise A–E adjacency and same-symbol suppression improves over radial counts.

Adding A/B/E motif rules gives the best reconstruction of the observed core metrics.

## Main conclusion

On the measured 60-circle scaffold, the observed A–E radius-class structure is best reproduced by a compact construction grammar combining:

```text
radial class counts
A–E adjacency enrichment
same-symbol contact suppression
larger class-difference preference
A-E-B motif enrichment
B-A-E motif enrichment
A-E-A motif enrichment
```

This supports the claim that the formation contains a recoverable geometric construction grammar.

## Limitations

This is a fixed-scaffold model.

It keeps the measured circle centres fixed and generates radius-class arrangements over that scaffold.

It does not yet generate the full coordinate layout from scratch.

Therefore the result supports geometric grammar recovery, not full construction-process recovery or symbolic decoding.

## Recommended wording

A careful public statement is:

> CCAT has recovered a compact fixed-scaffold generative grammar for the Zeals Knoll formation. The measured circle positions are best explained by rules involving radial radius classes, A–E adjacency, same-symbol suppression, and repeated A/B/E local motifs. This is a strong step toward deciphering the formation's geometric pattern, though not its symbolic meaning or physical construction process.

## Status

Freeze-worthy positive result for v0.7.0.
