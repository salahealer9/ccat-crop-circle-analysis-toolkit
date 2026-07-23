# Result 010 — Generative coordinate model prototype

## Status

Positive coordinate + grammar prototype.

This is not a symbolic decoding claim and not a physical construction-process claim.

## Question

Can a compact geometric grammar generate an approximate coordinate scaffold and reproduce the observed A–E radius/contact/motif structure?

## Dataset

Formation: Zeals Knoll crop circle, reported 5 July 2026  
Circle geometry: `data/circles_drag_60.csv`  
Contact tolerance: 45 px  
Primary seed: 8001  
Robustness seed: 8002  
Trials per model: 250  
MCMC grammar steps: 300  

## Models tested

```text
G0_RANDOM_DISC_GLOBAL_CLASSES
  random 60-point disc
  global A–E counts only

G1_RING_SCAFFOLD_GLOBAL_CLASSES
  radial-ring scaffold
  near-regular 17-circle outer ring
  global A–E counts

G2_RING_SCAFFOLD_RADIAL_CLASSES
  radial-ring scaffold
  near-regular 17-circle outer ring
  A–E counts preserved by radial ring

G3_RING_PAIR_GRAMMAR
  radial-ring scaffold
  radial A–E counts
  A–E adjacency enrichment
  same-symbol suppression
  larger class-difference preference

G4_RING_PAIR_MOTIF_GRAMMAR
  radial-ring scaffold
  radial A–E counts
  pair grammar
  A-E-B, B-A-E, and A-E-A motif enrichment
````

## Primary run: seed 8001

| Model                           | Coordinate RMS | Boundary gap std deg | Grammar RMSE-z | Composite score |
| ------------------------------- | -------------: | -------------------: | -------------: | --------------: |
| G4_RING_PAIR_MOTIF_GRAMMAR      |       0.161862 |             2.762951 |       0.690222 |        0.852084 |
| G3_RING_PAIR_GRAMMAR            |       0.161827 |             2.782787 |       1.010755 |        1.172582 |
| G2_RING_SCAFFOLD_RADIAL_CLASSES |       0.162379 |             2.724384 |       1.448154 |        1.610533 |
| G0_RANDOM_DISC_GLOBAL_CLASSES   |       0.236700 |            18.073865 |       1.806275 |        2.042975 |
| G1_RING_SCAFFOLD_GLOBAL_CLASSES |       0.162347 |             2.849424 |       2.090822 |        2.253169 |

## Robustness run: seed 8002

| Model                           | Coordinate RMS | Boundary gap std deg | Grammar RMSE-z | Composite score |
| ------------------------------- | -------------: | -------------------: | -------------: | --------------: |
| G4_RING_PAIR_MOTIF_GRAMMAR      |       0.162346 |             2.762121 |       0.592176 |        0.754522 |
| G3_RING_PAIR_GRAMMAR            |       0.162512 |             2.790199 |       0.974690 |        1.137201 |
| G2_RING_SCAFFOLD_RADIAL_CLASSES |       0.162322 |             2.703965 |       1.471339 |        1.633661 |
| G0_RANDOM_DISC_GLOBAL_CLASSES   |       0.237842 |            17.784602 |       1.760402 |        1.998244 |
| G1_RING_SCAFFOLD_GLOBAL_CLASSES |       0.162098 |             2.728177 |       2.024223 |        2.186321 |

## Interpretation

The model hierarchy is stable across seeds.

```text
G4 motif grammar
G3 pair grammar
G2 radial classes
G1 ring scaffold with global classes
G0 random disc
```

The radial-ring scaffold with a near-regular 17-circle outer boundary reproduces the broad coordinate layout much better than a random disc.

However, the full A/B/E motif grammar is needed to best reproduce the observed radius/contact/motif structure.

## Main conclusion

The Zeals Knoll formation can be approximated by a compact coordinate + grammar model consisting of:

```text
radial-ring scaffold
near-regular 17-circle outer boundary
five A–E radius classes
radial class organisation
A–E adjacency enrichment
same-symbol suppression
A-E-B motif enrichment
B-A-E motif enrichment
A-E-A motif enrichment
```

This strengthens the v0.7.0 fixed-scaffold result.

CCAT now has evidence for a recoverable geometric construction grammar that can approximate both the broad coordinate scaffold and the local radius-class grammar.

## Claim boundary

This result supports:

```text
a plausible generative grammar for the formation's geometry
```

It does not establish:

```text
symbolic meaning
authorship
physical construction method
a hidden message
```

## Recommended wording

A careful public statement is:

> CCAT has now recovered a plausible generative grammar for the Zeals Knoll formation's geometry. A compact model using radial rings, a near-regular 17-circle boundary, five radius classes, A–E adjacency, and repeated A/B/E motifs best reproduces the measured structure. This is a geometric deciphering result, not a claim about symbolic meaning or authorship.

## Status

Freeze-worthy positive result for v0.8.0.
