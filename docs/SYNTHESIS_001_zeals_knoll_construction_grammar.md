# Synthesis 001 — Zeals Knoll construction grammar

## Status

Synthesis release for CCAT v0.6.0.

This document summarizes the current state of the Zeals Knoll analysis across versions v0.1.0 to v0.5.1.

It is not a new statistical test and it does not introduce a new decoding claim.

## Formation

Formation: Zeals Knoll crop circle
Reported: 5 July 2026
Measured dataset: `data/circles_drag_60.csv`
Number of measured circles: 60

## Current best summary

The Zeals Knoll formation is best described, at present, as a structured construction grammar.

The evidence supports:

```text
1. a near-regular 17-circle outer boundary;
2. five objective metric radius classes, A–E;
3. radial organisation of those radius classes;
4. local A–E adjacency enrichment;
5. repeated A/B/E neighbourhood motifs.
````

The evidence does not currently support:

```text
1. a robust fixed angular interior code;
2. a confirmed Pleiades star-map decoding;
3. a general claim of symbolic meaning or authorship.
```

## Radius vocabulary

The 60 circles separate into five metric radius classes.

| Class | Count | Mean radius px | Interpretation           |
| ----- | ----: | -------------: | ------------------------ |
| A     |    15 |         25.626 | smallest class           |
| B     |    10 |         34.599 | small/intermediate class |
| C     |     8 |         44.915 | intermediate class       |
| D     |    20 |         52.300 | large/intermediate class |
| E     |     7 |         76.802 | largest class            |

This A–E vocabulary is the basis for the construction-grammar results.

## Result 001 — Outer boundary geometry

The formation has a clear 17-circle outer boundary.

The outer-boundary radius-class sequence is:

```text
CDDDDDDDDDDDDDCCC
```

This can be read compactly as:

```text
C D^13 C^3
```

The boundary centres lie close to a common circle and approximate a regular 17-gon.

Interpretation: the external shell is structured and not merely incidental.

## Result 002 — Visual-vs-metric validation

A separate visual classification strongly agrees with the measured radius classes.

Main statistic:

```text
Cramer's V = 0.916
```

Interpretation: the five-class A–E radius vocabulary is not just a numerical artefact. It corresponds strongly to visually perceived size classes, while remaining grounded in measured radii.

## Result 003 — Radial radius-class grammar

The A–E classes are significantly structured by radial ring.

This remains true after excluding the 17-circle outer boundary.

Interior-only evidence includes:

```text
MI p          = 0.00050
Cramer's V p  = 0.00320
eta² p        = 0.00440
```

Interpretation: the interior geometry has its own radial radius-class organisation and is not explained solely by the outer boundary.

## Result 004 — Negative angular scaffold audit

The formation was tested for fixed angular scaffolds, including C12 and C17-style interpretations.

After fair phase-optimized testing, no robust fixed angular interior scaffold was confirmed.

Interpretation: the 5×12 representation is useful as a descriptive coordinate grid, but it is not established as a constructional angular code.

This negative result is important because it prevents over-reading the geometry as a simple sector message.

## Result 005 — Radius contact adjacency grammar

The local proximity/contact graph shows heterogeneous radius-class adjacency.

The strongest pairwise rule is A–E enrichment: small A circles occur near large E circles more often than expected under null models.

This effect survives ring-preserving nulls across the 45–60 px tolerance range.

Interpretation: the local graph is not just radial layering. It contains a genuine adjacency-grammar candidate.

## Result 006 — Radius-neighbourhood motif grammar

The pairwise A–E adjacency result strengthens into a repeated local motif grammar.

The strongest motifs are:

```text
B-A-E
A-E-B
```

These survive ring-shuffle null testing across neighbouring tolerance thresholds.

Interpretation: the local construction grammar is not only pairwise. It includes repeated A/B/E neighbourhood modules, with A sometimes acting as a bridge between B and E, and E sometimes acting as an anchor between A and B.

## Result 007 — Decoding protocol

CCAT v0.5.0 introduced a protocol for future symbolic or astronomical decoding hypotheses.

A proposed decoding must specify in advance:

```text
circle subset
external reference
allowed transformations
scoring metric
null models
success criteria
failure criteria
```

Interpretation: CCAT separates measured geometry, construction grammar, and possible symbolic decoding.

## Result 008 — Pleiades star-map test

The first controlled decoding hypothesis tested a proposed Pleiades star-map correspondence using Gaia DR3 data.

The test used:

```text
circle centres ↔ projected star positions
circle radius class ↔ stellar brightness
```

Allowed transformations were limited to:

```text
translation
rotation
uniform scale
```

Reflection was tested separately.

Result: the Pleiades hypothesis was not supported.

Neither the natural seven-circle E-class subset nor the larger subsets produced both unusually low geometric residuals and a positive radius-brightness correspondence.

Interpretation: the Pleiades resemblance remains an exploratory visual prompt, but it is not confirmed under the v0.5.0 decoding protocol.

## Current construction model

The current best construction model is:

```text
Outer shell:
  near-regular 17-circle boundary

Radius vocabulary:
  five measured classes A–E

Radial grammar:
  significant organisation of radius classes by ring

Local graph:
  A–E adjacency enrichment

Local motifs:
  repeated A/B/E neighbourhood structures

Decoding:
  no confirmed external symbolic or astronomical target yet
```

## What is established

The formation is geometrically structured.

The strongest supported statement is:

```text
Zeals Knoll contains a measurable construction grammar involving boundary geometry, radius classes, radial layering, local adjacency, and repeated neighbourhood motifs.
```

## What is not established

The current CCAT evidence does not establish:

```text
a hidden message;
a confirmed star map;
a fixed angular sector code;
an intentional symbolic decoding;
authorship or method of construction.
```

## Recommended public wording

A balanced public summary is:

> I have been building a reproducible geometry toolkit called CCAT to analyse the Zeals Knoll 2026 crop-circle formation from measured circle positions and radii. The formation contains 60 circles grouped into five objective radius classes, labelled A–E. The analysis supports a structured construction grammar: a clear 17-circle outer boundary, radial organisation of circle sizes, local adjacency rules, and repeated A/B/E neighbourhood motifs. A first controlled test of the Pleiades star-map idea did not support that hypothesis, which is useful because it shows the method can reject tempting visual interpretations. At this stage, the evidence points to construction grammar first; deeper symbolic interpretation remains an open question to be tested carefully.

## Next research directions

Possible next stages:

```text
v0.7.0 — generative construction-grammar model
v0.7.0 — broader controlled hypothesis registry
v0.7.0 — cross-formation CCAT comparison, if more formations are digitized
```

The strongest next scientific step is likely a generative model: can the observed 60-circle structure be reproduced from a small set of construction rules?
