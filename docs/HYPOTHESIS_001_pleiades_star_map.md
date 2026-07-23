# Hypothesis 001 — Pleiades Star-Map Test

## Status

Exploratory hypothesis, not yet tested.

## Motivation

A visual comparison has been proposed between the Zeals Knoll formation and the Pleiades star cluster.

This document defines how that hypothesis should be tested before any fitting is performed.

## Hypothesis

The measured circle geometry may correspond to a projected star map of the Pleiades.

Possible correspondences:

```text
circle centre       ↔ projected star position
circle radius class ↔ stellar brightness / magnitude class
````

## Data required

The test requires:

1. measured CCAT circle data from `data/circles_drag_60.csv`;
2. star coordinates for the Pleiades from a named catalogue;
3. stellar magnitudes from the same catalogue or a clearly specified companion catalogue.

The catalogue source must be recorded.

## Circle subsets to test

The following subset rules may be tested:

1. all 60 circles;
2. E-class circles only;
3. A/E circles only;
4. circles in rings 2–3;
5. circles participating in A/B/E motifs;
6. outer-boundary circles excluded.

Each subset must be reported separately.

## Star subsets to test

The following star subset rules may be tested:

1. top N brightest Pleiades stars, where N equals the number of circles in the tested subset;
2. all stars brighter than a predefined magnitude threshold;
3. named major Pleiades stars only.

The magnitude cutoff must be declared before fitting.

## Projection

Star positions should be projected onto a local tangent plane centred on the Pleiades cluster.

The projection method must be recorded.

## Allowed transformations

The default fit may use only:

* translation;
* rotation;
* uniform scale.

Reflection may be tested separately.

No non-uniform stretching, local warping, or manual adjustment is allowed in the confirmatory score.

## Scoring

The primary geometric score should be a point-set residual after optimal similarity alignment.

Possible scores:

* RMS nearest-neighbour residual;
* assignment-based RMS residual;
* Hausdorff distance;
* rank correlation between circle radius and stellar brightness.

The primary score must be chosen before interpreting the result.

## Null models

The Pleiades fit must be compared against:

1. random star fields with the same number of stars;
2. random subsets of the same catalogue;
3. other open clusters;
4. shuffled stellar magnitudes;
5. shuffled circle radius classes;
6. randomized circle positions preserving radial distribution.

## Success criteria

A strong result would require:

1. unusually low geometric residual versus null models;
2. significant correspondence between circle radius class and stellar brightness;
3. stability across nearby magnitude cutoffs;
4. no dependence on manual point selection.

## Failure criteria

The hypothesis is weakened if:

1. the match requires arbitrary subset selection;
2. the match depends on non-uniform warping;
3. similar or better matches occur for random star fields;
4. radius classes do not correspond to stellar brightness;
5. the result disappears under small changes in magnitude cutoff.

## Interpretation

A successful result would support a star-map resemblance under defined rules.

It would not by itself prove intention, authorship, or symbolic meaning.

## Status

This is a test plan only. No conclusion is claimed here.
