# CCAT Figure Guide

## Purpose

This guide identifies the most useful figures for communicating the Zeals Knoll results.

## Public-facing figure

Recommended figure:

```text
output/candidate_5x12_60/candidate_overlay.png
```

Use for:

```text
general public post
project overview
visual explanation of A–E radius classes
```

Suggested caption:

> Measured reconstruction of the Zeals Knoll formation, with circles classified into five objective radius classes A–E.

## Boundary geometry

Recommended figures:

```text
output/outer_boundary_geometry_60/outer_boundary_circle_fit.png
output/outer_boundary_geometry_60/outer_boundary_regular17_residuals.png
```

Use for:

```text
17-circle boundary result
near-regular outer shell
Result 001
```

Suggested caption:

> The 17-circle outer boundary lies close to a common circle and approximates a regular 17-gon.

## Radius vocabulary

Recommended figures:

```text
output/ccat_small_output_60/reconstruction_filled.png
output/ccat_small_output_60/radius_histogram.png
```

Use for:

```text
five-class A–E radius vocabulary
visual explanation of measured size classes
```

Suggested caption:

> The 60 measured circles separate into five objective radius classes, labelled A–E.

## Visual-vs-metric comparison

Recommended figures:

```text
output/visual_metric_compare_60/visual_vs_metric_confusion.png
output/visual_metric_compare_60/metric_vs_visual_overlay.png
```

Use for:

```text
Result 002
human visual classes versus measured radius classes
```

Suggested caption:

> Independent visual classification strongly agrees with the measured radius classes.

## Radial radius grammar

Recommended figures:

```text
output/radial_radius_grammar_60/all_60/ring_symbol_heatmap.png
output/radial_radius_grammar_60/interior_43/ring_symbol_heatmap.png
```

Use for:

```text
Result 003
radial organisation of A–E classes
interior-only grammar
```

Suggested caption:

> Radius classes are significantly organised by radial ring, including in the interior after removing the outer boundary.

## Negative angular scaffold audit

Recommended figures:

```text
output/phase_optimized_sector_null_60/sector_phase_summary.png
output/interior_5x12_scaffold_60/candidate_overlay.png
```

Use for:

```text
Result 004
showing that angular-sector interpretations were tested but not confirmed
```

Suggested caption:

> The 5×12 coordinate grid is useful descriptively, but no robust fixed angular interior scaffold was confirmed.

## Radius contact adjacency grammar

Recommended figures:

```text
output/radius_contact_grammar_60/contact_graph_overlay.png
output/radius_contact_tolerance_sweep_60/tolerance_sweep_summary.png
```

Use for:

```text
Result 005
A–E adjacency enrichment
local proximity graph
```

Suggested caption:

> The proximity graph shows enriched A–E adjacency, suggesting local radius-class construction rules.

## Radius-neighbourhood motif grammar

Recommended figures:

```text
output/radius_neighbourhood_motif_60/p_sweep_motif_A-E-B.png
output/radius_neighbourhood_motif_60/p_sweep_motif_B-A-E.png
output/radius_neighbourhood_motif_60/p_sweep_E_total_A_neighbours.png
output/radius_neighbourhood_motif_60/tol_45/E_anchor_neighbourhoods.png
```

Use for:

```text
Result 006
A/B/E motif grammar
local construction modules
```

Suggested caption:

> Repeated A/B/E neighbourhood motifs survive ring-preserving null tests, extending the pairwise adjacency result into local motif grammar.

Note: if `p_sweep_motif_B-A-E.png` does not exist, regenerate or use the tabular result in `radius_neighbourhood_motif_report.md`.

## Pleiades star-map test

Recommended figures:

```text
output/pleiades_star_map_test_60/overlay_E.png
output/pleiades_star_map_test_60/null_star_cloud_E.png
output/pleiades_star_map_test_60_reflection/overlay_ABE_motif_nodes_45.png
```

Use for:

```text
Result 008
negative controlled decoding test
```

Suggested caption:

> The Pleiades hypothesis was tested under predefined rules, but the fit did not outperform null models.

## Best single figure for social media

Use:

```text
output/candidate_5x12_60/candidate_overlay.png
```

Suggested short caption:

> Zeals Knoll reconstructed from measured circle positions and radii. The analysis supports a construction grammar based on boundary geometry, radius classes, radial layering, and local A/B/E motifs.
