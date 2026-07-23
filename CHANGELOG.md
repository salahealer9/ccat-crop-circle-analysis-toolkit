# Changelog

## v0.2.0 — Interior scaffold audit and radial radius grammar

### Summary

This release freezes the second analytical stage of CCAT for the Zeals Knoll 2026 formation.

The main conclusion is that the formation has a strong 17-circle outer boundary and a statistically significant radial radius-class grammar, while fixed angular scaffold interpretations are not robust after fair null testing.

### Results included

#### Result 001 — Outer boundary geometry

The outer boundary consists of 17 circles arranged close to a regular 17-cycle.

The boundary radius-class sequence is:

```text
C D^13 C^3
````

or explicitly:

```text
CDDDDDDDDDDDDDCCC
```

#### Result 002 — Visual-vs-metric validation

A 9-colour human visual annotation strongly recovers the 5-class metric radius vocabulary.

Association strength:

```text
Cramer's V = 0.916
```

This validates that the visual grouping is not arbitrary, while preserving the metric A–E vocabulary as the objective classification.

#### Result 003 — Radial radius-class grammar

Radius symbols A–E are significantly structured by radial ring.

All-circle result:

| Metric                         | p-value |
| ------------------------------ | ------: |
| Cramer's V ring-symbol         | 0.00010 |
| Mutual information ring-symbol | 0.00010 |
| Eta-squared radius-by-ring     | 0.00020 |

Interior-only result after excluding the 17-circle outer boundary:

| Metric                         | p-value |
| ------------------------------ | ------: |
| Cramer's V ring-symbol         | 0.00320 |
| Mutual information ring-symbol | 0.00050 |
| Eta-squared radius-by-ring     | 0.00440 |

This shows that the radial grammar is not only driven by the outer shell. The inner 43 circles retain significant ring/radius organization.

#### Result 004 — Negative angular scaffold audit

After phase-optimized null testing, the interior does not show robust evidence for a fixed angular sector scaffold.

Selected phase-optimized p-values:

| Candidate | p-value |
| --------- | ------: |
| C12       |  0.8246 |
| C17       |  0.6447 |
| C19       |  0.8851 |
| C20       |  0.3878 |

The lowest exploratory value was C9 with p = 0.0450, but this does not survive multiple-testing correction across the tested sector counts.

### Interpretation

The current construction-grammar model is:

```text
Outer shell:
  near-regular 17-cycle boundary

Interior:
  no robust fixed angular scaffold

Whole formation:
  statistically significant radial radius-class grammar
```

This is a construction-grammar analysis, not a decoding claim.

### Main scripts added by this release

```text
scripts/interior_boundary_scaffold_analysis.py
scripts/interior_5x12_scaffold_analysis.py
scripts/phase_optimized_sector_null.py
scripts/radial_radius_grammar_null.py
```

### Main outputs

```text
output/interior_boundary_scaffold_60/
output/interior_5x12_scaffold_60/
output/phase_optimized_sector_null_60/
output/radial_radius_grammar_60/
```

### Next planned stage

v0.3.0 will test contact and adjacency grammar:

```text
Result 005 — Radius-class contact / adjacency grammar
```

The next question is whether circles are connected by non-random neighbourhood rules between radius classes A–E.

## v1.0.0 — Stable geometric construction-grammar release

### Added

- Final synthesis document: `docs/V1_0_0_FINAL_SYNTHESIS.md`
- Claim boundary: `docs/CLAIM_BOUNDARY.md`
- Reproducibility checklist: `docs/REPRODUCIBILITY_CHECKLIST.md`
- Public summary: `docs/PUBLIC_SUMMARY.md`

### Summary

CCAT v1.0.0 stabilizes the Zeals Knoll analysis as a geometric construction-grammar release.

The project supports a recoverable geometric grammar involving:

- near-regular 17-circle outer boundary;
- five measured radius classes A–E;
- radial organisation;
- A–E adjacency enrichment;
- A/B/E motif enrichment;
- fixed-scaffold and coordinate-generator prototypes;
- diagnostic predictive validation.

### Claim boundary

This release supports geometric construction-grammar recovery.

It does not claim symbolic decoding, authorship, physical construction method, or confirmed astronomical correspondence.
