# CCAT Generative Construction-Grammar Prototype

## Status

Prototype fixed-scaffold generative model.

This is not yet a full coordinate generator and it is not a decoding claim.

## Question

Given the measured 60-circle scaffold, can a small set of construction rules reproduce the observed A-E radius-class, contact, and motif structure?

## Models

### M0_GLOBAL_COUNTS

Preserves only the global A-E class counts.

### M1_RADIAL_COUNTS

Preserves the A-E counts inside each radial ring.

### M2_RADIAL_PAIR_GRAMMAR

Preserves radial counts and adds pairwise local rules:

```text
prefer A-E contacts
suppress same-symbol contacts
prefer larger radius-class differences
````

### M3_RADIAL_PAIR_MOTIF_GRAMMAR

Preserves radial counts, pairwise rules, and adds motif rules:

```text
prefer A-E-B
prefer B-A-E
prefer A-E-A
```

## Interpretation

If M3 has the lowest core fit score, then the v0.3.0 and v0.4.0 rules behave as a compact generative grammar on the measured scaffold.

If M1 is already sufficient, the apparent contact/motif grammar may mostly be explained by radial layering.

If no model approaches the observed metrics, the rule set is incomplete.

## Inputs

- Circles: `data/circles_drag_60.csv`
- Contact tolerance: `45.0` px
- Trials per model: `1000`
- MCMC steps: `800`
- Temperature: `2.0`

## Observed core metrics

- `edge_AE`: 12
- `same_symbol_edges`: 7
- `mean_abs_class_diff`: 2.1363636363636362
- `motif_A-E-B`: 10
- `motif_B-A-E`: 10
- `motif_A-E-A`: 8

## Model fit score

Lower is better. The score is the RMSE z-distance across the core metrics.

                       model  core_rmse_z  features_within_1sd  features_within_2sd
M3_RADIAL_PAIR_MOTIF_GRAMMAR     0.990280                  3.0                  6.0
      M2_RADIAL_PAIR_GRAMMAR     1.797728                  1.0                  4.0
            M1_RADIAL_COUNTS     3.089488                  0.0                  0.0
            M0_GLOBAL_COUNTS     5.221440                  0.0                  0.0

## Provisional interpretation

Best-fitting prototype model: `M3_RADIAL_PAIR_MOTIF_GRAMMAR`

The motif grammar model is currently the best prototype. This supports the idea that the observed A/B/E motif rules behave like a compact generative grammar on the measured 60-circle scaffold.

## Output files

- `observed_metrics.csv`
- `generated_model_samples.csv`
- `model_comparison.csv`
- `model_fit_score.png`
- `feature_boxplot_*.png`
