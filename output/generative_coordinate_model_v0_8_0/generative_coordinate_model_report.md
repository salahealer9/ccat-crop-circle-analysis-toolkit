# CCAT Generative Coordinate Model Prototype

## Status

Prototype coordinate + grammar generator for CCAT v0.8.0.

This is not a symbolic decoding claim and not a physical construction-process claim.

## Question

Can a compact geometric grammar generate an approximate coordinate scaffold and the observed A–E radius/contact/motif structure?

## Inputs

- Circles: `data/circles_drag_60.csv`
- Trials per model: `250`
- MCMC steps for grammar models: `300`
- Contact tolerance: `45.0` px

## Models

- `G0_RANDOM_DISC_GLOBAL_CLASSES`
- `G1_RING_SCAFFOLD_GLOBAL_CLASSES`
- `G2_RING_SCAFFOLD_RADIAL_CLASSES`
- `G3_RING_PAIR_GRAMMAR`
- `G4_RING_PAIR_MOTIF_GRAMMAR`

## Observed metrics

- `n_edges`: 65
- `edge_AE`: 10
- `same_symbol_edges`: 8
- `same_symbol_rate`: 0.12307692307692308
- `mean_abs_class_diff`: 2.0
- `sum_abs_class_diff`: 130
- `motif_A-E-B`: 10
- `motif_B-A-E`: 6
- `motif_A-E-A`: 6
- `motif_C-E-C`: 3
- `motif_D-C-E`: 4
- `total_centered_motifs`: 138
- `coord_rms_to_observed`: 0.0
- `boundary_gap_std_deg`: 2.669240511799812

## Model summary

Lower composite score is better.

                          model  coord_rms_mean  coord_rms_std  boundary_gap_std_mean  grammar_rmse_z  composite_score
     G4_RING_PAIR_MOTIF_GRAMMAR        0.161862       0.006562               2.762951        0.690222         0.852084
           G3_RING_PAIR_GRAMMAR        0.161827       0.006819               2.782787        1.010755         1.172582
G2_RING_SCAFFOLD_RADIAL_CLASSES        0.162379       0.006701               2.724384        1.448154         1.610533
  G0_RANDOM_DISC_GLOBAL_CLASSES        0.236700       0.020793              18.073865        1.806275         2.042975
G1_RING_SCAFFOLD_GLOBAL_CLASSES        0.162347       0.006151               2.849424        2.090822         2.253169

## Provisional interpretation

Best prototype model: `G4_RING_PAIR_MOTIF_GRAMMAR`

The full coordinate + motif grammar model is currently best. This suggests that the observed geometry is partly reproducible from a compact rule set involving radial rings, a near-regular 17-circle boundary, radius-class counts, A-E adjacency, and A/B/E motifs.

## Limitations

- The model uses ring counts and ring-radius parameters estimated from the measured formation.
- It generates an approximate coordinate scaffold, not an exact construction process.
- It does not infer symbolic meaning.
- It should be treated as a prototype until robustness checks are complete.

## Output files

- `observed_annotated.csv`
- `observed_ring_parameters.csv`
- `observed_metrics.csv`
- `generated_coordinate_model_samples.csv`
- `coordinate_model_summary.csv`
- `coordinate_model_composite_score.png`
- `coordinate_rms_boxplot.png`
- `feature_boxplot_*.png`
