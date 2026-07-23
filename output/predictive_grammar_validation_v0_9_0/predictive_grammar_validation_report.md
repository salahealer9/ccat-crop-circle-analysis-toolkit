# CCAT Predictive Grammar Validation

## Status

Predictive validation prototype for CCAT v0.9.0.

This is not a symbolic decoding claim. It tests hidden A–E radius-class reconstruction.

## Question

If part of the radius-class pattern is hidden, can the recovered grammar predict it better than simpler baselines?

## Inputs

- Circles: `data/circles_drag_60.csv`
- Contact tolerance: `45.0` px
- Splits: `80`
- Mask mode: `stratified`
- Mask fraction: `0.25`
- MCMC restarts: `16`
- MCMC steps: `350`

## Models

- `P0_GLOBAL_PRIOR`
- `P1_RADIAL_PRIOR`
- `P2_PAIR_GRAMMAR`
- `P3_PAIR_MOTIF_GRAMMAR`

## Summary

                model  accuracy_mean  accuracy_std  macro_f1_mean  macro_f1_std  mean_abs_class_error_mean  mean_abs_class_error_std  n_splits  n_hidden_mean  accuracy_gain_vs_radial  macro_f1_gain_vs_radial
      P1_RADIAL_PRIOR       0.515000      0.078649       0.288885      0.040943                   0.708333                  0.173449        80           15.0                 0.000000                 0.000000
P3_PAIR_MOTIF_GRAMMAR       0.493333      0.116005       0.419029      0.122926                   0.804167                  0.268631        80           15.0                -0.021667                 0.130144
      P2_PAIR_GRAMMAR       0.480833      0.120801       0.403204      0.125198                   0.841667                  0.261420        80           15.0                -0.034167                 0.114319
      P0_GLOBAL_PRIOR       0.333333      0.000000       0.100000      0.000000                   1.333333                  0.000000        80           15.0                -0.181667                -0.188885

## Provisional interpretation

Best predictive model: `P1_RADIAL_PRIOR`

The radial prior is currently sufficient or best. This would weaken the claim that local grammar has independent predictive power in this masking setup.

## Interpretation boundary

A positive result would show predictive power of the recovered geometric grammar. It would not establish symbolic meaning, authorship, or construction method.

## Outputs

- `predictive_split_results.csv`
- `predictive_model_summary.csv`
- `predictive_confusion_counts.csv`
- `predictive_accuracy_boxplot.png`
- `predictive_macro_f1_boxplot.png`
- `confusion_*.png`
