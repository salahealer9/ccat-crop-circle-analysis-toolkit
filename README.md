[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.21527026.svg)](https://doi.org/10.5281/zenodo.21527026)

# Crop Circle Geometry Toolkit

## 1. One-click reconstruction

```bash
python one_click_circle_digitizer.py crop.jpg --out crop_oneclick_geometry
```

Click once near the **centre** of each visible circle.

Controls:

- left click: fit and add circle
- `u`, `Ctrl+Z`, `Backspace`, `Delete`: undo last circle
- `+` / `-`: adjust last radius by 1 px
- `]` / `[`: adjust last radius by 5 px
- `q`, `Enter`, `Esc`: save and quit

Outputs:

- `circles_oneclick.csv`
- `reconstruction_oneclick.svg`
- `reconstruction_oneclick.png`
- `detected_overlay_oneclick.png`

## 2. Geometry analysis / decoding prep

After reconstruction:

```bash
python analyze_crop_geometry.py crop_oneclick_geometry/circles_oneclick.csv --out crop_analysis
```

Outputs:

- `radius_classes.csv` — radius class, polar angle, distance from centroid
- `adjacency.csv` — near-tangent/contact graph
- `polar_sequence.csv` — angle-ordered sequence for possible decoding

You can force the number of radius classes:

```bash
python analyze_crop_geometry.py crop_oneclick_geometry/circles_oneclick.csv --out crop_analysis --k 5
```

## Recommended workflow

1. Use the one-click digitizer.
2. Correct obvious bad fits with undo/radius adjustment.
3. Export the CSV.
4. Run the analysis script.
5. Send the CSV outputs back for decoding tests.

## Data and image-source note

This repository does not claim copyright over source crop-circle photographs unless explicitly stated. The primary reproducible dataset is the digitized geometric reconstruction, stored as circle-centre and radius CSV files.

Original photographs should be cited separately and included only when their license permits redistribution.

## v1.0.0 — Stable geometric construction-grammar release

CCAT v1.0.0 recovers a plausible geometric construction grammar for the Zeals Knoll 2026 formation.

The strongest supported model combines:

- a near-regular 17-circle outer boundary;
- five metric radius classes A–E;
- radial organisation of radius classes;
- A–E adjacency enrichment;
- same-symbol contact suppression;
- repeated A/B/E local motifs;
- approximate coordinate scaffold generation;
- diagnostic predictive support for E-class anchors.

This is a geometric deciphering result, not a symbolic decoding claim.

Key documents:

- `docs/V1_0_0_FINAL_SYNTHESIS.md`
- `docs/CLAIM_BOUNDARY.md`
- `docs/PUBLIC_SUMMARY.md`
- `docs/REPRODUCIBILITY_CHECKLIST.md`
- `docs/RESULT_INDEX.md`
- `docs/FIGURE_GUIDE.md`


## Citation

If you use CCAT v1.0.0, please cite:

> Salah-Eddin Gherbi. *CCAT v1.0.0: Geometric Construction Grammar of the Zeals Knoll Formation*. Zenodo, 2026. https://doi.org/10.5281/zenodo.21527026

Version DOI: `10.5281/zenodo.21527026`  
Concept DOI: `10.5281/zenodo.21527025`

