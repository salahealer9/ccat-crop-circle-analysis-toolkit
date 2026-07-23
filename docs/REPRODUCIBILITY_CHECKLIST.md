# CCAT Reproducibility Checklist

## Repository state

- [ ] All scripts committed
- [ ] All result documents committed
- [ ] All output folders required for v1.0.0 committed
- [ ] `git status` clean before tagging
- [ ] `v1.0.0` tag created from clean release commit

## Core dataset

Required:

```text
data/circles_drag_60.csv
````

Optional / hypothesis-test data:

```text
data/pleiades_catalog.csv
data/pleiades_catalog_template.csv
```

## Main result documents

Required:

```text
docs/CLAIM_BOUNDARY.md
docs/V1_0_0_FINAL_SYNTHESIS.md
docs/REPRODUCIBILITY_CHECKLIST.md
docs/PUBLIC_SUMMARY.md
docs/RESULT_INDEX.md
docs/FIGURE_GUIDE.md
```

## Core scripts

Required:

```text
scripts/outer_boundary_geometry_test.py
scripts/visual_annotation_compare.py
scripts/radial_radius_grammar_null.py
scripts/radius_contact_grammar_null.py
scripts/radius_contact_tolerance_sweep.py
scripts/radius_neighbourhood_motif_null.py
scripts/pleiades_star_map_test.py
scripts/generative_construction_grammar.py
scripts/generative_coordinate_model.py
scripts/predictive_grammar_validation.py
```

## Recommended verification commands

```bash
git status
git log --oneline --decorate -10
find docs -maxdepth 1 -type f | sort
find scripts -maxdepth 1 -type f | sort
```

## Release command sequence

```bash
git add docs/ README.md CHANGELOG.md
git commit -m "Add v1.0.0 stable synthesis and claim boundary"
git tag v1.0.0
git push --set-upstream origin v1.0.0-release-candidate
git push origin v1.0.0
git checkout main
git merge v1.0.0-release-candidate
git push
```

