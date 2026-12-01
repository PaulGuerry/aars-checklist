#!/bin/bash
# Rescore the items on the cohort and rebuild the page served by GitHub Pages.
# Edit the paths below if needed. HPO_VERSION: release of the HPO used to build hp_trees.json.
# French HPO labels are used if data/hp-fr.babelon.tsv is present (HPO French language profile).
set -e
A=~/GITHUB/ALPHI
F=~/alphi_aars/figdata/ms8          # prefix of extract_aars_figdata.py outputs (ms8_patients.csv)
HPO_VERSION=${HPO_VERSION:-unknown}
cd "$(dirname "$0")"
OUT=${OUT:-$([ -d docs ] && echo docs/index.html || echo index.html)}
FR=(); [ -f data/hp-fr.babelon.tsv ] && FR=(--labels-fr data/hp-fr.babelon.tsv)
MS=(); [ -f data/aars_checklist_measurements.tsv ] && MS=(--measurements data/aars_checklist_measurements.tsv)
python3.14 scripts/aars_checklist_score.py --items data/aars_checklist_items.tsv --patients ${F}_patients.csv \
    --db $A/261013_pytheasDB.json --hpo-trees $A/hp_trees.json --out data/aars_checklist_scores.tsv
python3.14 scripts/build_checklist_page.py --items data/aars_checklist_items.tsv --scores data/aars_checklist_scores.tsv \
    --hpo-trees $A/hp_trees.json --template site/checklist_template.html --out "$OUT" --hpo-version "$HPO_VERSION" "${FR[@]}" "${MS[@]}"
