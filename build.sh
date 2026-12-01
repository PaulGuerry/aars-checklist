#!/bin/bash
# Rescore the items on the cohort and rebuild the page (docs/index.html, served by GitHub Pages).
# Edit the paths below if needed. HPO_VERSION: release of the HPO used to build hp_trees.json.
set -e
A=~/GITHUB/ALPHI
F=~/alphi_aars/figdata/ms8          # prefix of extract_aars_figdata.py outputs (ms8_patients.csv)
HPO_VERSION=${HPO_VERSION:-unknown}
cd "$(dirname "$0")"
python3.14 scripts/aars_checklist_score.py --items data/aars_checklist_items.tsv --patients ${F}_patients.csv \
    --db $A/261013_pytheasDB.json --hpo-trees $A/hp_trees.json --out data/aars_checklist_scores.tsv
python3.14 scripts/build_checklist_page.py --items data/aars_checklist_items.tsv --scores data/aars_checklist_scores.tsv \
    --hpo-trees $A/hp_trees.json --template site/checklist_template.html --out docs/index.html --hpo-version "$HPO_VERSION"
