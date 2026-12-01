# Record-review checklist: cytosolic aminoacyl-tRNA synthetase deficiencies

A checklist of routine examinations and tests for reviewing the records of patients with a cytosolic
aaRS deficiency, coded in the Human Phenotype Ontology (HPO). Each item is answered as *abnormal*,
*normal* or *not documented*. A documented normal result records the item's findings as absent (with
all more specific terms); an abnormal result opens the specific findings.

**Online:** https://paulguerry.github.io/aars-checklist/

## Order of the items
Items are ordered by how much each adds, given the items above it, to telling apart the three
phenotypic groups identified with ALPHI in the published patients of PytheasDB (hepato-pulmonary,
leukoencephalopathy, microcephalic neurodevelopmental disorder): greedy conditional mutual
information with the Miller-Madow correction. An alternative order ranks items by the total
uncertainty of the findings they settle. The page shows, for each item, the share of published
patients of each group with an abnormal finding (a lower bound, since unreported findings count as
not abnormal) and a naive Bayes group estimate, which is indicative only and not a diagnostic tool.

## Laboratory values
Items with laboratory tests (liver tests and synthetic function, blood count, metabolic tests,
immunoglobulins, thyroid, kidney, pancreas) take the most abnormal value of each test, its unit and
the laboratory's reference range. When a value and the relevant limit are entered, the linked HPO
term is marked present or absent automatically ("from value"); it can still be changed by hand.
An item marked normal with a value outside its range raises a warning. Tests, units (UCUM), LOINC
codes, directions (high, low, both, none) and linked terms are in
`data/aars_checklist_measurements.tsv`; LOINC codes and units should be checked before publication.

## Output
- PytheasDB record: present findings in `symptoms`, absent ones in `absentsymptoms`
  (`[code, note, null]`, note = item, age at examination, intercurrent illness).
  Laboratory values are added to the note of the item's terms and listed in `measurements`.
- GA4GH Phenopacket v2: `phenotypicFeatures`, with `excluded: true` for absent findings, and
  `measurements` (LOINC assay, UCUM unit, reference range, age as an ISO 8601 duration).
Both include the checklist state, so a saved file can be reopened in the page.
An absent term with a present descendant (true-path rule) is replaced by the item's more specific
terms that do not lead to the present finding, with a warning (for example, a normal brain MRI in a
patient with microcephaly).

## Languages
English and French, with a toggle in the upper right (the choice is remembered; by default the page
follows the browser's language). Item texts in French are in the `item_fr`, `section_fr` and
`caveats_fr` columns of the item table. French HPO labels come from the HPO French language profile
(Babelon TSV, from the obophenotype/hpo-translations repository): save it as
`data/hp-fr.babelon.tsv` before running `build.sh`; terms without a French label keep the English
one. Exported records always use the English HPO labels.

## Privacy
The page runs entirely in the browser; nothing is sent to a server. A draft is kept in the browser's
local storage until *New patient*. The page itself contains only aggregate counts per group.

## Files
- `data/aars_checklist_items.tsv`: items and their HPO terms (edit this file to change the checklist)
- `data/aars_checklist_measurements.tsv`: laboratory tests per item (LOINC, units, linked HPO terms)
- `data/aars_checklist_scores.tsv`: item scores on the cohort (written by `scripts/aars_checklist_score.py`)
- `scripts/build_checklist_page.py`: writes `docs/index.html` from the template and the two tables
- `site/checklist_template.html`: page template
- `build.sh`: rescoring and rebuild
