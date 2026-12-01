#!/usr/local/bin/python3.14
"""Build the static checklist page (GitHub Pages) from the item table and the item scores.

The data are written into the page itself, so that it works on GitHub Pages and when opened
directly from disk (no server, no fetch). Patient data entered in the page never leave the
browser.

Usage
  build_checklist_page.py --items data/aars_checklist_items.tsv --scores data/aars_checklist_scores.tsv \\
      --hpo-trees ~/GITHUB/ALPHI/hp_trees.json --template site/checklist_template.html \\
      --out docs/index.html [--title "..."] [--hpo-version 2025-xx-xx] [--colours "#d9822b,#3f7fd0,#7b52b9"] \
      [--labels-fr hp-fr.babelon.tsv] [--measurements data/aars_checklist_measurements.tsv]

Laboratory values (--measurements): one row per test, with its item, units (UCUM), LOINC codes and
directions aligned with the units (or a single value for all), and the HPO term the value informs.

French: item, section and caveat texts come from the item_fr, section_fr and caveats_fr columns of
the item table; HPO term labels from an HPO Babelon language profile (--labels-fr, e.g. the French
profile from the obophenotype/hpo-translations repository); terms without a French label keep the
English one. Group names in French: --group-names-fr "English=Français,...".
"""
import argparse
import csv
import datetime
import json
import re
from pathlib import Path

ENTRY = re.compile(r"(HP:\d{7})(?: \(([^)]*)\))?")
GENES = ["AARS1", "CARS1", "DARS1", "EPRS1", "FARSA", "FARSB", "GARS1", "HARS1", "IARS1", "KARS1", "LARS1",
         "MARS1", "NARS1", "QARS1", "RARS1", "SARS1", "TARS1", "VARS1", "WARS1", "YARS1"]


def norm(c):
    return "HP:" + str(c).replace("HP:", "").strip().zfill(7)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--items", required=True)
    ap.add_argument("--scores", required=True)
    ap.add_argument("--hpo-trees", required=True)
    ap.add_argument("--template", required=True)
    ap.add_argument("--out", default="docs/index.html")
    ap.add_argument("--title", default="Record-review checklist: cytosolic aminoacyl-tRNA synthetase deficiencies")
    ap.add_argument("--hpo-version", default="unknown")
    ap.add_argument("--title-fr", default="Grille de relecture des dossiers : déficits en aminoacyl-ARNt synthétases cytosoliques")
    ap.add_argument("--measurements", help="TSV of laboratory tests per item")
    ap.add_argument("--labels-fr", help="HPO Babelon TSV with French labels (rdfs:label rows)")
    ap.add_argument("--group-names-fr", default="Hepato-pulmonary=Hépato-pulmonaire,Leukoencephalopathy=Leucoencéphalopathie,"
                                                "Microcephalic NDD=TND avec microcéphalie")
    ap.add_argument("--colours", default="#d9822b,#3f7fd0,#7b52b9,#2e8b6a,#c4495a,#8a8a2e")
    a = ap.parse_args()
    ex = lambda p: Path(p).expanduser()

    trees = {norm(t["code"]): t for t in json.load(open(ex(a.hpo_trees), encoding="utf-8"))}
    anc = lambda c: {norm(x) for b in trees.get(c, {}).get("parent_branches", []) for x in b} - {c}
    scores = {r["item_id"]: r for r in csv.DictReader(open(ex(a.scores), encoding="utf-8"), delimiter="\t")}
    first = next(iter(scores.values()))
    groups = [k[2:] for k in first if k.startswith("n_") and k not in ("n_abnormal", "n_normal", "n_unknown", "n_known")]
    colours = a.colours.split(",")
    gfr = dict(x.split("=", 1) for x in a.group_names_fr.split(",") if "=" in x)
    fr = {}
    if a.labels_fr:
        for b in csv.DictReader(open(ex(a.labels_fr), encoding="utf-8"), delimiter="\t"):
            if b.get("predicate_id") in ("rdfs:label", "http://www.w3.org/2000/01/rdf-schema#label") \
                    and (b.get("translation_value") or "").strip() and b.get("translation_status", "") != "NOT_TRANSLATED":
                fr.setdefault(norm(b["subject_id"]), b["translation_value"].strip())

    meas = {}
    if a.measurements:
        for m in csv.DictReader(open(ex(a.measurements), encoding="utf-8"), delimiter="\t"):
            units = [u.strip() for u in m["units"].split(",")]
            align = lambda txt: (lambda v: v if len(v) == len(units) else [v[0]] * len(units))([x.strip() for x in txt.split(",")])
            meas.setdefault(m["item_id"], []).append(
                {"key": m["key"], "label": m["analyte"], "label_fr": m.get("analyte_fr") or m["analyte"], "units": units,
                 "loinc": align(m["loinc"]), "loinc_label": m["loinc_label"], "dir": align(m["direction"]), "hpo": m["hpo"].strip()})
    items, used = [], set()
    for r in csv.DictReader(open(ex(a.items), encoding="utf-8"), delimiter="\t"):
        s = scores.get(r["item_id"])
        if s is None:
            print(f"WARNING: no scores for {r['item_id']}; rerun aars_checklist_score.py")
            continue
        def terms(col):
            out = []
            for m in ENTRY.finditer(r[col]):
                en = trees.get(m.group(1), {}).get("name", m.group(2) or "")
                out.append({"id": m.group(1), "label": en, "label_fr": fr.get(m.group(1), en)})
            return out
        it = {"id": r["item_id"], "section": r["section"], "item": r["item"], "caveats": r["caveats"],
              "section_fr": r.get("section_fr") or r["section"], "item_fr": r.get("item_fr") or r["item"],
              "caveats_fr": r.get("caveats_fr") if r.get("caveats_fr") is not None else r["caveats"],
              "excludes": terms("normal_excludes"), "subitems": terms("abnormal_subitems"),
              "documented": float(s["documented"]), "mi": float(s["mi_bits"]),
              "gain": float(s["greedy_gain_bits"]), "rank": int(s["greedy_rank"]),
              "completeness": float(s["completeness_bits"]),
              "groups": {g: {"k": int(s[f"k_{g}"]), "n": int(s[f"n_{g}"])} for g in groups}}
        it["measures"] = meas.pop(r["item_id"], [])
        own = {t["id"] for t in it["excludes"] + it["subitems"]}
        for m in it["measures"]:
            if m["hpo"] and m["hpo"] not in own:
                print(f"WARNING {r['item_id']}: {m['key']} informs {m['hpo']}, which is not among the item's terms")
        used |= own
        items.append(it)

    for k in meas:
        print(f"WARNING: measurements for unknown item {k}")
    # ancestors of each term among the checklist's own terms (to catch "absent parent, present child")
    ancestors = {t: sorted(anc(t) & used) for t in sorted(used)}
    data = {"title": a.title, "title_fr": a.title_fr, "built": datetime.date.today().isoformat(), "hpo_version": a.hpo_version,
            "groups": [{"name": g, "name_fr": gfr.get(g, g), "n": int(first[f"n_{g}"]), "colour": colours[i % len(colours)]}
                       for i, g in enumerate(groups)],
            "genes": GENES, "items": items, "ancestors": ancestors}
    html = open(ex(a.template), encoding="utf-8").read()
    if "/*__DATA__*/null" not in html:
        raise SystemExit("Template lacks the /*__DATA__*/null placeholder")
    html = html.replace("/*__DATA__*/null", json.dumps(data, ensure_ascii=False, separators=(",", ":")))
    html = html.replace("__TITLE__", a.title)
    out = ex(a.out)
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(html, encoding="utf-8")
    nfr = sum(t in fr for t in used)
    print(f"{len(items)} items, {len(used)} HPO terms ({nfr} with a French label), groups: {', '.join(groups)} -> {out}")


if __name__ == "__main__":
    main()
