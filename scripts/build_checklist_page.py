#!/usr/local/bin/python3.14
"""Build the static checklist page (GitHub Pages) from the item table and the item scores.

The data are written into the page itself, so that it works on GitHub Pages and when opened
directly from disk (no server, no fetch). Patient data entered in the page never leave the
browser.

Usage
  build_checklist_page.py --items data/aars_checklist_items.tsv --scores data/aars_checklist_scores.tsv \\
      --hpo-trees ~/GITHUB/ALPHI/hp_trees.json --template site/checklist_template.html \\
      --out docs/index.html [--title "..."] [--hpo-version 2025-xx-xx] [--colours "#d9822b,#3f7fd0,#7b52b9"]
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
    ap.add_argument("--colours", default="#d9822b,#3f7fd0,#7b52b9,#2e8b6a,#c4495a,#8a8a2e")
    a = ap.parse_args()
    ex = lambda p: Path(p).expanduser()

    trees = {norm(t["code"]): t for t in json.load(open(ex(a.hpo_trees), encoding="utf-8"))}
    anc = lambda c: {norm(x) for b in trees.get(c, {}).get("parent_branches", []) for x in b} - {c}
    scores = {r["item_id"]: r for r in csv.DictReader(open(ex(a.scores), encoding="utf-8"), delimiter="\t")}
    first = next(iter(scores.values()))
    groups = [k[2:] for k in first if k.startswith("n_") and k not in ("n_abnormal", "n_normal", "n_unknown", "n_known")]
    colours = a.colours.split(",")

    items, used = [], set()
    for r in csv.DictReader(open(ex(a.items), encoding="utf-8"), delimiter="\t"):
        s = scores.get(r["item_id"])
        if s is None:
            print(f"WARNING: no scores for {r['item_id']}; rerun aars_checklist_score.py")
            continue
        terms = lambda col: [{"id": m.group(1), "label": trees.get(m.group(1), {}).get("name", m.group(2) or "")}
                             for m in ENTRY.finditer(r[col])]
        it = {"id": r["item_id"], "section": r["section"], "item": r["item"], "caveats": r["caveats"],
              "excludes": terms("normal_excludes"), "subitems": terms("abnormal_subitems"),
              "documented": float(s["documented"]), "mi": float(s["mi_bits"]),
              "gain": float(s["greedy_gain_bits"]), "rank": int(s["greedy_rank"]),
              "completeness": float(s["completeness_bits"]),
              "groups": {g: {"k": int(s[f"k_{g}"]), "n": int(s[f"n_{g}"])} for g in groups}}
        used |= {t["id"] for t in it["excludes"] + it["subitems"]}
        items.append(it)

    # ancestors of each term among the checklist's own terms (to catch "absent parent, present child")
    ancestors = {t: sorted(anc(t) & used) for t in sorted(used)}
    data = {"title": a.title, "built": datetime.date.today().isoformat(), "hpo_version": a.hpo_version,
            "groups": [{"name": g, "n": int(first[f"n_{g}"]), "colour": colours[i % len(colours)]}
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
    print(f"{len(items)} items, {len(used)} HPO terms, groups: {', '.join(groups)} -> {out}")


if __name__ == "__main__":
    main()
