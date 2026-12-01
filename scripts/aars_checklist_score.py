#!/usr/local/bin/python3.14
"""Score the items of a record-review checklist on a literature cohort (PytheasDB records), to
order them as in a game of "Guess who": most informative items first.

Items (aars_checklist_items.tsv): each item is a routine examination or test, with the HPO terms
that a documented normal result rules out (normal_excludes, with all their descendants) and the
terms to record if it is abnormal (abnormal_subitems). IDs are read from "HP:xxxxxxx (label)"
entries; the label is only for readability and is checked against HPO.

Status of an item for one patient
  abnormal  a present symptom is one of the item's terms or a descendant of one
  normal    not abnormal, and one of the item's terms, or an ancestor of it, is explicitly absent
  unknown   otherwise
A term listed both present and absent (intermittent) counts as present.

Scores
  documented        share of patients whose status is known (abnormal or explicitly normal): the
                    reporting gap that the checklist is meant to close
  abn_<group>       (k_<group> of n_<group>) share of patients of the group with an abnormal status; unknown counted as not
                    abnormal, since literature reports abnormal findings far more reliably than
                    normal ones (a lower bound on the true rate)
  mi_bits           mutual information between abnormal status and group, in bits (at most
                    log2(number of groups)): how much the item tells about the group on its own
  mi_known_bits     the same among patients with a known status only (n_known): a check of the
                    first estimate that does not rely on reading non-mention as normal
  greedy_rank, gain order in which items add most information about the group given the items
                    already chosen (conditional mutual information, with the Miller-Madow bias
                    correction; a gain <= 0 means no detectable added information). This is the
                    list version of a decision tree: an item redundant with earlier ones (abdominal
                    ultrasound after liver tests, say) drops down the list.
  completeness_bits sum, over the item's own terms, of the binary entropy of their frequency in the
                    cohort: how uncertain the findings that the item settles are, whatever the
                    group. Terms almost always present (or almost never) contribute little. Only the
                    item's listed terms are used, not all their HPO descendants, so that items are
                    not favoured for falling in detailed parts of the ontology.

Caveats: even corrected, gains computed on many combined items rest on few patients per pattern,
so the order beyond the first six to eight items is unreliable with ~300 patients; patients are
treated as independent (siblings and series are not); the ordering guides, clinical judgement decides.

Usage
  aars_checklist_score.py --items aars_checklist_items.tsv --patients ~/alphi_aars/figdata/ms8_patients.csv \\
      --db ~/GITHUB/ALPHI/261013_pytheasDB.json --hpo-trees ~/GITHUB/ALPHI/hp_trees.json \\
      --out aars_checklist_scores.tsv
--patients: CSV with columns id and cluster (group name); rows with cluster_id -1 (noise) are dropped.
"""
import argparse
import csv
import json
import math
import re
from collections import Counter
from pathlib import Path

HP = re.compile(r"HP:\d{7}")


def norm(c):
    return "HP:" + str(c).replace("HP:", "").strip().zfill(7)


def entropy(counts):
    n = sum(counts)
    return -sum(c / n * math.log2(c / n) for c in counts if c) if n else 0.0


def mi(x, g):
    """Plug-in mutual information (bits) between two discrete sequences."""
    hg = entropy(Counter(g).values())
    hcond = 0.0
    for v, nv in Counter(x).items():
        hcond += nv / len(x) * entropy(Counter(gi for xi, gi in zip(x, g) if xi == v).values())
    return hg - hcond


def mi_mm(x, g):
    """Mutual information with the Miller-Madow bias correction: the plug-in estimate minus
    (cells_xg - cells_x - cells_g + 1) / (2 N ln 2), counting non-empty cells. Plug-in MI grows
    with the number of answer patterns even when they carry no information; the correction
    penalises sparse patterns, so that the greedy order is not driven by chance splits."""
    n = len(x)
    cxg, cx, cg = len(set(zip(x, g))), len(set(x)), len(set(g))
    return mi(x, g) - (cxg - cx - cg + 1) / (2 * n * math.log(2))


def h2(p):
    return 0.0 if p in (0, 1) else -(p * math.log2(p) + (1 - p) * math.log2(1 - p))


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--items", required=True)
    ap.add_argument("--patients", required=True)
    ap.add_argument("--db", required=True)
    ap.add_argument("--hpo-trees", required=True)
    ap.add_argument("--out", default="aars_checklist_scores.tsv")
    a = ap.parse_args()
    ex = lambda p: Path(p).expanduser()

    trees = {norm(t["code"]): t for t in json.load(open(ex(a.hpo_trees), encoding="utf-8"))}
    anc_cache = {}

    def anc(c):
        if c not in anc_cache:
            anc_cache[c] = {c} | {norm(x) for b in trees.get(c, {}).get("parent_branches", []) for x in b}
        return anc_cache[c]

    items = list(csv.DictReader(open(ex(a.items), encoding="utf-8"), delimiter="\t"))
    for it in items:
        it["terms"] = HP.findall(it["normal_excludes"]) + HP.findall(it["abnormal_subitems"])
        for m in re.finditer(r"(HP:\d{7}) \(([^)]*)\)", it["normal_excludes"] + " " + it["abnormal_subitems"]):
            real = trees.get(m.group(1), {}).get("name")
            if real is None:
                print(f"WARNING {it['item_id']}: {m.group(1)} not in HPO")
            elif real != m.group(2):
                print(f"NOTE {it['item_id']}: {m.group(1)} is '{real}', not '{m.group(2)}'")

    rows = list(csv.DictReader(open(ex(a.patients), encoding="utf-8")))
    rows = [r for r in rows if str(r.get("cluster_id", "0")) != "-1"]
    db = {str(p["id"]): p for p in json.load(open(ex(a.db), encoding="utf-8"))}
    groups = [r["cluster"] for r in rows]
    cid = {r["cluster"]: r.get("cluster_id", "") for r in rows}
    glev = sorted(set(groups), key=lambda x: (int(cid[x]) if str(cid[x]).lstrip("-").isdigit() else 99, x))
    present, absent = [], []
    for r in rows:
        rec = db[str(r["id"])]
        pc = {norm(x[0] if isinstance(x, (list, tuple)) else x) for x in rec.get("symptoms") or []}
        ac = {norm(x[0] if isinstance(x, (list, tuple)) else x) for x in rec.get("absentsymptoms") or []}
        present.append(set().union(*(anc(c) for c in pc)) if pc else set())
        absent.append(ac - pc)
    n = len(rows)
    freq = Counter(t for s in present for t in s)

    status = {}
    for it in items:
        terms = it["terms"]
        st = []
        for P, A in zip(present, absent):
            if any(t in P for t in terms):
                st.append("abnormal")
            elif any(anc(t) & A for t in terms):
                st.append("normal")
            else:
                st.append("unknown")
        status[it["item_id"]] = st

    out = []
    for it in items:
        st = status[it["item_id"]]
        x = [s == "abnormal" for s in st]
        known = [(s == "abnormal", g) for s, g in zip(st, groups) if s != "unknown"]
        r = {"item_id": it["item_id"], "section": it["section"], "item": it["item"],
             "n_abnormal": sum(x), "n_normal": st.count("normal"), "n_unknown": st.count("unknown"),
             "documented": round(1 - st.count("unknown") / n, 3)}
        for gname in glev:
            idx = [i for i, g in enumerate(groups) if g == gname]
            r[f"abn_{gname}"] = round(sum(x[i] for i in idx) / len(idx), 3)
            r[f"k_{gname}"], r[f"n_{gname}"] = sum(x[i] for i in idx), len(idx)
        r["mi_bits"] = round(mi(x, groups), 4)
        r["n_known"] = len(known)
        r["mi_known_bits"] = round(mi([k for k, _ in known], [g for _, g in known]), 4) if known else 0.0
        r["completeness_bits"] = round(sum(h2(freq.get(t, 0) / n) for t in set(it["terms"])), 3)
        out.append(r)

    # greedy conditional mutual information
    chosen, pattern, base = [], [()] * n, 0.0
    left = {r["item_id"] for r in out}
    while left:
        best = max(sorted(left), key=lambda k: mi_mm([p + (s == "abnormal",) for p, s in zip(pattern, status[k])], groups))
        new = mi_mm([p + (s == "abnormal",) for p, s in zip(pattern, status[best])], groups)
        chosen.append((best, new - base))
        pattern = [p + (s == "abnormal",) for p, s in zip(pattern, status[best])]
        base = new
        left.remove(best)
    rank = {k: (i + 1, g) for i, (k, g) in enumerate(chosen)}
    for r in out:
        r["greedy_rank"], r["greedy_gain_bits"] = rank[r["item_id"]][0], round(rank[r["item_id"]][1], 4)
    out.sort(key=lambda r: r["greedy_rank"])

    with open(ex(a.out), "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=list(out[0]), delimiter="\t")
        w.writeheader()
        w.writerows(out)

    print(f"{n} patients, groups: " + ", ".join(f"{g} {groups.count(g)}" for g in glev) +
          f"; H(group) = {entropy(Counter(groups).values()):.3f} bits\n")
    short = [g[:6] for g in glev]
    print("rank  item              doc   " + "  ".join(f"{s:>6}" for s in short) + "   MI  MIknown(n)  gain  compl")
    for r in out:
        print(f"{r['greedy_rank']:>4}  {r['item_id']:<16} {100 * r['documented']:4.0f}%  " +
              "  ".join(f"{100 * r[f'abn_{g}']:5.0f}%" for g in glev) +
              f"  {r['mi_bits']:.3f}  {r['mi_known_bits']:.3f}({r['n_known']:>3})  {r['greedy_gain_bits']:.3f}  {r['completeness_bits']:.2f}")
    print(f"\nWrote {a.out}")


if __name__ == "__main__":
    main()
