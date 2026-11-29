#!/usr/bin/env python3
"""Minimal reproducible queries against the released HPICDA resource.

Reads ONLY tables/ inside the published Zenodo archive. No project-internal
files, no re-analysis, no network access.

    python resource_query_examples.py --zip /path/to/zenodo_v1.1.0.zip \
                                      --outdir /path/to/out

Three use cases:
  1. single gene (ACE2): discovery calls + holdout verdicts in one view
  2. curated module (heparan-sulfate biosynthesis, 9 genes): per-gene aggregation
  3. curated module (V-ATPase proton pump, 10 genes): annotation-based retrieval

Every printed number is a direct tally of rows in S5 / S12 / S13 / S1.
No inference is added.
"""
import argparse
import collections
import csv
import gzip
import io
import sys
import zipfile
from pathlib import Path

EVAL = ("PASS", "FAIL", "CONTEXT_BOUNDARY")
VERDICTS = ("PASS", "FAIL", "CONTEXT_BOUNDARY", "NOT_EVALUABLE_XPATH",
            "PASS_XPATH", "XPATH_REVERSED", "NOT_STRATIFIED")


def read_tsv(z, name):
    with io.TextIOWrapper(z.open(name), encoding="utf-8", errors="replace") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def read_tsv_gz(z, name):
    with gzip.GzipFile(fileobj=z.open(name)) as gz:
        f = io.TextIOWrapper(gz, encoding="utf-8", errors="replace")
        return list(csv.DictReader(f, delimiter="\t"))


def load(zip_path):
    z = zipfile.ZipFile(zip_path)
    t = {
        "S1": read_tsv(z, "tables/S1_screen_audit.tsv"),
        "S12": read_tsv(z, "tables/S12_frozen_candidates.tsv"),
        "S13": read_tsv(z, "tables/S13_holdout_verdicts.tsv"),
        "S5": read_tsv_gz(z, "tables/S5_per_screen_calls.tsv.gz"),
    }
    print(f"loaded S1={len(t['S1'])} S5={len(t['S5'])} S12={len(t['S12'])} S13={len(t['S13'])}")
    return t


def tally(rows):
    return collections.Counter(r["verdict"] for r in rows)


def fmt(counter):
    return ", ".join(f"{k}={counter[k]}" for k in VERDICTS if counter.get(k))


def write_tsv(path, rows, fields):
    with io.open(path, "w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=fields, delimiter="\t")
        w.writeheader()
        w.writerows(rows)
    print(f"wrote {path} ({len(rows)} rows)")


# ---------------------------------------------------------------- use case 1
def use_case_1_ace2(t, outdir):
    """Single gene: where was ACE2 a hit, and how did it fare in each holdout."""
    screen = {r["screen_id"]: r for r in t["S1"]}
    calls = [r for r in t["S5"] if r["gene"] == "ACE2"]
    disc = [r for r in calls if screen.get(r["screen_id"], {}).get("holdout_role") == "discovery"]

    rows = []
    for r in disc:
        m = screen.get(r["screen_id"], {})
        rows.append(dict(
            screen_id=r["screen_id"], pathogen=m.get("pathogen", ""),
            cell_line=m.get("cell_line", ""), call=r["call"],
            direction_lof=r["direction_lof"], fdr=r["fdr"],
            rank_pct=r["rank_pct"], intervention=r["intervention_implication"]))
    hit = [r for r in rows if r["call"] == "CDEP_PATHOGEN_EXPLOITED"]
    print("\n=== USE CASE 1: ACE2 ===")
    print(f"filter: S5.gene=='ACE2' AND S1.holdout_role=='discovery'  -> {len(rows)} discovery calls")
    print(f"        S13.gene=='ACE2'                                   -> "
          f"{sum(1 for r in t['S13'] if r['gene'] == 'ACE2')} holdout rows")
    print(f"discovery calls with call==CDEP_PATHOGEN_EXPLOITED: {len(hit)}"
          f" ({len({r['screen_id'] for r in hit})} screens)")
    for r in hit:
        print(f"  {r['screen_id']:<12} {r['pathogen']:<11} {r['cell_line']:<24}"
              f" FDR={r['fdr']:<9} rank={r['rank_pct']:<9} {r['intervention']}")
    print("discovery calls NOT counted as hits (call != CDEP_PATHOGEN_EXPLOITED):")
    others = collections.Counter(r["call"] for r in rows if r["call"] != "CDEP_PATHOGEN_EXPLOITED")
    for k, v in others.items():
        print(f"  {k}: {v}")
    print("holdout verdicts:")
    hrows = [r for r in t["S13"] if r["gene"] == "ACE2"]
    for r in hrows:
        print(f"  {r['holdout_id']:<16} {r['verdict']:<20}"
              f" same_pathogen={r['same_pathogen']:<5} context_matched={r['context_matched']!r:<6}"
              f" concordant={r['n_concordant']} reversed={r['n_reversed']}")
    out = [dict(kind="discovery", **r) for r in rows]
    out += [dict(kind="holdout", **{k: r[k] for k in
              ("holdout_id", "verdict", "same_pathogen", "context_matched",
               "n_concordant", "n_reversed", "n_screens", "bio_tier")}) for r in hrows]
    fields = sorted({k for r in out for k in r})
    write_tsv(Path(outdir) / "USE_CASE_1_ACE2.tsv", out, fields)
    return rows, hrows


# ---------------------------------------------------------------- use case 2/3
def module_rows(t, annotation):
    genes = [r for r in t["S12"]
             if annotation in r["convergent_module_memberships"]]
    names = [g["gene"] for g in genes]
    verdicts = [r for r in t["S13"] if r["gene"] in names]
    out = []
    for g in sorted(genes, key=lambda x: x["gene"]):
        vs = [r for r in verdicts if r["gene"] == g["gene"]]
        c = tally(vs)
        n_eval = sum(c[v] for v in EVAL)
        n_dec = c["PASS"] + c["FAIL"]
        out.append(dict(
            gene=g["gene"], bio_tier=g["bio_tier"],
            intervention_direction=g["intervention_direction"],
            screen_effect_direction=g["screen_effect_direction"],
            in_strict_convergence="META_CONVERGENT" in g["sources"],
            n_holdout_rows=len(vs), n_evaluable=n_eval,
            n_pass=c["PASS"], n_fail=c["FAIL"], n_cb=c["CONTEXT_BOUNDARY"],
            n_xpath=c["NOT_EVALUABLE_XPATH"] + c["PASS_XPATH"] + c["XPATH_REVERSED"],
            verdicts_compact=fmt(c)))
    return genes, verdicts, out


def print_module(title, annotation, t, outdir, tsv_name):
    genes, verdicts, out = module_rows(t, annotation)
    tot = collections.Counter(r["verdict"] for r in verdicts)
    n_eval = sum(tot[v] for v in EVAL)
    n_pass, n_fail, n_cb = tot["PASS"], tot["FAIL"], tot["CONTEXT_BOUNDARY"]
    print(f"\n=== {title} ===")
    print(f"filter: S12.convergent_module_memberships contains {annotation!r}")
    print(f"        S13.gene in that set")
    print(f"genes retrieved: {len(genes)}; holdout rows: {len(verdicts)}")
    print(f"{'gene':<10} {'tier':<12} {'evaluable':>9} {'PASS':>5} {'FAIL':>5} {'CB':>4}  verdicts")
    for r in out:
        print(f"{r['gene']:<10} {r['bio_tier']:<12} {r['n_evaluable']:>9}"
              f" {r['n_pass']:>5} {r['n_fail']:>5} {r['n_cb']:>4}  {r['verdicts_compact']}")
    print(f"module total: evaluable={n_eval} decisive={n_pass + n_fail}"
          f" PASS={n_pass} FAIL={n_fail} CB={n_cb} XPATH={tot['NOT_EVALUABLE_XPATH'] + tot['PASS_XPATH'] + tot['XPATH_REVERSED']}")
    print(f"yield = PASS/evaluable = {n_pass}/{n_eval} = {100.0 * n_pass / n_eval:.1f}%"
          f" (descriptive, context-stratified denominator)")
    by_h = collections.Counter((r["holdout_id"], r["verdict"]) for r in verdicts)
    print("by holdout:")
    for (h, v), n in sorted(by_h.items()):
        print(f"  {h:<16} {v:<20} {n}")
    write_tsv(Path(outdir) / tsv_name, out, list(out[0]))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--zip", required=True, help="released Zenodo archive")
    ap.add_argument("--outdir", default=".", help="where to write example TSVs")
    a = ap.parse_args()
    Path(a.outdir).mkdir(parents=True, exist_ok=True)
    t = load(a.zip)
    use_case_1_ace2(t, a.outdir)
    print_module("USE CASE 2: heparan-sulfate biosynthesis module",
                 "CURATED:heparan-sulfate biosynthesis", t, a.outdir,
                 "USE_CASE_2_HS_MODULE.tsv")
    print_module("USE CASE 3: V-ATPase proton pump module",
                 "CURATED:V-ATPase proton pump", t, a.outdir,
                 "USE_CASE_3_VATPASE_MODULE.tsv")


if __name__ == "__main__":
    if hasattr(sys.stdout, "reconfigure"):
        sys.stdout.reconfigure(encoding="utf-8", errors="replace")
    main()
