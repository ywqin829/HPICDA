#!/usr/bin/env python3
"""Independent acceptance check for the HPICDA v1.2.0 data archive.

Reads only the released zip. Recomputes the headline counts reported in the
manuscript, verifies the primary key of the call table, re-runs the three
packaged queries and compares their output with S22a-S22c. Exits non-zero on
any mismatch.

    python acceptance_check.py --zip HPICDA_data_v1.2.0.zip --outdir acceptance_out

Standard library only (Python 3.9+).
"""
from __future__ import annotations

import argparse
import collections
import csv
import gzip
import io
import subprocess
import sys
import zipfile
from pathlib import Path

EVAL = {"PASS", "FAIL", "CONTEXT_BOUNDARY"}
FUNC = {"CDEP_PATHOGEN_EXPLOITED", "CDEP_HOST_PROTECTIVE", "SIGNAL_STATE_ALTERING"}
BF = {"BASELINE_FITNESS_CONFOUNDED"}


def read_tsv(z, name):
    with io.TextIOWrapper(z.open(name), encoding="utf-8", errors="replace") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def iter_gz(z, name):
    with gzip.GzipFile(fileobj=z.open(name)) as gz:
        f = io.TextIOWrapper(gz, encoding="utf-8", errors="replace")
        yield from csv.DictReader(f, delimiter="\t")


def i(x):
    return int(x) if x not in ("", None, "NA") else 0


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--zip", required=True)
    ap.add_argument("--outdir", default="acceptance_out")
    a = ap.parse_args()

    outdir = Path(a.outdir)
    outdir.mkdir(parents=True, exist_ok=True)
    z = zipfile.ZipFile(a.zip)

    failures = []
    checks = 0

    def check(label, got, want, brief=False):
        nonlocal checks
        checks += 1
        ok = got == want
        shown = got
        if brief and isinstance(got, list):
            shown = f"{len(got)} rows" + (" (content matched)" if ok else " (content differs)")
        print(f"[{'PASS' if ok else 'FAIL'}] {label}: {shown}" + ("" if ok else f" (expected {want})"))
        if not ok:
            failures.append(label)

    # ---- S1: registry accounting ----------------------------------------
    s1 = read_tsv(z, "tables/S1_screen_audit.tsv")
    check("S1 screen-estimand entries", len(s1), 53)
    check("S1 distinct screens", len({r["screen_id"] for r in s1}), 52)
    check("S1 entries marked holdout_locked", sum(1 for r in s1 if r["holdout_role"] == "holdout_locked"), 12)
    check("S1 entries marked context", sum(1 for r in s1 if r["holdout_role"] == "context"), 2)

    # ---- S5: call table -------------------------------------------------
    n = 0
    keys = set()
    pairs = set()
    genes = set()
    screens = set()
    calls = collections.Counter()
    pair_sub = collections.Counter()
    tag_records = collections.Counter()
    screen_pathogen = collections.Counter()
    for r in iter_gz(z, "tables/S5_per_screen_calls.tsv.gz"):
        n += 1
        screen_pathogen[(r["screen_id"], r["pathogen"])] += 1
        k = (r["gene"], r["screen_id"], r["subcontrast"])
        if k in keys:
            failures.append(f"duplicate S5 primary key {k}")
            break
        keys.add(k)
        pair = (r["gene"], r["screen_id"])
        pairs.add(pair)
        pair_sub[pair] += 1
        genes.add(r["gene"])
        screens.add(r["screen_id"])
        calls[r["call"]] += 1
        tag_records[(r["pathogen"], r["track"])] += 1

    check("S5 records", n, 852216)
    check("S5 unique primary keys", len(keys), 852216)
    check("S5 gene x screen pairs", len(pairs), 736320)
    check("S5 pairs with 2-4 subcontrasts", sum(1 for v in pair_sub.values() if 2 <= v <= 4), 78482)
    check("S5 genes", len(genes), 29180)
    check("S5 screens", len(screens), 39)
    check("S5 CDEP_PATHOGEN_EXPLOITED", calls["CDEP_PATHOGEN_EXPLOITED"], 4168)
    check("S5 CDEP_HOST_PROTECTIVE", calls["CDEP_HOST_PROTECTIVE"], 2915)
    check("S5 SIGNAL_STATE_ALTERING", calls["SIGNAL_STATE_ALTERING"], 682)
    check("S5 BASELINE_FITNESS_CONFOUNDED", calls["BASELINE_FITNESS_CONFOUNDED"], 671)
    check("S5 TOXIN_SPECIFIC", calls["TOXIN_SPECIFIC"], 1)
    check("S5 UNAVAILABLE", calls["UNAVAILABLE"], 19108)
    check("S5 NO_FUNCTIONAL_SIGNAL", calls["NO_FUNCTIONAL_SIGNAL"], 824671)
    check("functional or baseline-fitness calls", sum(calls[k] for k in FUNC | BF), 8436)
    check("directional functional records", sum(calls[k] for k in FUNC), 7765)
    check("SARS-CoV-2 Track B records", tag_records[("SARS-CoV-2", "B")], 438690)
    check("SARS-CoV-2 screens", sum(1 for (s, p) in screen_pathogen if p == "SARS-CoV-2"), 29)
    check("Influenza screens", sum(1 for (s, p) in screen_pathogen if p == "Influenza"), 6)
    check("RSV screens", sum(1 for (s, p) in screen_pathogen if p == "RSV"), 2)

    # ---- S12: candidates ------------------------------------------------
    s12 = read_tsv(z, "tables/S12_frozen_candidates.tsv")
    check("S12 candidates", len(s12), 353)
    check("S12 Bio-Tier 2", sum(1 for r in s12 if r["bio_tier"] == "Bio-Tier 2"), 12)
    check("S12 Tier 1-2 rubric", sum(1 for r in s12 if r["hg3_tier"] in ("Tier1", "Tier2")), 267)
    check("S12 with DepMap value", sum(1 for r in s12 if r["min_baseline_chronos"] not in ("", "NA")), 343)

    # ---- S13: holdout verdicts -----------------------------------------
    s13 = read_tsv(z, "tables/S13_holdout_verdicts.tsv")
    ev = [r for r in s13 if r["same_pathogen"] == "True" and r["verdict"] in EVAL]
    fail = [r for r in ev if r["verdict"] == "FAIL"]
    cb = [r for r in ev if r["verdict"] == "CONTEXT_BOUNDARY"]
    pas = [r for r in ev if r["verdict"] == "PASS"]
    check("S13 rows", len(s13), 1985)
    check("evaluable same-pathogen pairs", len(ev), 654)
    check("PASS", len(pas), 55)
    check("FAIL", len(fail), 81)
    check("CONTEXT_BOUNDARY", len(cb), 518)
    check("evaluable genes", len({r["gene"] for r in ev}), 333)
    check("FAIL reversed-only", sum(1 for r in fail if i(r["n_reversed"]) > 0 and i(r["n_concordant"]) == 0), 20)
    check("FAIL no reported hit", sum(1 for r in fail if i(r["n_reversed"]) == 0 and i(r["n_concordant"]) == 0), 61)
    check("PASS with a reversal", sum(1 for r in pas if i(r["n_reversed"]) > 0), 0)
    check("unsigned hits anywhere", sum(i(r["n_hit_unsigned"]) for r in s13), 0)
    check("CONTEXT_BOUNDARY with any hit", sum(1 for r in cb if i(r["n_reversed"]) + i(r["n_concordant"]) > 0), 0)
    check("SC2-01 PASS", sum(1 for r in pas if r["holdout_id"] == "HO-V-SC2-01"), 28)
    check("SC2-02 evaluable pairs", sum(1 for r in ev if r["holdout_id"] == "HO-V-SC2-02"), 328)

    # ---- coverage -------------------------------------------------------
    s13c = read_tsv(z, "tables/S13c_coverage_registry.tsv")
    s13d = read_tsv(z, "tables/S13d_unmeasured_pairs.tsv")
    check("S13c holdouts", len(s13c), 7)
    check("S13d absent pairs", len(s13d), 486)
    check("S13d unknown coverage", sum(1 for r in s13d if r["coverage_status"] == "UNKNOWN_COVERAGE"), 415)
    check("S13d absent from full deposit", sum(1 for r in s13d if r["coverage_status"] == "ABSENT_FROM_RESULT_DEPOSIT"), 71)

    # ---- S22: packaged queries, re-run and compare -----------------------
    here = Path(__file__).resolve().parent
    runner = next(
        (p for p in (here / "code" / "resource_query_examples.py", here / "resource_query_examples.py") if p.exists()),
        here / "code" / "resource_query_examples.py",
    )
    if not runner.exists():
        failures.append(f"query runner not found next to acceptance_check.py: {runner}")
    else:
        dest = outdir / "queries"
        subprocess.run([sys.executable, str(runner), "--zip", a.zip, "--outdir", str(dest)], check=True)
        for gen, rel in (
            ("USE_CASE_1_ACE2.tsv", "tables/S22a_use_case_ACE2.tsv"),
            ("USE_CASE_2_HS_MODULE.tsv", "tables/S22b_use_case_HS_module.tsv"),
            ("USE_CASE_3_VATPASE_MODULE.tsv", "tables/S22c_use_case_VATPASE_module.tsv"),
        ):
            with open(dest / gen, encoding="utf-8", errors="replace") as f:
                got = list(csv.DictReader(f, delimiter="\t"))
            want = read_tsv(z, rel)
            key = lambda r: tuple(sorted(r.items()))
            check(f"{gen} matches {Path(rel).name}", sorted(map(key, got)), sorted(map(key, want)), brief=True)

    s22a = read_tsv(z, "tables/S22a_use_case_ACE2.tsv")
    disc = [r for r in s22a if r["kind"] == "discovery"]
    check("ACE2 discovery calls", len(disc), 42)
    check("ACE2 pathogen-exploited calls", sum(1 for r in disc if r["call"] == "CDEP_PATHOGEN_EXPLOITED"), 18)
    check("ACE2 no-signal calls", sum(1 for r in disc if r["call"] == "NO_FUNCTIONAL_SIGNAL"), 23)
    check("ACE2 unavailable calls", sum(1 for r in disc if r["call"] == "UNAVAILABLE"), 1)

    print()
    if failures:
        print(f"FAILED: {len(failures)} of {checks} checks")
        for f in failures:
            print("  -", f)
        sys.exit(1)
    print(f"PASS: all {checks} checks")


if __name__ == "__main__":
    if hasattr(sys.stdout, "reconfigure"):
        sys.stdout.reconfigure(encoding="utf-8", errors="replace")
    main()
