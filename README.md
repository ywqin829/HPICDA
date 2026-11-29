# HPICDA — Human Pulmonary Infection Conditional Dependency Atlas

Analysis code for the HPICDA resource manuscript: a baseline-fitness-aware
re-analysis of 39 CRISPR loss-of-function screens of human respiratory
infection, and an independent holdout adjudication of the candidates it
produces.

The resource is descriptive. Its central claims are:

1. An estimand-aware reconciliation of 39 screens into 852,216 gene × screen ×
   subcontrast records (736,320 gene × screen pairs), separated into
   conditional dependency, baseline-fitness confounding and signal-state
   alteration, annotated against DepMap 26Q1 baseline fitness, with a
   prospectively frozen set of 353 candidates.
2. Of 654 covered same-pathogen candidate × holdout pairs, 55 are concordant
   (8.41%), 81 fail (20 reversed-only, 61 context-matched non-hit) and 518 are
   context-boundary. `CONTEXT_BOUNDARY` exists only for mismatched-context
   non-hits, so the decisive subset is selected post-outcome and no replication
   probability is estimated.
3. Baseline-fitness confounding is visible in the atlas: 10.8% of
   pathogen-exploited and 17.0% of host-protective calls are baseline-essential
   (Chronos < −0.5), against 8.2% of no-functional-signal records.

No predictive-performance metric is reported. Gene-level AUROC values computed
during earlier revisions are retained only in the audit tables (S19–S21b) and
are withdrawn from the manuscript.

This repository contains **code only**. The data tables and the figures are
distributed separately (see below).

## Repository contents

```
scripts/       analysis pipeline, 01–64 plus the revision audit script 66
docs/          post-hoc module-specificity audit and decision record
R/             legacy figure scripts (seven-figure layout) + shared theme
runner/        checkpoint / pipeline driver (run_pipeline.py, PIPELINE_INDEX.yaml)
resource_query_examples.py   the three packaged queries (read the data release only)
acceptance_check.py          independent recomputation of every headline count
environment_lock.txt         pinned environment
```

## Data

The manuscript's supplementary tables, the audit registries and the three
packaged queries are archived as data release **v1.2.0** on Zenodo:

> **Zenodo data archive:** concept DOI [`10.5281/zenodo.23357806`](https://doi.org/10.5281/zenodo.23357806)

The archive (`HPICDA_data_v1.2.0.zip`) contains `tables/` — the source tables
S1–S22c, including the full `S5_per_screen_calls.tsv.gz` — plus `audit/` (the
change log and rule-audit registries), `code/resource_query_examples.py`,
`acceptance_check.py`, `TABLES_INDEX.md`/`.json` and `DATASET_MANIFEST.tsv`.

To run the queries and the acceptance check against the archive alone:

```bash
python code/resource_query_examples.py --zip HPICDA_data_v1.2.0.zip --outdir out
python acceptance_check.py --zip HPICDA_data_v1.2.0.zip --outdir acceptance_out
```

The acceptance check recomputes every headline count, verifies the S5 primary
key `(gene, screen_id, subcontrast)`, re-runs the three queries and compares
their output with S22a–S22c. It uses the Python 3 standard library only.

The pipeline's intermediate data are **not** bundled, here or on Zenodo: the
CRISPR screens (GEO), the DepMap 26Q1 release and the pharmacological resources
(ChEMBL / Open Targets / Orphanet) are external inputs, re-fetched by the
pipeline. See the manuscript Methods and `environment_lock.txt` for sources and
versions.

Every script resolves its working root from the `HPICDA_ROOT` environment
variable (default: the current directory), so point it at wherever you keep the
working tree:

```bash
export HPICDA_ROOT=/path/to/HPICDA        # bash
setx HPICDA_ROOT "D:\path\to\HPICDA"      # cmd (new shells)
```

## Requirements

- Python 3 (see `environment_lock.txt` for the pinned package versions)
- R ≥ 4.4 for `R/` (ggplot2, patchwork, data.table, ggrepel, svglite, ragg) and
  for `scripts/31_*.R`, `38_*.R`, `39_*.R`

## Running

```bash
python runner/run_pipeline.py --list      # list the 48 indexed steps and checkpoint state
python runner/run_pipeline.py --verify    # re-hash every checkpoint output
```

Reproducibility is staged, not single-shot: each stage is committed behind a
SHA-256 checkpoint and the full pipeline was never run end-to-end unattended.
That is stated in the manuscript as a limitation, not a defect.

The five figures in the current manuscript are generated from the released frozen
tables by a Python script archived with the manuscript package. The `R/` scripts
document the earlier seven-figure layout and are kept for provenance; they are not
the source of the five current figures.

The revision-stage analysis and packaging scripts are
`scripts/61_opportunity_balanced_benchmark.py` through
`scripts/64_build_combined_submission_pdf.py`. They use the same
`HPICDA_ROOT` convention as the rest of the pipeline.

`scripts/66_reaudit_module_holdout_specificity.py` records why the proposed
module-by-holdout specificity atlas was not added to the manuscript. The
original proposal counted non-evaluable cross-pathogen rows in its denominator;
the corrected within-holdout analysis does not survive multiplicity
correction.

The legacy `R/` scripts write PDFs to `25_manuscript_package/figures/`; run them
from the repository root (the shared theme is sourced as `R/hpicda_theme.R`).

## Citation

If you use this code, please cite the manuscript ("HPICDA: an evidence-aware atlas
of host-factor CRISPR screens in respiratory infection") and the Zenodo data
archive. See `CITATION.cff`.

## License

MIT (see `LICENSE`). The Zenodo data archive is released under CC BY 4.0.
