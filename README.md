# LINC03040 / C6orf223 — reproducible liver-fibrosis analyses

**Status: GitHub upload candidate. Integrated run passed on investigator Mac on 2026-11-02 (4/4 modules); independent clean-machine validation and public release review remain pending.**

This repository integrates the actual Python scripts used in the user's successful local reconstructions (bulk: Cell 54; bootstrap: Cell 55; PyDESeq2: Cell 57; single-cell: Cell 62). **The individual analyses were run on the researcher's Mac and their target-level outputs matched historical results.** The integrated runner was executed on the investigator workstation using the source matrices, with all four stages reporting PASS. This does not establish independent clean-machine validation.

## Main question and scope

LINC03040/C6orf223 (Ensembl ENSG00000181577; Entrez 221416) association with histological fibrosis stage in three independent bulk liver cohorts and single-cell distribution across annotated liver populations. Reproduction begins at **source expression/count matrices**, not FASTQ/read mapping. Original published cluster/lineage annotations are reused; *no independent cell QC or de novo annotation* is claimed.

## Quick start (Mac/Linux, Python 3.13 recommended)

```bash
python3 -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements.txt
python scripts/run_all.py --project ~/Documents/LINC03040_fibrosis
python scripts/check_results.py --project ~/Documents/LINC03040_fibrosis
```

`run_all.py` runs correlation, 5,000 paired bootstrap resamples per bulk cohort, three DE contrasts with PyDESeq2, and single-cell target reconstruction. DE is memory/time intensive; run modules individually if necessary:

```bash
python scripts/run_all.py --project ~/Documents/LINC03040_fibrosis --steps bulk bootstrap singlecell
python scripts/run_de_reconstruction.py --project ~/Documents/LINC03040_fibrosis --only 135251_full
python scripts/run_de_reconstruction.py --project ~/Documents/LINC03040_fibrosis --only 135251_disease_only
python scripts/run_de_reconstruction.py --project ~/Documents/LINC03040_fibrosis --only 162694
```

All analyses run read-only on the original data files. Scripts write new audit results under the *external data project* `results/reproducibility_audit/`. The DE runner writes separately to `de_v5`. Logs and report from the new integrated runner appear under `integrated_v1/`.

## Inputs

The project root passed as `--project` should contain these original GEO-derived files plus historical reference result files. See [DATA_PROVENANCE.md](DATA_PROVENANCE.md) and the scripts for exact filenames. We do **not** distribute full GEO matrices through GitHub.

- `data/processed/GSE135251/GSE135251_counts_matrix.npz` + `GSE135251_metadata_clean.csv`.
- `data/raw/GSE162694_raw_counts.csv.gz` + `data/processed/GSE162694_metadata_aligned.csv`.
- `data/raw/GSE130970_all_sample_salmon_tximport_TPM_entrez_gene_ID.csv` + `data/processed/GSE130970_metadata_aligned.csv`.
- `data/raw/GSE124395/GSE124395_Normalhumanlivercellatlasdata.txt.gz` + `GSE124395_clusterpartition.txt.gz`.
- `data/raw/GSE136103/` twenty GSM4041150–GSM4041169 triples `*_matrix.mtx.gz`, `*_genes.tsv.gz`, `*_barcodes.tsv.gz`, and `data/processed/GSE136103_cell_metadata.csv`.
- Under `results/`: historical DE reference tables and `LINC03040_three_cohort_bootstrap_summary.csv`, produced by earlier analysis. These are reference checks, not inputs to re-estimate model coefficients.

## Verified outcomes from individual stages

| Evidence | Reconstructed target result | Caveat |
|---|---|---|
| GSE135251 | disease-only n=206, Spearman ρ=0.435994 | bootstrap with fixed size factors |
| GSE162694 | staged n=112, Spearman ρ=0.264227 | association weakens after F4 removal |
| GSE130970 | n=78, Spearman ρ=0.431426 | TPM rather than median-ratio counts |
| DE GSE135251 full | F4 vs F0 log₂FC 4.212727 | n=60, design `~condition` |
| DE GSE135251 disease-only | log₂FC 4.146371 | n=52, design `~condition` |
| DE GSE162694 | log₂FC 2.622816 | n=47, design `~age_centered + sex + condition` |
| GSE124395 | positive 28/1022 biliary vs 1/9350 other cells | cluster IDs 4,7,24,39 assumed from prior mapping; Fisher cell-level |
| GSE136103 | 84/3369 cholangiocytes, permutation p=0.658730 | 9 evaluable donors, original lineage annotations |

## Repository contents

- `src/`: bulk loading and fixed median-ratio target normalization.
- `scripts/`: original successful reconstruction scripts + new `run_all.py` + `check_results.py`.
- `notebooks/`: curated historical research notebooks; **not** the primary execution path. Some exploratory notebook cells may require additional datasets, packages, or local files.
- `scripts/recovered_history/`: provenance-only historic code excerpts, **not** entrypoints.
- `validation_reference/`: small audit reports exported from successful Mac runs (not standalone raw data).
- `tests/`: lightweight smoke/unit tests for normalization and runner CLI.

## Known limitations and required release work

- Original cell classification and GSE124395 cluster labels remain source-derived assumptions and need citation/source mapping confirmation.
- Cell-level Fisher test is pseudoreplicated at the biological-donor level and cannot establish a donor-level effect.
- No clinical diagnostic prospective validation, mechanism, transcript function, or causal inference is established.
- `check_results.py` verifies selected target-level criteria; does not assert genome-wide DE parity, FASTQ-to-count reproduction, or de novo single-cell classification.
- No production-ready automated manuscript figure/table generation has been integrated or verified. The curated notebooks and existing figure packages are research artefacts, not a certified one-command plotting pipeline.
- The compiled repository has not yet been run end-to-end on the original large matrices inside this packaging environment.

See [RELEASE_CHECKLIST.md](RELEASE_CHECKLIST.md).

## Publication generator add-on (v2; separate validation gate)

After the four computation stages have passed, create **new audit-grounded** figures and tables from the latest run:

```bash
python3 scripts/build_publication.py --project ~/Documents/LINC03040_fibrosis
```

Outputs are written to `results/reproducibility_audit/publication_v2/` in the local data project: four figures as PNG+PDF and six CSV tables, a provenance manifest with SHA-256 for each source audit, and notes. This is *not* automatic regeneration of every legacy manuscript figure, nor proof the manuscript DOCX agrees with generated assets. Do **not** run it against the included `examples/` directly: the code intentionally requires fresh pipeline output paths.

Run repository scan before making the code public:

```bash
python3 scripts/release_audit.py
```

Read `PUBLICATION_ALIGNMENT.md` and `RELEASE_CHECKLIST.md` before submission. **Publication is not yet authorized/complete.** The repository contains curated historical notebook output; manually review its provenance and private path references before GitHub upload.
