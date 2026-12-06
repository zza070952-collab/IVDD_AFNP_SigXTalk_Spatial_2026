# Reviewer 6 analysis and plotting code

This directory contains the Reviewer 6 analyses, plotting scripts and selected computational summaries for the [IVDD project](https://github.com/zza070952-collab/IVDD_AFNP_SigXTalk_Spatial_2026). The repository’s existing rights notice applies. No third-party implementation, expression matrix, microscopy image, fitted model, private log or experimental measurements are included. Check the access and reuse terms of each external dependency and dataset.

## Verification and plotting

From the repository root, enter `reviewer6` and run `python verify.py`. This uses the standard library only. It checks file hashes, Python syntax, frozen gene ranks, summaries A–E and the ten fixed-effect planning scenarios for F. The six numbered directories contain source scripts, reference summaries, or both. A and B share code. The inputs for S4 through S7 are study-derived summaries and contain study donor labels or public accession numbers where needed for plotting. The reference values preserve NA and results that changed under stricter settings.

Run `python verify.py --plots` with pandas, NumPy, Matplotlib, Pillow and PyMuPDF to test the S4–S7 PDF, SVG, PNG and TIFF exports in a temporary copy. This does not invoke R, inspect private inputs or run any fit. For persistent output, copy the archive contents to a new directory and run the individual plot commands below. Plotting libraries and text fonts can affect file bytes and spacing.

```bash
(cd 01_score_concordance && python scripts/plot_S4.py)
(cd 03_cellchat_lodo && python scripts/plot_S5.py)
(cd 04_sigxtalk_grid && python scripts/plot_s6.py)
python scripts/plot_depth.py
```

S4 and S5 go to their respective `figures` folders, S6 to its task folder and S7 plus the Figure 5E panel to `07_figures`. Figure 5E also writes a panel source table. Use a working copy to preserve the frozen checksums.

## Data dependencies

Use the [cited project revision](https://github.com/zza070952-collab/IVDD_AFNP_SigXTalk_Spatial_2026/tree/6982bc9411892f098998433b8afcc2f44086ef5d) for historical provenance and the [later project snapshot](https://github.com/zza070952-collab/IVDD_AFNP_SigXTalk_Spatial_2026/tree/e4a211f4da17b0f98d66f7ac16997db358ab5f12) for additional authoring scripts. The latter contains sample manifests in `resources/metadata`, frozen membership and ROI files in `configs`, and separate guides for human and spatial analyses. Neither revision supplies the local revision caches. Install [SigXTalk](https://github.com/LithiumHou/SigXTalk/tree/4d8055c6c9539ff9e6875d0e731d933cb2dd69f9) and CellChat separately. Their versions and the study parameters are recorded in `config/run_settings.json`. This file documents the actual environments and fixed defaults. It is not a solver lockfile.

| Source | Public starting material | Additional inputs needed for the recorded revision |
|---|---|---|
| [GSE230808](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE230808) | Integer count matrices, feature and barcode files | Original selected cells, identities, scores, eligible donor pairing, selected targets, full CellChat and HGNN outputs, unfiltered positive PRS cache and reference tables |
| [GSE165722](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE165722) | Processed expression files named counts.tsv.gz | Lossless sparse caches, original QC labels, alias mappings, scores and donor summaries |
| [GSE287499](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE287499) | Source data for two capture areas | Original 48-µm integer count aggregates, fixed core ROIs, species mapping and historical single-draw reference tables |
| Private experimental records | None bundled | Both independent workbook inputs with source row links and the frozen statistics sheet |

Use the GEO supplementary-file links and the original repository's sample manifests. GEO alone cannot recreate the private cache layout, trained outputs or historical reference files. Obtain matching authorised copies of these inputs and original project wrappers from the study owner. Displayed cohort scores are comparable by rank within each cohort only. The full triplet and individual-cell tables are outside this package. A public archive for those derived data has not been assigned.

`config/external_inputs.tsv` records original input sizes and hashes with symbolic roots. CACHE is the parent of the three input folders listed below, RUN is the new working copy, PYLIB and RLIB refer to matching package installations. The list excludes private assay files and operator logs. The complete D audit also checks the historical project's own runtime manifest and its files. Those records must remain with the original cached project. Use the original numerical configurations unchanged. The only adjustments in this package are path resolution, environment selection, a threshold label and removal of two hardcoded assay benchmarks. F still verifies the original numeric statistics sheet row by row. The calculations and filtering rules have not been changed.

## Optional rerun from authorised caches

These commands illustrate the recorded workflow. They require the original prepared inputs and separate environments. They were **not** rerun end to end during release preparation. Use a fresh private working copy. Its results and runtime logs may contain cell-level or experimental data. Do not publish the working copy.

Supply `IVDD_CACHE_ROOT` as a full path to the parent of these original folders. Only panel reference tables are needed in the third folder.

- `IVDD_CROSSCOHORT_SIGXTALK_SPATIAL_FCDB_V2`
- `IVDD_FCDB_OFFICIAL_SIGXTALK_REPRO_20261022`
- `IVDD_FCDB_MANUSCRIPT_V4_20261024/03_tables/communication_spatial`

Supply `PY` as the Python executable for numerical analysis, and set `O` to the second project folder. Work from the root of the fresh copy. Run A/B with the UCell R installation on PATH. C/D use the project's isolated SigXTalkR environment.

```bash
export O="$IVDD_CACHE_ROOT/IVDD_FCDB_OFFICIAL_SIGXTALK_REPRO_20261022"
export PYTHONDONTWRITEBYTECODE=1
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
export LANG=en_US.UTF-8
```

### A and B · Fixed GEP2 and annotation

The five ordered 25-gene lists are in `config/frozen_programs.tsv`. Preserve original cell labels, gene order, collapsed duplicate symbols and the CCN2/CTGF mapping. Absent genes stay absent. A discovery matrix triplet can be placed under `01_score_concordance/inputs/<GSM>` if absent from the original cache. Place the matching frozen [HGNC complete set](https://storage.googleapis.com/public-download-files/hgnc/tsv/tsv/hgnc_complete_set.txt) in `01_score_concordance/inputs`. Check its hash as the live file can change. The Tu matrices contain processed expression. No cNMF refitting or new target selection is performed.

```bash
(cd 01_score_concordance &&
 "$PY" scripts/verify_tu.py &&
 bash scripts/run.sh Swahn &&
 bash scripts/run.sh Tu &&
 bash scripts/run.sh summary)
```

### C · CellChat

The full pooled run and six overlapping donor omissions preserve the original cell IDs and labels. Every run repeats interaction screening and inference. Returned records require probability > 0 and algorithm-derived P < 1. The P < 0.05 count is separate. P is an algorithm output without a donor-level test or FDR interpretation.

```bash
export PATH="$O/envs/sigxtalk_r/bin:$PATH"
export R_LIBS_USER="$O/envs/sigxtalk_r/lib/R/library"
(cd 03_cellchat_lodo && Rscript scripts/cellchat.R "$O" "$PWD" && "$PY" scripts/summarize.py)
```

### D · SigXTalk

Use the original 245,435 unique PA rows and the positive PRS cache at PA > 0.75. The two other cutoffs require new forests. Run the fits sequentially because each retains thousands of forest objects in memory. The pair seed depends on the order of the SSC–target pair in the candidate list. A change of cutoff can change that index. At each PA setting, the strict relative-max filter follows gene exclusions. The official triplet shares use target and receptor PRS sums in each supplied set.

```bash
(cd 04_sigxtalk_grid &&
 bash scripts/run_grid.sh baseline &&
 bash scripts/run_grid.sh fit 0.5 &&
 bash scripts/run_grid.sh fit 0.9 &&
 bash scripts/run_grid.sh metrics 0.5 &&
 bash scripts/run_grid.sh metrics 0.9 &&
 bash scripts/run_grid.sh collect)
```

After successful fitting, skip the corresponding fit command to resume from its RDS. No additional HGNN training is required. The output describes one pooled receptor–SSC–target model and cannot establish ligand-specific or donor-specific regulation.

### E · Spatial depth

```bash
"$PY" scripts/depth.py "$IVDD_CACHE_ROOT" 05_spatial_depth
```

The 100 integer seeds and the four target depths are in `05_spatial_depth/seed_manifest.tsv`. Comparisons use identical original and sampled bin sets at each depth. The main result requires at least three eligible structures per capture. NA denotes an ineligible comparison. Random draws provide technical variability only.

### F · Private records and planning

Set `CLEAN_BOOK` and `SOURCE_BOOK` to the original cleaned supplementary workbook and the underlying source workbook. Only the prespecified fixed-effect planning scenarios are bundled. The script requires both actual workbooks even if only the empirical planning analysis is desired. It does not manufacture measurements or infer experimental authenticity.

```bash
python scripts/experiment.py "$CLEAN_BOOK" "$SOURCE_BOOK" 06_experiment_power
python scripts/plot_experiment.py
```

The second command creates S8 and the earlier revision layout of Figure 6. The final main layouts use the separate scripts below. Assay batches and technical wells are distinct units. The sample-size calculations address individual contrasts in future studies of the same batch design.

## Final main figures

The scripts in `main` redraw Figures 1–6. Supply `MAIN_INPUTS` pointing to an authorised set of the original `tables` and `images` subfolders. Supply `NEW_EXPORT` pointing to a new empty folder. See `config/main_inputs.tsv` for the expected filenames. H&E assets and batch-level inputs are intentionally absent.

```bash
python main/plot_main.py --source "$MAIN_INPUTS" --out "$NEW_EXPORT"
```

Use `--figures 1234` for a subset and `--preview` for lower-resolution checks. The earlier supplementary figures S1–S3 belong to the original archive. The publication figures and original caches are external. A full rerun from raw data was not tested for this release.
