# Salmonella AMR: resistome profiling and machine-learning prediction (One Health)

**Status: work in progress. Data curation, validation, the feature table, the evaluation design, the rule-based baseline, the machine-learning comparison and the host statistics are done. Figures and the report are next.**

## Goal
Compare a rule-based baseline (AMRFinderPlus genes and mutations) with machine-learning models for predicting antimicrobial resistance in *Salmonella enterica*, using public NCBI Pathogen Detection data, and test how well models trained on food, animal and environmental isolates transfer to human clinical isolates. Full plan: [`docs/00_project_charter.md`](docs/00_project_charter.md).

## Data
- Source: NCBI Pathogen Detection, Isolates Browser, *Salmonella enterica* isolates with laboratory antibiotic results (tetracycline, ampicillin, ceftriaxone; ciprofloxacin descriptive only).
- After curation: 9,783 isolates with a genome assembly (288 human clinical, 9,495 non-clinical); 9,242 form the primary dataset (one AMRFinderPlus software and database version).
- Antibiotic results are submitter-supplied and not vetted by NCBI beyond basic quality control. About 97% of isolates are from the USA, and the non-clinical group is mostly poultry.
- Exact queries, row counts and checksums: [`docs/data_provenance.md`](docs/data_provenance.md). Curation counts: [`reports/curation_report.md`](reports/curation_report.md).

## Validation done so far
Our own AMRFinderPlus run (software 4.2.7, database 2026-10-29.1) on 300 isolates gave the same set of resistance elements as NCBI's stored results for 295 of 300 isolates (98.3%). Details: [`reports/amrfinder_concordance.md`](reports/amrfinder_concordance.md).

## Findings so far
- A rule-based baseline (genes NCBI links to each antibiotic) predicts resistance very well for tetracycline, ampicillin and ceftriaxone (sensitivity 0.96-0.99, specificity at least 0.993; see `reports/baseline_report.md`).
- No machine-learning model beat the rules on any fair split. Of 36 comparisons (logistic regression, random forest, two gradient-boosting variants; three antibiotics; grouped cross-validation, human-isolate transfer, time), 27 were worse and 9 showed no clear difference. Tetracycline rules are essentially the ceiling.
- On human clinical isolates the models missed resistance caused by genes that were rare or absent in the training isolates (for example blaCTX-M-15), which the rules cover through NCBI's catalog.
- An unfair (random) split makes the models look nearly as good as the rules. Grouping by SNP cluster removes that illusion, which is why every reported result uses grouped, human-transfer or time splits.
- Resistance can partly be predicted from co-occurring genes alone (shortcut test), but this did not help beat the rules.
- Human clinical isolates are more often ampicillin-resistant than non-clinical isolates (47.8% vs 24.9%), and this is not explained by serotype. It is the one clear host signal, but it shrinks when only isolates from the same years are compared, and study cannot be separated from host (only 19 of 270 clinical isolates share a study with a non-clinical isolate). Tetracycline and ceftriaxone resistance show no clear difference.
Details and caveats: `reports/ml_report.md`, `reports/host_analysis_report.md` and `docs/feasibility_notes.md`.

## Workflow
![Workflow](docs/workflow_rulegraph.svg)

| Step | Script | Output |
|---|---|---|
| Log and check raw data | `00_log_data_provenance.py` | `docs/data_provenance.md` |
| Curate metadata and labels | `01_curate_metadata.py` | `data/processed/metadata_curated.tsv`, `reports/curation_report.md` |
| Pick a 300-isolate check subset | `02_select_subset.py` | `data/processed/subset_300.tsv` |
| Compare local AMRFinderPlus run with NCBI | `03_compare_amrfinder.py` | `reports/amrfinder_concordance.md` |
| Build the resistance-element table | `04_build_features.py` | `data/processed/features_presence.tsv`, `reports/feature_report.md` |
| Link elements to antibiotic classes (reference data, run once) | `05_map_elements_to_classes.py` | `config/element_classes.tsv`, `reports/element_class_report.md` |
| Rule-based baseline | `06_baseline_rules.py` | `reports/baseline_report.md` |
| Fixed evaluation splits | `07_make_splits.py` | `data/processed/splits.tsv`, `reports/splits_report.md` |
| Machine-learning models vs the baseline | `08_train_evaluate_models.py` | `reports/ml_report.md`, `data/processed/ml_metrics.tsv` |
| Clinical vs non-clinical statistics | `09_host_contrasts.py` | `reports/host_analysis_report.md`, `data/processed/host_contrasts.tsv` |

Downloading genomes and running AMRFinderPlus are separate, slower steps (`setup_wsl.sh`, `run_amrfinder_subset.sh`).

## How to reproduce
1. Clone this repository.
2. Download the six tables listed in `config/download_manifest.tsv` from the Isolates Browser (all columns ticked, tab-delimited) into `data/raw/`.
3. **Linux or WSL:**
   ```
   mamba env create -f envs/step4_amr.yml
   conda activate salmonella-amr-tools
   snakemake --cores 4
   ```
   (the machine-learning step takes several minutes)
   **Windows without WSL** (needs Python with pandas, numpy and pytest):
   ```
   python workflow/scripts/update_docs.py
   python workflow/scripts/02_select_subset.py
   ```
4. Baseline reference data (once, Linux or WSL, then on any system):
   ```
   bash workflow/scripts/fetch_catalog.sh
   python workflow/scripts/05_map_elements_to_classes.py
   ```
5. Optional local AMRFinderPlus check (Linux or WSL, needs internet, about an hour):
   ```
   bash workflow/scripts/setup_wsl.sh
   bash workflow/scripts/run_amrfinder_subset.sh full
   snakemake --cores 1 concordance_report
   ```
6. Run the tests: `python -m pytest -q tests`

Python 3.12 and AMRFinderPlus 4.2.7 are pinned in `envs/step4_amr.yml`; the exact version of every package from a tested install is recorded in `envs/salmonella-amr-tools.lock.yml`. The AMRFinderPlus database is downloaded at setup time and its version is written to `data/interim/amrfinder_local/versions.txt` and to the concordance report.

## Repository layout
| Folder | Purpose |
|---|---|
| `config/` | Workflow settings and the download manifest |
| `data/` | Raw, interim and processed data (not committed) |
| `workflow/` | Snakemake workflow and scripts |
| `tests/` | Automated tests |
| `reports/` | Auto-generated reports |
| `docs/` | Charter, feasibility notes, data log, workflow diagram |
| `envs/` | Environment files |
| `notebooks/`, `results/` | Reserved for analysis and figures |

## Known limitations
- Laboratory results are submitter-supplied; the test method is not in the table.
- Isolates are heavily clustered, so isolate counts overstate independent evidence. All validation will be grouped by SNP cluster.
- The human clinical group is small (ceftriaxone: 45 resistant isolates in the primary dataset) and concentrated: 222 of 270 clinical isolates come from one BioProject, so uncertainty will be wide and the human transfer test mostly reflects one collection.
- Data are mostly American, so conclusions apply to US surveillance data. The workflow is designed to be re-run on other data.

## Author
Rushabh Wakade

## License
MIT (see `LICENSE`).
