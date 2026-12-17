# TPHP

This repository contains the core analysis code for the TPHP project. The associated study, **“[Spatial distribution of the proteome in the human body and in cancers](https://www.nature.com/articles/s41586-026-10660-y)”**, has been published in *Nature*. Using data-independent acquisition mass spectrometry, the study quantified 13,609 proteins across 2,856 samples, covering 58 major tissue types, 251 tissue subtypes and 25 cancer types, thereby establishing a spatially resolved quantitative landscape of the human proteome in healthy, developmental and cancer states.

<img width="1472" height="1101" alt="image" src="https://github.com/user-attachments/assets/eec3a145-0a50-4bb6-97c1-507806831897" />

The dataset can be interactively explored through the **[ProteinTalks database](https://db.prottalks.com/)**.

<img width="2509" height="1087" alt="image" src="https://github.com/user-attachments/assets/fd523db4-3d09-453b-86f8-fe59fa0007a6" />


The code is the repository performs per-cancer, per-protein tumor versus paired non-tumor comparisons using linear mixed-effects regression, enabling systematic analysis of oncogenic proteome changes across tissues. Results are exported as RDS objects for downstream statistical analysis, visualization and integration with the public proteome database.

## Example data

Example input and result files are **not** stored in this GitHub repository. Please download them from our Google Drive shared folder and place them at the paths below.

Sharing link: [https://drive.google.com/drive/folders/1E_uaQV4j9Hx0O3pHFOpyMZ_rWcSNLvP6](https://drive.google.com/drive/folders/1E_uaQV4j9Hx0O3pHFOpyMZ_rWcSNLvP6)

| File | Place at |
| --- | --- |
| `tumor_compare_data.parquet` | `data/tumor_compare_data.parquet` |
| `compare_report_output.rds` | `output/compare_report_output.rds` |

See `data/README.md` and `output/README.md`.

## Repository layout

- `tumor_dysregulation_analysis.R` — main analysis script
- `data/tumor_compare_data.parquet` — input table (paired tumor/non-tumor; download from Google Drive)
- `output/compare_report_output.rds` — main result (download from Google Drive, or regenerate by running the script)
- `output/package_versions.txt` — R and package versions used


# 1. System requirements

## 1.1 Operating systems

The workflow is expected to run on every common desktop/server platforms that support R. The test environment is on Windows 11 x64 system.

## 1.2 Software dependencies

### Required

- R (recommended R 4.0+)
- CRAN packages
  - `tidyverse`
  - `arrow`
  - `lme4`
  - `lmerTest`
  - `plyr`

Exact tested version recorded in `output/package_versions.txt`

## 1.3 Hardware

- CPU-only execution (no GPU required)
- Recommended RAM: ≥8 GB (larger datasets may require more)
- No required non-standard hardware


# 2. Installation guide

## 2.1 Get the code

```bash
git clone <REPO_URL>
cd <REPO_DIR>
```

## 2.2 Install R

Install R for the operating system from [CRAN](https://cran.r-project.org/bin/windows/base/).

Optionally, install packages manually:

```r
install.packages(c("tidyverse","arrow","lmerTest","lme4"))
```

This project is script-based, and no software installation step is required beyond installing dependencies.

# 3. Demo

## Quick start

Download `tumor_compare_data.parquet` from the Google Drive link above into `data/`, then from the repository root:

```bash
Rscript tumor_dysregulation_analysis.R
```

## 3.1 Input files

Default input path (download from Google Drive; see **Example data**):

- `data/tumor_compare_data.parquet`

## 3.2 Expected output files

After a successful run, the script writes (or you may download the precomputed file from Google Drive):

- `output/compare_report_output.rds`

  An R list `DEA` with:

  - `DEA$Diff.report`: full per-(cancer, protein) model results
  - `DEA$Diff.report.filter`: filtered results using `Hedges'g >= 0.5` and `p_adj_BH < 0.05`

- `output/package_versions.txt` 
  R version and package versions used.

## 3.3 Expected runtime

Runtime scales primarily with the number of model fits, i.e.,
 *cancer types × proteins × samples*.

As a rough guide, on a standard desktop CPU (8–16 threads, 16–32 GB RAM), throughput is ~25 model fits per second, corresponding to **< 10 minutes per cancer type** under typical settings.


# 4. Instructions

## 4.1 Input data format

The script expects a Parquet table with metadata columns:

- `patient_ID` (string)
- `sample_type` (must include `NT` for non-tumor and `T` for tumor)
- `cancer_abbr` (string)
- `cancer_subtype` (string; may be constant within a subset)
- `Gender` (categorical)
- `Age` (integer-like)
- `Dataset` (categorical)

All remaining columns are treated as numeric features (proteins).


## 4.2 What the script does

For each `cancer_abbr` and each `protein`, the script fits a mixed-effects model:

- `value ~ 1 + sample_type + (optional covariates) + (1 | patient_ID)`

Optional covariates among `{cancer_subtype, Gender, Age_c, Dataset}` are included only when estimable within the cancer/protein subset.

The reported tumor effect is the fixed-effect coefficient for `sample_typeT`.

## 4.3 Output columns

Each row in `DEA$Diff.report` corresponds to one (cancer, protein) fit and includes:

- `effect`, `se`, `t`
- `df`(degree of freedom)
- `p`, `p_adj_BH` (p value)
- `sigma` (residual SD)
- `es_adj = effect / sigma` (standardized effect)
- `g_adj = J(df) * es_adj` (small-sample adjusted standardized effect)
- `formula` (the exact model formula used)
- `is_singular`, `re_var_patient` (fit diagnostics)



