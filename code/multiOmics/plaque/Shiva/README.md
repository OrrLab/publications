# Plaque GeoMx multi-omics: code to reproduce the results

This folder has the R code behind:

> Xuehan Sun, Hannah R. Hudson, *et al.*
> *Spatial Multi-Omics Workflow and Analytical Guidelines for Alzheimer's
> Neuropathology.*

One script, `reproduce_pipeline.R`, takes the input Excel file and rebuilds all
the R results of the paper: protein QC and normalization, differential
expression (DE) of proteins and genes, and pathway analysis.

---

## What you need

- **R 4.5** (we used R 4.5.1 on macOS; Linux should work too).
- **An internet connection**, to download the input data, to install R
  packages (and pandoc, for the summary report, if your computer has none) and
  for the KEGG pathway analysis.
- **About 2 GB of free disk space**, mostly for R packages.
- **Time:** the pipeline takes about 12 minutes. The first run also installs
  the R packages it needs, which can take a while longer.

---

## Step by step

### Step 1. Get the code

Download the repository with git:

```bash
git clone https://github.com/OrrLab/publications.git
```

(Or download it as a ZIP file from GitHub and unzip it.)

**Keep the folder structure as it is.** The pipeline uses two folders of the
repository:

```
publications/
├── code/
│   ├── Shiva/utils/                    shared helper functions 
│   └── multiOmics/plaque/Shiva/        THIS folder: the pipeline
└── result/                             created by the pipeline: the results
```

In the rest of this guide, **"the pipeline folder"** means
`publications/code/multiOmics/plaque/Shiva`.

### Step 2. The input data (nothing to do)

The input is one Excel file, `GSE361338_Initial_Dataset_plaque.xlsx` (22 MB),
from GEO series
[GSE361338](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE361338). The
first task of the pipeline, `downloadGeo`, downloads it into the right folder
(and creates the folder) if it is not there yet, and checks that it is the
right file by its md5 checksum.

**If the download fails** (for example, while the GEO record is still
private), download the file in a web browser (reviewers: with the reviewer
token), put it in that folder yourself, and run the pipeline again:

```bash
cd publications/code/multiOmics/plaque/Shiva
mkdir -p data/multiomics/Plaque-Multiomic-Data
mv ~/Downloads/GSE361338_Initial_Dataset_plaque.xlsx data/multiomics/Plaque-Multiomic-Data/
```

**The GEO file has the plaque cohort only.** The tangle cohort will be added to
the GEO series later. Until then, every task skips the tangle cohort, so there
are no `tangle/` results, and the summary page says so.

### Step 3. Run the pipeline

In a terminal, from the pipeline folder:

```bash
cd publications/code/multiOmics/plaque/Shiva
Rscript reproduce_pipeline.R
```

Or, in R (or RStudio) started in the pipeline folder:

```r
source("reproduce_pipeline.R")
```

The first time, it installs the R packages it needs that you do not have yet
(from CRAN and Bioconductor). Then it runs 12 steps (we call them tasks) one
after another, and prints its progress. It does not ask you anything. At the end you see:

```
Done in 12 mins. Results: .../publications/result/plaque/2026-12-08_reproduce_Sun
```

### Step 4. Look at the results

**Start with the summary page**,
`publications/result/plaque/2026-12-08_reproduce_Sun/summaryReport/summary_report.html`
(open it in a web browser).
It explains the pipeline and the data, and shows the main results. Making it
needs the program pandoc. RStudio comes with it; if your computer has no
pandoc, the pipeline downloads pandoc 3.10.1 for R (into your R data folder,
no admin rights needed). Only if that fails, e.g. without internet, is this one
step skipped: the last line of the run then says so, and everything else
still runs.

The results are in `publications/result/plaque/2026-12-08_reproduce_Sun/`, one
folder per task:

| Task | What it does | Main outputs |
|---|---|---|
| `downloadGeo` | Downloads the input Excel file from GEO if it is missing, and checks it | `data/.../GSE361338_Initial_Dataset_plaque.xlsx` (in the data folder) |
| `prepRaw` | Reads the Excel file and builds one data object for protein and RNA | `data/.../mae/mae.rds` (in the data folder) |
| `proteinPass1` | Protein QC and normalization of all AOIs, compares normalization methods | `plaque/`, `tangle/`: plots, `normSe.rds` |
| `bioInfQc` | Biology-based QC: drops the plaque (or tangle) AOIs of a case whose pathology marker (e.g. Amyloid-beta 1-42) is not higher than in its control AOIs | `aoi_exclusions.csv` |
| `stabilityAudit` | Checks that the normalization references (housekeeping proteins, IgGs, area) do not differ between groups | tables and plots |
| `proteinPass2` | Protein QC and normalization again, without the excluded AOIs | `plaque/`, `tangle/`: plots, `normSe.rds` |
| `deProteome` | Protein DE (plaque vs control, tangle vs control) | DE tables, volcano plots, heatmaps, Venn diagrams |
| `pathwayDe` | Pathway analysis of the protein DE results (GO, Reactome, KEGG) | tables and plots per normalization method |
| `prepWTA` | Reads the RNA (whole transcriptome) data and keeps AOIs that pass QC | `wta_aoi_qc.csv`, `Center/`, `Ring/` |
| `normalizationWta` | RNA normalization | `Center/`, `Ring/`: `normLogExp.RData`, plots |
| `deWta` | RNA DE (plaque vs control) for the center and the two rings | `DE_plaqueVsControl_*.csv`, heatmaps |
| `summaryReport` | One web page summarizing the run: the pipeline, the data structure (MAE), QC numbers and key paper figures | `summary_report.html` |

Every task folder also has the exact parameters it used
(`params_<task>_<time>.yaml`). All parameters come from
`experiments/2026-12-08_reproduce_Sun.yaml`.

The file `sessionInfo.txt` lists the R and package versions of your run. We
used R 4.5.1 and Bioconductor 3.22.

### Step 5. Check that your results 

These numbers should be the same as ours:

| What | Expected |
|---|---|
| Plaque protein data after `proteinPass1` | 305 AOIs, 625 proteins |
| Plaque protein data after `proteinPass2` | 244 AOIs, 623 proteins |
| Tangle protein data (both passes; not with the GEO file, see Step 2) | 163 AOIs, 259 proteins |
| RNA, Center | 81 AOIs, 2832 genes |
| RNA, Ring | 157 AOIs (ring1: 78, ring2: 79), 6138 genes |

To check them, start R in the pipeline folder and run:

```r
library(SummarizedExperiment)
res <- "../../../../result/plaque/2026-12-08_reproduce_Sun"
dim(readRDS(file.path(res, "proteinPass2/plaque/normSe.rds")))   # 623 244
## Only if your input file has the tangle cohort (see Step 2):
## dim(readRDS(file.path(res, "proteinPass2/tangle/normSe.rds")))   # 259 163
load(file.path(res, "normalizationWta/Ring/normLogExp.RData"))
dim(normLogExp)                                                  # 6138 157
```

---

## Good to know
- **Run only some tasks.** Each task reads the results of the tasks before it.
  To rerun only the last tasks, edit `presetTasks` in `reproduce_pipeline.R`
  and keep the earlier tasks' results.
- **Running it again** overwrites the results in the same folder.
- **All settings are in one YAML file.** The parameters of every task (QC
  thresholds, normalization, DE design, pathway databases, ...) are set in
  `experiments/2026-12-08_reproduce_Sun.yaml`. To try other
  settings, make your own experiment file. We expect you to know some YAML.
  1. Create a new file in `experiments/`, for example `my_test.yaml`. The
     easiest way is to start from the paper's settings and list only what you
     change.
  2. In `reproduce_pipeline.R`, set `presetExperiment <- "my_test"` (the file
     name without `.yaml`) and run it as in Step 3. The results go to
     `publications/result/plaque/my_test/`, so the paper's results are kept.



## What is in this folder

| File or folder | What it is |
|---|---|
| `reproduce_pipeline.R` | **Start here.** Runs the paper's analysis. |
| `runall.R` | Runs the tasks of an experiment. `reproduce_pipeline.R` uses it. |
| `settings.R` | Sets the data and result folders and chooses the input file. |
| `libraries.R` | Loads the R packages and functions (installs missing ones). |
| `application.yaml` | Project settings: dataset folder, input file links and checksums, task list. |
| `experiments/` | One file per experiment with all its parameters. The paper is `2026-12-08_reproduce_Sun.yaml`. |
| `scripts/` | One R script per task. |
| `functions/` | Functions used by the scripts. |
| `../../../Shiva/utils/` | Shared functions, and the `OncinfoUt` package that reads the experiment files (installed for you from this folder). |

Some scripts also contain code for older experiments of our lab (marked
"Legacy mode"). The paper's analysis does not use it.

## License

The code is under the MIT license of this repository. The `OncinfoUt` package
(in `code/Shiva/utils/OncinfoUt`, by Mohsen S. Tabar) is under GPL (>= 3).
