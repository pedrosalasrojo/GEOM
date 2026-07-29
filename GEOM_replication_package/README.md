# GEOM — Code and Software Submission

Replication package for the R functions used to estimate **Inequality of Opportunity (IOp)** in the
**Global Estimates of Opportunity and Mobility (GEOM)** database, prepared for the Nature Portfolio
"Code and Software Submission Checklist".

- **Database:** https://geom.ecineq.org/
- **Code repository (open source, GitHub):** https://github.com/pedrosalasrojo/GEOM

### Authors
- Paolo Brunori — http://www.unicaldine.it/
- Pedro Salas-Rojo — https://www.pedrosalasrojo.com/
- Pedro Torres-López — https://www.lse.ac.uk/social-policy/people/research-students/pedro-torres-lopez

### Contact
pedro.salas@cunef.edu

---

## Repository contents

```
GEOM_replication_package/
├── Exante_IOp/                 Ex-ante IOp: conditional inference trees and random forests
│   ├── data.csv                 Simulated data (income, weights, 6 circumstances). Categories carry no real meaning.
│   ├── functions_exante.R        Function definitions (tuning, estimation, tree plotting)
│   ├── exante_iop.R              Demo: runs functions_exante.R on data.csv end to end
│   ├── exante_iop_withtuning.R    Demo: same as above, plus a worked example of manual k-fold tuning
│   ├── Functions_exante.pdf      Documentation of the functions and package dependencies
│   └── READ ME.txt                Original folder note (kept as supplied)
├── Expost_IOp/                  Ex-post IOp: transformation trees
│   ├── data.csv                  Simulated data (outcome, income, weights, 4 circumstances)
│   ├── functions_exante.R         Functions needed to run ex-ante IOp (reused here)
│   ├── functions_expost.R         Function definitions (transformation trees, plotting)
│   ├── expost_iop.R               Demo: transformation-tree IOp estimation and plots
│   ├── Functions_expost.pdf       Documentation of ex-post functions
│   └── README.txt                 Original folder note (kept as supplied)
└── shapley/                    Shapley-value decomposition of IOp (uses Expost_IOp/data.csv)
    ├── functions_shapley.R        Function definitions (Shapley value decomposition)
    ├── shapley.R                  Demo: Shapley decomposition (ctree, trafotree, EOp)
    └── Functions_shapley.pdf      Documentation of Shapley functions
```

All functions are documented in the accompanying PDF files. `data.csv` in each folder is a small
simulated dataset used only to demonstrate the code; it is not the data used in the published paper.
Background reference papers (Brunori et al., Salas-Rojo & Rodríguez) that accompanied the code on
GitHub were removed from this package for copyright reasons — they are third-party publications, not
originally-authored software documentation; see them at their published venues or on GitHub instead.

---

## 1. System requirements

**Software dependencies**

- R (tested with **R 4.6.1**, "ucrt" build; the code has no dependency on features introduced after
  R 4.0 and is expected to run on any recent R release).
- No IDE is required; RStudio is recommended but not necessary (all demos run from the command line
  with `Rscript`).

**R packages required**

| Package | Version tested | Package | Version tested |
|---|---|---|---|
| tidyverse | 2.0.0 | multcomp | 1.4-31 |
| haven | 2.5.5 | memisc | 0.99.31.8.3 |
| dineq | 0.1.0 | Matrix | 1.7-5 |
| caret | 7.0-1 | colorspace | 2.1-2 |
| partykit | 1.2-29 | libcoin | 1.0-13 |
| glmnet | 5.0 | inum | 1.0-5 |
| stringr | 1.6.0 | ATR | 0.1-1 |
| gtools | 3.9.5 | mlt | 1.8-1 |
| party | 1.3-21 | modi | 0.1.3 |
| Metrics | 0.1.4 | resample | 0.6 |
| trtf | 0.4-3 | scales | 1.4.0 |
| tram | 1.4-4 | RColorBrewer | 1.1-3 |
| lattice | 0.22-9 | data.table | 1.18.4 |
| latticeExtra | 0.6-31 | dplyr | 1.2.1 |

All packages are on CRAN. Newer CRAN releases of these packages are expected to work; version
numbers above are reported for exact traceability, not as strict minimum requirements.

**Operating systems tested**

- Windows 11 (build 10.0.26200), R 4.6.1, x86_64-w64-mingw32.

The code is plain, base/CRAN-package R with no OS-specific calls, and is expected to run unmodified
on macOS and Linux.

**Non-standard hardware**

None. All demos run on a single CPU core, each finishing in well under 3 minutes (see §3), and
require no GPU, cluster, or specialised hardware.

---

## 2. Installation guide

**Instructions**

1. Install R (≥ 4.0) from https://cran.r-project.org/.
2. Install the required packages by running, once, in an R console:

   ```r
   install.packages(c(
     "tidyverse", "haven", "dineq", "caret", "partykit", "glmnet", "stringr",
     "gtools", "party", "Metrics", "trtf", "tram", "lattice", "latticeExtra",
     "multcomp", "memisc", "Matrix", "colorspace", "libcoin", "inum", "ATR",
     "mlt", "modi", "resample", "scales", "RColorBrewer", "data.table", "dplyr"
   ))
   ```

3. Download or unzip this folder (`GEOM_replication_package/`) anywhere on disk. No compilation or
   build step is required beyond installing the R packages above.

**Typical install time on a "normal" desktop computer**

Installing R itself takes about 2 minutes. In our tests (Windows, pre-compiled CRAN binaries,
standard broadband connection), installing the R packages above together with their dependencies
(roughly 45 packages in total) took under 2 minutes. On systems that build packages from source
(e.g. Linux, or macOS without binaries available) this can take substantially longer — up to 10-15
minutes — since a few packages (`caret`, `party`, `trtf`/`tram`/`mlt`) include C/Fortran source that
needs compiling.

---

## 3. Demo

**Instructions to run on data**

Each demo script locates its own folder automatically, so there is no need to set the working
directory first — just open a script and run it, from RStudio (open the file and click "Source"),
from an R console (`source()` with the script's path), or from a terminal (`Rscript` with the
script's path). Each script is self-contained (it clears the workspace and loads what it needs), so
they can be run in any order:

```r
source("Exante_IOp/exante_iop.R")            # ex-ante IOp: ctree + random forest
source("Exante_IOp/exante_iop_withtuning.R") # ex-ante IOp + manual k-fold tuning example
source("Expost_IOp/expost_iop.R")            # ex-post IOp: transformation tree + plots
source("shapley/shapley.R")                  # Shapley-value decomposition of IOp
```

Equivalently, from a terminal: `Rscript Exante_IOp/exante_iop.R`, etc. (for the Shapley demo:
`Rscript shapley/shapley.R`). Note that `shapley/shapley.R` reuses the functions and data from
`Expost_IOp/` (it sources `Expost_IOp/functions_exante.R` and `Expost_IOp/functions_expost.R`, and
reads `Expost_IOp/data.csv`), so `Expost_IOp/` must stay next to `shapley/` even if you only want to
run the Shapley demo. All four scripts set a random seed (`set.seed()`) before every stochastic
step, so the numeric results below are exactly reproducible.

**Expected output**

- **`exante_iop.R`** prints the tuning results (selected `mincriterion`/`mtry` and their
  cross-validated RMSE) and a final results table:

  ```
  # A tibble: 2 × 5
    name          types     gini    mld  RMSE
    <chr>         <chr>    <dbl>  <dbl> <dbl>
  1 Ctree         10       0.160 0.0445 5497.
  2 Random Forest No Types 0.178 0.0519 5524.
  ```

  A plotted conditional inference tree is also produced (shown in the RStudio Plots pane, or saved
  as `Rplots.pdf` in the working directory when run with `Rscript`).

- **`exante_iop_withtuning.R`** produces the same table as above, plus a second plot showing RMSE
  against tree depth for the manual tuning example at the end of the script (`tuned_depth`).

- **`expost_iop.R`** prints the selected transformation-tree order and its log-likelihood, and
  produces five plots in sequence: the order-tuning diagnostic, the transformation tree, the
  "ponytail" (ECDF by type) plot, the "mountain" (density by type) plot, and a combined
  ponytail/lower-envelope plot. The script also builds (but does not print) an `iop` object in the R
  environment with the Gini, MLD, number of types, log-likelihood, and the two
  equality-of-opportunity summary measures (`eop`, `eopx`).

- **`shapley.R`** prints, for each of the three decompositions it runs (ctree-Shapley,
  trafotree-Shapley, EOp-Shapley), a progress trace, a residual check (should equal 0, confirming an
  exact decomposition), and the relative contribution of each circumstance
  (`sex`, `eth`, `focc`, `fedu`) to inequality of opportunity, e.g.:

  ```
       [,1]   [,2]
  [1,] "eth"  "26.97"
  [2,] "focc" "22.19"
  [3,] "fedu" "45.97"
  [4,] "sex"  "4.87"
  ```

**Expected run time for demo on a "normal" desktop computer**

Measured on a standard Windows desktop (R 4.6.1, single core, packages pre-installed):

| Script | Run time |
|---|---|
| `exante_iop.R` | ~20 seconds |
| `exante_iop_withtuning.R` | ~20 seconds |
| `expost_iop.R` | ~40-45 seconds |
| `shapley.R` | ~2-2.5 minutes |

Timings varied slightly across repeated runs (four independent runs were used to check this table);
running all four sequentially takes well under 5 minutes in total.

---

## 4. Instructions for use

**How to run the software on your data**

Each demo script follows the same pattern, which you can adapt to your own dataset:

1. Load a data frame with one row per individual, containing an outcome (`income`, or your outcome
   of interest), a set of categorical circumstance variables (e.g. `sex`, `eth`, `focc`, `fedu`,
   `mocc`, `medu`), and a `weights` column (if you have no sampling weights, set
   `data$weights <- 1`).
2. Define the model formula, e.g. `model <- income ~ Sex + Ethnicity + F_Occup + ...`, using
   `factor()`-cast versions of your circumstance variables.
3. Replace `data.csv` with your own data (matching column names, or edit the model formula to match
   yours) and replace the `read.csv(...)` line accordingly.
4. Call the estimation functions documented in `Exante_IOp/Functions_exante.pdf` /
   `Expost_IOp/Functions_expost.pdf` / `shapley/Functions_shapley.pdf` (`tune_tree`, `get_tree`,
   `tune_forest`, `get_forest`, `get_trtree`, `shapley`, `shapley_eop`, plotting helpers, etc.)
   exactly as illustrated in the demo scripts.

**(Optional) Reproduction instructions**

This package reproduces the *method*, on simulated data, not the empirical results of the paper,
which are estimated on confidential/restricted household survey microdata assembled in the GEOM
database (https://geom.ecineq.org/). Applying these same functions to the appropriate country-year
microdata, following the model specifications described in the paper's Methods section, reproduces
the GEOM IOp estimates.
