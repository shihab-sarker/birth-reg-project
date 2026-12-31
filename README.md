# Birth registration in Bangladesh and Nepal: R code

R code of the paper "Sociodemographic Determinants of Birth Registration among
Under-Five Children and Decomposition of the Difference between Bangladesh and Nepal
Using the MICS 2024–25". It makes every table and result of the paper from the survey
files.

## Data

The data are not ours to share. They are free for registered users at
<https://mics.unicef.org/surveys>: Bangladesh MICS 2025 and Nepal MICS 2024–25 (SPSS
format). Save the files `ch.sav`, `hh.sav`, `hl.sav`, `wm.sav` and `bh.sav` of each survey in
`data/bd/` and `data/nepal/`. The code only reads these folders.

## How to run

Use R 4.6.1 and open the project folder in R.

```r
install.packages("renv")        # once
renv::restore()                 # installs the package versions of renv.lock, once
source("analysis/run_all.R")    # all scripts, about 15 minutes on 4 cores
```

The scripts can also be run one by one, for example `source("analysis/02_coverage.R")`. All paths
use `here()`, so nothing has to be changed on another computer. Script 01 has to be run first, and
03 before 05. Each script saves its results, so nothing has to be repeated to go on with the next one.

| Script in `analysis/` | What it does | Results | Time |
|---|---|---|---|
| `00_setup.R` | reads the settings; names of the variables, shared functions (used by every script) | | |
| `01_data.R` | reads and merges the files, makes the variables and the samples | `numbers_01_samples` | 5 s |
| `02_coverage.R` | coverage by group | `table1`, `numbers_02_coverage` | 5 s |
| `03_models.R` | logistic and multilevel models, pooled model | `table2`, `table3`, `tableS1`, `numbers_03_models` | 30 s |
| `04_decomposition.R` | Fairlie decomposition with bootstrap intervals, reweighting | `table4`, `tableS2`, `tableS3`, `figure2` | 11 min |
| `05_further_sensitivity.R` | city corporations, Child Grant, place of birth, sensitivity analyses of the models | `table5`, `tableS4`, `numbers_05_further` | 35 s |
| `06_assumption_checks.R` | checks of the assumptions of every method | `assumption_checks` | 2 min |

Every table is printed in the terminal and saved as csv in `output/tables/`, with the same name as in
the paper. In a wide terminal window each table is in one piece. The files
`numbers_*` have the numbers that are only in the text. Fig. 2 is in `output/figures/`, as pdf and
as png (600 dpi). Fig. 1 is a flowchart; its numbers are in `numbers_01_samples`.

## Settings

All settings are in `config/config.yml`: the folders of the data, tables and figures, the seed,
the number of repetitions and bootstrap replicates, the number of cores, and the file formats,
resolution, size, font and colour of the figure.

For a quick test, set `repetitions` and `bootstrap` to 20. For the results of the paper they have
to be 1,000, with the same `seed`.

## Main definitions

- **Registered:** the child has a birth certificate, seen or not seen, or the birth is reported as
  registered with the civil authority. "Do not know" counts as not registered.
- **Main analytic sample:** children under five with a completed interview and complete data on all
  variables. **Larger sample:** the same, without birth order and internet use.
- All codes and categories are in `01_data.R`, next to the names of the MICS variables.

## Other folders

| Folder | Content |
|---|---|
| `docs/manuscript/` | the paper (Word and PDF) and the study guide |
| `docs/reference/` | reference list of the paper (`.ris`) |
| `docs/coursework/` | research proposal and literature review matrices |
| `data/processed/` | clean data, made by `01_data.R`; not in the repository |

The first, longer version of the code (all tables, tests and logs) is in the history of this
repository, at commit `65d0545`.

## Before the code is made public

Deleting the data in a new commit is not enough, because the files stay in the history. Use a new,
empty repository:

1. Copy only `README.md`, `LICENSE`, `renv.lock`, `.Rprofile`, `.Renviron`, `.gitignore`, `.here`,
   `config/`, `analysis/` and `output/` to a new folder.
2. In `.gitignore`, switch on the lines `data/bd/` and `data/nepal/`. In this file, delete the
   sections "Other folders" and "Before the code is made public".
3. Run `git init` and commit. Check with `git ls-files` that no `.sav` or `.rds` file is listed.
4. Push it to a new public repository. Keep this one private.

The code is free to use under the MIT licence (`LICENSE`).
