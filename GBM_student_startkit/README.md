# TheoryX Lab | Spring 2027 student starter kit

**Start with `Research_Guide.docx`.** The objective is to independently reproduce and extend the lab's exploratory glioblastoma findings using R, not to reproduce a desired number by trial and error.

## First session (no data download needed)
1. Unzip the project to a local folder. Open `GBM_student_startkit.Rproj` in RStudio (R 4.3+ recommended). Or set your working directory to the extracted project root.
2. Run `source('R/00_install.R')` once. Internet access is needed to install packages.
3. Run `source('R/05_checks.R')`, then `source('R/03_run.R')`. Defaults use a small **synthetic** practice dataset; no biological inference is possible.
4. Run `source('R/04_summarize.R')`. Read `results/first_example/overall.csv` and `audit.txt`.
5. Read `R/02_student_tasks.R`. Complete TODO A–E individually; uncomment checks in `R/05_checks.R`. Add methods to `METHODS` in `03_run.R` only after implementing them.

## Real data
Place the four exact files listed in `data/PLACE_DATA_HERE.txt` in `data/`. They are not duplicated in the ZIP. Keep the expression file compressed. The supervisor has already downloaded these files. Use a 64-bit R installation and preferably 16 GB RAM (the dense double expression matrix alone is ~1.5 GB; parsing and summaries require additional memory). No GPU needed. If memory is limited, ask for a lab machine. Set `PRACTICE <- FALSE`, leave `QUICK <- TRUE`, choose a new `TAG`, then run. Do not save your R workspace; restart R between large runs. For the full protocol set `QUICK <- FALSE` after confirming the audit and a single run. The repeated few-shot grid has 800 draws and can be slow; run a small subset first, then use the full script on a lab machine.

`design/` contains frozen original patient folds and reference cell ID lists; the same IDs are used for each method. `reference/` contains original Python pilot CSVs (rates are fractions, not percentages). These are exploratory targets, not grading criteria. The R code uses `glmnet` rather than the original Python liblinear solver, so numerical results can differ. The reference inputs and frozen sampling assignments were checked against the original pilot. The R scaffold was reviewed but could not be executed in the authoring environment (R is not installed). Test it first on the bundled practice data; report any problems. No R-generated results are claimed.

## Research record
Keep every completed run in its own results folder. Record R package versions, parameters, seeds, data origins, all selected genes, and both favorable and unfavorable results. Never use test labels to choose methods, genes, thresholds or hyperparameters. `R/06_extension_tasks.R` is for later work after discussion with the supervisor.
