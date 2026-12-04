# Run once from the project root (RStudio: open the .Rproj, then source this file).
packages <- c('data.table', 'R.utils', 'matrixStats', 'glmnet', 'ranger', 'pROC', 'ggplot2')
missing <- setdiff(packages, rownames(installed.packages()))
if (length(missing)) install.packages(missing, repos='https://cloud.r-project.org')
stopifnot(all(vapply(packages, requireNamespace, logical(1), quietly=TRUE)))
