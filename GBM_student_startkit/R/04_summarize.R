source('R/01_helpers.R')
TAG <- 'first_example' # match the experiment tag from R/03_run.R
folder <- file.path('results',TAG)
stopifnot(file.exists(file.path(folder,'session.txt'))) # incomplete runs must not be summarized as completed
files <- list.files(folder,pattern='^pred_.*\\.csv\\.gz$',full.names=TRUE)
stopifnot(length(files)>0)
pred <- data.table::rbindlist(lapply(files,data.table::fread)); pred <- as.data.frame(pred)
keys <- c('seed','held','regime','method','k','n_reference','sampling','rep')
p <- patient_rates(pred,keys); write.csv(p,file.path(folder,'patient_rates.csv'),row.names=FALSE)
r <- aggregate_rates(pred,keys); write.csv(r,file.path(folder,'state_type_rates.csv'),row.names=FALSE)
wide <- reshape(r,idvar=keys,timevar='type',direction='wide')
if(all(c('rate.Malignant','rate.Oligodendrocyte') %in% names(wide))) wide$hardBA <- (wide$rate.Malignant+wide$rate.Oligodendrocyte)/2
if(all(paste0('rate.',NORMAL) %in% names(wide))) wide$typeBA <- (wide$rate.Malignant+rowMeans(wide[paste0('rate.',NORMAL)]))/2
write.csv(wide,file.path(folder,'state_summary.csv'),row.names=FALSE)
# Each seed x held state x sampling repetition contributes equally, as in pilot.
# Missing normal types remain NA; never fill them with zero or silently drop them.
metric_cols <- c(grep('^rate\\.',names(wide),value=TRUE),intersect(c('hardBA','typeBA'),names(wide)))
aggkeys <- c('regime','method','k','n_reference','sampling')
results <- aggregate(wide[metric_cols],wide[aggkeys],function(x) if(anyNA(x)) NA_real_ else mean(x))
write.csv(results,file.path(folder,'overall.csv'),row.names=FALSE); print(results)
# TODO F: plot specificity vs. reference count; plot state-specific sensitivity;
# add donor-level uncertainty by paired patient bootstrap (not cell bootstrap).
# For a quick run, this is just a debugging result, NOT the full pilot comparison.
