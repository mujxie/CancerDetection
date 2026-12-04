# Run from project root, after 00_install.R. Edit only the configuration first.
# On first run this executes a complete pooled/ridge example on SYNTHETIC data.
# The lab pilot used Python; this R implementation is intended for independent reproduction.
source('R/01_helpers.R'); source('R/02_student_tasks.R')
PRACTICE <- TRUE       # FALSE: use real data in data/
QUICK <- TRUE          # TRUE: one split and one held state; FALSE: all 40 real splits
REGIME <- 'all'        # 'all', 'all_balanced', 'omit_oligo', 'oligo_only', 'omit_macrophage', 'omit_tcell', 'fewshot_initial', 'fewshot_repeated'
METHODS <- c('pooled') # add 'state_min', 'l1', 'rf_pooled', 'glm_pooled' after respective TODOs
K <- c(10L)            # later: c(5L,10L,25L,50L) for all and omitted; fewshot uses k=10
USE_FROZEN_DRAWS <- TRUE # FALSE after TODO E: use your own sampler on the same design
TAG <- 'first_example' # unique results folder for each run; do not overwrite
stopifnot(REGIME %in% c('all','all_balanced','omit_oligo','oligo_only','omit_macrophage','omit_tcell','fewshot_initial','fewshot_repeated'), all(METHODS %in% c('pooled','state_min','l1','rf_pooled','glm_pooled')))
if(PRACTICE && !QUICK) stop('Use QUICK=TRUE for the synthetic fixture.')
if(PRACTICE && grepl('fewshot',REGIME)) stop('Frozen few-shot plans are for real data only. Test your sampler separately.')
if(grepl('fewshot',REGIME)) stopifnot(identical(K,10L))
folder <- file.path('results',TAG); if(dir.exists(folder)) stop('Choose a new TAG; existing results are protected.')
dir.create(folder,recursive=TRUE); sink(file.path(folder,'audit.txt'),split=TRUE)
d <- load_data(if(PRACTICE) 'practice' else 'data'); audit_data(d); sink()
if(!PRACTICE) stopifnot(identical(dim(d$X),c(23686L,7930L)),sum(d$m$y)==6863L,length(unique(d$m$patient))==28L,sum(d$excluded)==344L,sum(d$m$y==1 & d$m$state=='unknown')==244L)
cache <- make_cache(d)
if(PRACTICE) {
  patients <- sort(unique(d$m$patient)); folds <- data.frame(seed=2027L,fold=0L,patient=tail(patients,2))
} else folds <- read.csv('design/patient_folds.csv',stringsAsFactors=FALSE)
plan <- unique(folds[c('seed','fold')]); if(QUICK) plan <- plan[1,,drop=FALSE]
helds <- if(QUICK) 'NPC' else STATES
normal_train <- switch(REGIME, all=NORMAL, all_balanced=NORMAL, omit_oligo=setdiff(NORMAL,'Oligodendrocyte'), oligo_only='Oligodendrocyte', omit_macrophage=setdiff(NORMAL,'Macrophage'),omit_tcell=setdiff(NORMAL,'T-cell'),fewshot_initial=setdiff(NORMAL,'Oligodendrocyte'),fewshot_repeated=setdiff(NORMAL,'Oligodendrocyte'))
refplan <- NULL
if(grepl('fewshot',REGIME)) refplan <- read.csv(file.path('design',if(REGIME=='fewshot_initial') 'reference_draws_initial.csv' else 'reference_draws_repeated.csv'),stringsAsFactors=FALSE)
expected <- 0L
for(i in seq_len(nrow(plan))) for(held in helds) {
  seed <- plan$seed[i]; fold <- plan$fold[i]; testp <- folds$patient[folds$seed==seed & folds$fold==fold]
  if(is.null(refplan)) draws <- data.frame(n_reference=NA_integer_,sampling='not_applicable',rep=0L,selected_cells='') else {
    draws <- refplan[refplan$seed==seed & refplan$fold==fold & refplan$held==held,,drop=FALSE]
    if(!'rep' %in% names(draws)) draws$rep <- 0L
  }
  expected <- expected + nrow(draws)*length(METHODS)*length(K)
  stopifnot(nrow(draws)>0L)
  for(j in seq_len(nrow(draws))) {
    a <- draws[j,,drop=FALSE]; ids <- if(is.na(a$selected_cells) || a$selected_cells=='') character() else strsplit(a$selected_cells,';',fixed=TRUE)[[1]]
    if(!is.null(refplan) && !USE_FROZEN_DRAWS && a$n_reference>0) {
      eligible <- which(d$m$group=='Oligodendrocyte' & !d$m$patient %in% testp)
      ids <- sample_reference(d$m,eligible,a$n_reference,a$sampling,seed=seed*100000L+fold*10000L+a$n_reference*100L+a$rep*2L+as.integer(a$sampling=='diverse'))
      stopifnot(length(ids)==a$n_reference,all(ids %in% d$m$NAME[eligible]))
    }
    sp <- make_split(d,testp,held,normal_train,ids); w <- weights_train(d$m,sp$train,subtype=grepl('fewshot',REGIME) || REGIME %in% c('all_balanced','omit_oligo','omit_macrophage','omit_tcell'))
    inp <- rank_inputs(d,sp$train,cache,held)
    for(method in METHODS) for(k in K) {
      idx <- switch(method, state_min=rank_genes(state_score(inp$D),inp$allowed,k),l1=l1_rank(d,sp,inp,w,k),rank_genes(abs(inp$pooled),inp$allowed,k))
      stopifnot(length(idx)==k,!anyDuplicated(idx),all(inp$allowed[idx])); mm <- model_matrices(d,sp,idx)
      prob <- switch(method,rf_pooled=student_rf(mm,w,seed),glm_pooled=student_logistic(mm,w),fit_ridge(mm,w))
      pred <- record_predictions(d,sp,prob); pred$seed<-seed; pred$fold<-fold; pred$held<-held; pred$regime<-REGIME; pred$method<-method; pred$k<-k; pred$n_reference<-ifelse(is.na(a$n_reference),-999L,a$n_reference); pred$sampling<-a$sampling; pred$rep<-a$rep
      panel <- data.frame(seed=seed,fold=fold,held=held,regime=REGIME,method=method,k=k,n_reference=pred$n_reference[1],sampling=a$sampling,rep=a$rep,genes=paste(d$genes[idx],collapse=';'),selected_cells=paste(ids,collapse=';'),n_donors=length(unique(d$m$patient[match(ids,d$m$NAME)])))
      stem <- paste(seed,fold,held,method,k,pred$n_reference[1],a$sampling,a$rep,sep='_')
      data.table::fwrite(pred,file.path(folder,paste0('pred_',stem,'.csv.gz'))); data.table::fwrite(panel,file.path(folder,paste0('panel_',stem,'.csv')))
      cat('Completed:',stem,'\n')
    }
  }
}
stopifnot(length(list.files(folder,pattern='^pred_'))==expected,length(list.files(folder,pattern='^panel_'))==expected)
writeLines(c(capture.output(sessionInfo()),paste('PRACTICE',PRACTICE,'QUICK',QUICK,'REGIME',REGIME,'METHODS',paste(METHODS,collapse=','),'K',paste(K,collapse=',')),paste('USE_FROZEN_DRAWS',USE_FROZEN_DRAWS),paste('completed_conditions',expected)),file.path(folder,'session.txt'))
cat('Done. Set TAG in R/04_summarize.R to',TAG,'\n')
