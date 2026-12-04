# Infrastructure supplied by the lab. You should understand it; do not rewrite it initially.
STATES <- c('AC','MES','NPC','OPC')
NORMAL <- c('Macrophage','T-cell','Oligodendrocyte')
MARKERS <- strsplit('CD14 AIF1 FCER1G FCGR3A TYROBP CSF1R CD2 CD3D CD3E CD3G MBP TF PLP1 MAG MOG CLDN11',' ')[[1]]

load_data <- function(path='data') {
  read_ann <- function(file) data.table::fread(file.path(path,file), skip=0, header=TRUE, na.strings=c('NA',''), data.table=FALSE)
  m <- read_ann('IDHwt.GBM.Metadata.SS2.txt'); m <- m[m$NAME != 'TYPE',,drop=FALSE]
  h <- read_ann('IDHwt.GBM.Hierarchy.SS2.txt'); h <- h[h$NAME != 'TYPE',,drop=FALSE]
  m$NAME <- toupper(m$NAME); h$NAME <- toupper(h$NAME)
  stopifnot(!anyDuplicated(m$NAME), !anyDuplicated(h$NAME))
  z <- match(m$NAME,h$NAME); x <- as.numeric(h$X[z]); yy <- as.numeric(h$Y[z]); m$state <- 'unknown'
  valid <- is.finite(x) & is.finite(yy) & m$CellAssignment=='Malignant'
  m$state[valid] <- ifelse(yy[valid]<0, ifelse(x[valid]<0,'AC','MES'), ifelse(x[valid]<0,'OPC','NPC'))
  # Cross-sections/sort labels from the same donor must never be split apart.
  m$patient <- sub('^(MGH[0-9]+).*$', '\\1', toupper(m$Sample))
  m$y <- as.integer(m$CellAssignment=='Malignant')
  m$group <- ifelse(m$y==1,m$state,m$CellAssignment)
  # fread supports .gz with R.utils installed. The source is already log2(TPM/10+1).
  expr <- data.table::fread(file.path(path,'IDHwtGBM.processed.SS2.logTPM.txt.gz'), header=TRUE, check.names=FALSE)
  genes <- as.character(expr[[1L]]); ids <- toupper(names(expr)[-1L]); stopifnot(!anyDuplicated(genes), !anyDuplicated(ids))
  stopifnot(setequal(ids,m$NAME)); m <- m[match(ids,m$NAME),,drop=FALSE]
  X <- as.matrix(expr[,-1L,with=FALSE]); rm(expr); invisible(gc())
  storage.mode(X) <- 'double'; rownames(X) <- genes; colnames(X) <- ids
  stopifnot(identical(colnames(X),m$NAME), all(is.finite(X)), min(X)>=0)
  mod <- read_ann('IDHwt.GBM.MetaModules.tsv'); excluded <- unique(c(as.character(unlist(mod)),MARKERS)); excluded <- excluded[!is.na(excluded)]
  list(X=X,m=m,genes=genes,excluded=genes %in% excluded)
}

# Make an audit file before modelling.
audit_data <- function(d) {
  print(dim(d$X)); print(table(d$m$CellAssignment)); print(table(d$m$group)); print(table(d$m$patient,d$m$CellAssignment));
  cat('Patients:',length(unique(d$m$patient)),'; excluded measured genes:',sum(d$excluded),'\n')
  invisible(NULL)
}

make_split <- function(d,test_patients,held,normal_train=NORMAL,reference_ids=character()) {
  m <- d$m; stopifnot(held %in% STATES, all(test_patients %in% m$patient))
  train <- which(!m$patient %in% test_patients & m$group %in% c(setdiff(STATES,held),normal_train))
  test <- which(m$patient %in% test_patients & m$group %in% c(held,NORMAL))
  ref <- match(reference_ids,m$NAME); stopifnot(!anyNA(ref),!anyDuplicated(ref))
  if(length(ref)) stopifnot(all(m$group[ref]=='Oligodendrocyte'), !any(m$patient[ref] %in% test_patients), !any(ref %in% train))
  train <- c(train,ref); stopifnot(!length(intersect(m$patient[train],m$patient[test])),!any(m$group[train]==held),length(unique(m$y[train]))==2L,length(unique(m$y[test]))==2L)
  list(train=train,test=test,held=held)
}

# Each class gets equal total weight. In subtype mode, each state/normal type
# gets equal weight within its binary class, and each donor gets equal weight within that group.
weights_train <- function(m,ix,subtype=FALSE) {
  w <- numeric(length(ix)); a <- m[ix,,drop=FALSE]
  for (cl in 0:1) {
    g <- if(subtype) unique(a$group[a$y==cl]) else 'all'
    for (gg in g) {
      mask <- a$y==cl & (if(subtype) a$group==gg else TRUE); ps <- unique(a$patient[mask])
      for(p in ps) { j <- which(mask & a$patient==p); w[j] <- 1/(2*length(g)*length(ps)*length(j)) }
    }
  }
  stopifnot(all(w>0),abs(sum(w)-1)<1e-8); w*length(ix)
}

# Summary statistics for each patient x state/type. Cache only complete groups.
# A group may be cached from the dataset, but a rank can use ONLY training groups.
# Partial reference groups are always recomputed from the sampled cells only.
summary_cells <- function(d,ix) {
  a <- d$X[,ix,drop=FALSE]
  list(n=length(ix), mu=rowMeans(a), second=rowMeans(a*a), detect=rowMeans(a>0))
}
make_cache <- function(d) {
  groups <- split(seq_len(nrow(d$m)),paste(d$m$patient,d$m$group,sep='|'))
  groups <- groups[!grepl('\\|unknown$',names(groups))]
  stats <- lapply(groups,function(ix) summary_cells(d,ix))
  list(groups=groups,stats=stats)
}
train_stats <- function(d,ix,cache) {
  keys <- paste(d$m$patient[ix],d$m$group[ix],sep='|'); gs <- split(ix,keys)
  out <- lapply(names(gs),function(key) {
    j <- gs[[key]]
    if(setequal(j,cache$groups[[key]])) cache$stats[[key]] else summary_cells(d,j)
  }); names(out)<-names(gs); out
}
combine_stats <- function(s,equal=FALSE) {
  stopifnot(length(s)>0); w <- if(equal) rep(1,length(s)) else vapply(s,function(a) a$n,numeric(1)); w <- w/sum(w)
  avg <- function(field) Reduce(`+`, Map(function(a,b) a[[field]]*b,s,w))
  list(mu=avg('mu'),second=avg('second'),detect=avg('detect'))
}
rank_inputs <- function(d,ix,cache,held) {
  ss <- train_stats(d,ix,cache); gr <- sub('^.*\\|','',names(ss)); known <- setdiff(STATES,held)
  pos <- ss[gr %in% known]; neg <- ss[gr %in% NORMAL]; p <- combine_stats(pos); n <- combine_stats(neg)
  sd <- sqrt(pmax((p$second-p$mu^2+n$second-n$mu^2)/2,0)+0.1^2)
  allowed <- pmax(p$detect,n$detect)>=0.10 & !d$excluded & sd>0.15
  pooled <- (p$mu-n$mu)/sd
  normal_equal <- combine_stats(neg,TRUE)$mu
  # One column per training state. Each state mean weights donors equally.
  D <- vapply(known,function(g) (combine_stats(ss[gr==g],TRUE)$mu-normal_equal)/sd,numeric(nrow(d$X)))
  list(pooled=pooled,D=D,allowed=allowed)
}
rank_genes <- function(score,allowed,k) {
  candidates <- which(allowed & is.finite(score)); stopifnot(length(candidates)>=k)
  candidates[order(score[candidates],decreasing=TRUE)[seq_len(k)]]
}

# Prepare train/test matrices of selected genes only; fit scaling on training data.
model_matrices <- function(d,sp,genes) {
  a <- t(d$X[genes,sp$train,drop=FALSE]); b <- t(d$X[genes,sp$test,drop=FALSE]); mu <- colMeans(a)
  sd <- sqrt(colMeans(sweep(a,2,mu,'-')^2)); sd[sd==0]<-1
  list(a=sweep(sweep(a,2,mu,'-'),2,sd,'/'), b=sweep(sweep(b,2,mu,'-'),2,sd,'/'), y=d$m$y[sp$train])
}
# Provided numerical baseline, same objective family as Python pilot. glmnet uses
# an unpenalized intercept; liblinear used in pilot penalizes it. Not bit-identical.
fit_ridge <- function(mm,w,C=1) {
  lambda <- 1/(C*nrow(mm$a))
  model <- glmnet::glmnet(mm$a,mm$y,family='binomial',alpha=0,lambda=lambda,weights=w,standardize=FALSE)
  as.numeric(predict(model,newx=mm$b,s=lambda,type='response'))
}

# Save cell-level predictions with patient IDs, then compute donor-weighted rates.
record_predictions <- function(d,sp,prob) {
  stopifnot(length(prob)==length(sp$test),all(is.finite(prob)),all(prob>=0 & prob<=1))
  m <- d$m[sp$test,,drop=FALSE]; data.frame(cell=m$NAME,patient=m$patient,type=m$CellAssignment,y=m$y,prob=prob,correct=as.integer((prob>=0.5)==m$y))
}
patient_rates <- function(pred,keys) {
  p <- aggregate(pred$correct,pred[c(keys,'patient','type')],mean); names(p)[ncol(p)] <- 'rate'; p
}
# Average each patient's accuracy within a true type, then average patients.
# Never treat repeated cells, folds or state tests as independent replicates.
aggregate_rates <- function(pred,keys) {
  p <- patient_rates(pred,keys); r <- aggregate(p$rate,p[c(keys,'type')],mean); names(r)[ncol(r)] <- 'rate'; r
}
