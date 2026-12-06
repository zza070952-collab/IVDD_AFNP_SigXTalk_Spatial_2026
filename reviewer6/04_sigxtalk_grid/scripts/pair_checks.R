# Eligibility and return-status diagnostics. This step does not recompute or change PRS.
O <- Sys.getenv('O')
F <- file.path(O,'02_sigxtalk_official_new','formal_new')
library(Matrix)
ex <- readRDS(file.path(F,"r_objects/receiver_logCP10K_new.rds"))
pp <- read.csv(Sys.glob(file.path(F,'hgnn_outputs','*','pathways_*.csv')))
rec <- as.matrix(ex[unique(pp$Receptor),])
stopifnot(all(apply(rec,1,sd)>0),all(apply(rec,1,max)>0))
tab <- list()
for(p in c(.5,.75,.9)) {
  wd <- file.path("checkpoints",paste0("PA",p))
  active <- pp[pp$pred_label>p,1:3]
  pairs <- split(active,paste0(active$TF,"_",active$TG))
  info <- read.delim(file.path(wd,"pair_order.tsv"))
  stopifnot(identical(as.character(info$pair),names(pairs)))
  mat <- as.matrix(ex[unique(c(active$TF,active$TG)),])
  info$n_active_triplets <- vapply(pairs,nrow,integer(1))
  info$n_valid_predictors <- vapply(strsplit(as.character(info$receptor_predictors),"|",fixed=TRUE),length,integer(1))
  info$n_expressing_target <- vapply(pairs,function(x)sum(mat[x$TG[1],]>0),integer(1))
  info$n_coexpressing <- vapply(pairs,function(x)sum(mat[x$TF[1],]*mat[x$TG[1],]>1e-5),integer(1))
  info$pre_fit_gate <- ifelse(info$n_valid_predictors==0,"NO_RECEPTOR_PREDICTOR",
                          ifelse(info$n_coexpressing < .1*info$n_expressing_target,"LOW_COEXPRESSION","ELIGIBLE"))
  if(p==.75){info$model_class <- "NOT_LOGGED_IN_FROZEN_RUN";info$error <- NA_character_} else {
    dg <- read.delim(file.path(wd,'pair_diagnostics.tsv'))
    stopifnot(identical(dg$pair,info$pair))
    info$model_class <- dg$model_class;info$error <- dg$error
  }
  z <- read.delim(file.path(wd,"positive.tsv.gz"))
  info$n_returned <- as.integer(table(factor(paste0(z$SSC,"_",z$Target),levels=info$pair)))
  stopifnot(all(info$n_returned<=info$n_valid_predictors),all(info$n_returned[info$pre_fit_gate!="ELIGIBLE"]==0))
  zz <- gzfile(file.path(wd,"pair_eligibility.tsv.gz"),"wt")
  write.table(info,zz,sep='\t',row.names=FALSE,quote=FALSE);close(zz)
  b <- info
  b$pair_count <- 1L;b$n_unreturned <- b$n_active_triplets-b$n_returned
  b$error <- ifelse(is.na(b$error),"NONE_RECORDED",as.character(b$error))
  groups <- aggregate(cbind(pair_count,n_active_triplets,n_returned,n_unreturned) ~ pre_fit_gate+model_class+error,b,sum)
  tab[[as.character(p)]] <- data.frame(pa_cutoff=p,groups)
}
out <- do.call(rbind,tab);print(out)
write.table(out,'grid_pair_eligibility.tsv',quote=FALSE,row.names=FALSE,sep='\t')
