# Run from the task directory with O pointing to the frozen project.
O <- Sys.getenv("O")
pa <- as.numeric(commandArgs(TRUE)[1])
source(file.path(O,"scripts/sigxtalk_common.R"))
cfg <- jsonlite::fromJSON(file.path(O,'configs/sigxtalk.actual.json'))
F <- file.path(O,cfg$module_dir,'formal_new')
cfg$official_source <- file.path(O,cfg$official_source)
wd <- file.path(getwd(),"checkpoints",paste0("PA",pa))
dir.create(file.path(wd,"metrics_audit","audit"),recursive=TRUE,showWarnings=FALSE)
cfg$mode_dir <- file.path(wd,"metrics_audit")
load_runtime(cfg)
ns <- asNamespace("SigXTalkR")
ci <- get("Calculate_Importance",ns)
pinned <- source_function(file.path(cfg$official_source,"R","MLNconstruct.R"),"Calculate_Importance",ns)
stopifnot(identical(deparse(body(ci)),deparse(body(pinned))),identical(formals(ci),formals(pinned)))
cat("Calculate_Importance body matches pinned file.\n"); print(warnings())
rec <- readRDS(file.path(F,"r_objects/receiver_logCP10K_new.rds"))
meta <- read.delim(file.path(F,"input/selected_cell_metadata.tsv"))
stopifnot(setequal(colnames(rec),meta$cell_id[meta$bridge_group=="NP_GEP2_high"]))
cat("Receiver matrix column IDs match the high group in the pooled metadata.\n")
pp <- read.csv(Sys.glob(file.path(F,'hgnn_outputs','*','pathways_*.csv')))
active <- pp[pp$pred_label>pa,1:3]
pairs <- split(active,paste0(active$TF,"_",active$TG))
stopifnot(length(pairs)==nrow(unique(active[,2:3])))
pdat <- data.frame(pair=names(pairs),task_i=seq_along(pairs),
  task_seed=cfg$seed+seq_along(pairs), 
  receptor_predictors=vapply(pairs,function(d)paste(setdiff(unique(d$Receptor),c(d$TF[1],d$TG[1])),collapse="|"),character(1)))
write_tsv(pdat,file.path(wd,"pair_order.tsv"))
raw <- readRDS(if(pa==.75)file.path(F,"prs_outputs/PRS_raw_new.rds")else file.path(wd,"raw.rds"))
stopifnot(nrow(raw)>0,all(is.finite(raw$Weight)),all(raw$Weight>1e-5),!anyDuplicated(raw[,1:3]))
# Only index observed triplets, so structurally absent cells inside dense matrices stay absent.
metric <- function(data,tag) {
  fid <- spe <- numeric(nrow(data))
  for(g in unique(data$Target)) {
    m <- SigXTalkR::Calculate_Fidelity_Matrix(data,g)$all
    ix <- which(data$Target==g)
    fid[ix] <- m[cbind(data$Receptor[ix],data$SSC[ix])]
  }
  for(g in unique(data$Receptor)) {
    m <- SigXTalkR::Calculate_Specificity_Matrix(data,g)$all
    ix <- which(data$Receptor==g)
    spe[ix] <- m[cbind(data$Target[ix],data$SSC[ix])]
  }
  td <- unname(tapply(data$Weight,data$Target,sum)[data$Target])
  rd <- unname(tapply(data$Weight,data$Receptor,sum)[data$Receptor])
  stopifnot(max(abs(fid-data$Weight/td))<1e-10,max(abs(spe-data$Weight/rd))<1e-10)
  tab <- data.frame(data[,1:3],PRS=data$Weight,fidelity=fid,specificity=spe,
    fidelity_denom_PRS=td,specificity_denom_PRS=rd)
  for(i in 4:8) tab[[i]] <- sprintf("%.17g",tab[[i]])
  out <- gzfile(file.path(wd,paste0(tag,".tsv.gz")),"wt")
  write_tsv(tab,out);close(out)
  cat(utc_now(),"PA",pa,tag,nrow(tab),"rows\n")
}
metric(raw,"positive")
for(b in c(.005,.01,.05))metric(SigXTalkR::Filter_results(raw,PRS_thres=b,remove_genes=TRUE),paste0('retained',b))
