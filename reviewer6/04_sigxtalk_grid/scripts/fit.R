# Usage from task directory: O=... Rscript scripts/fit.R 0.5
O <- Sys.getenv("O")
pa <- as.numeric(commandArgs(TRUE)[1])
stopifnot(pa %in% c(0.5,0.9))
source(file.path(O,"scripts/sigxtalk_common.R"))
cfg <- jsonlite::fromJSON(file.path(O,'configs/sigxtalk.actual.json'))
F <- file.path(O,cfg$module_dir,'formal_new')
cfg$official_source <- file.path(O,cfg$official_source)
wd <- file.path(getwd(),"checkpoints",paste0("PA",pa))
dir.create(file.path(wd,"audit"),recursive=TRUE,showWarnings=FALSE)
cfg$mode_dir <- wd
cfg$mode <- "formal"
load_runtime(cfg)
ns <- asNamespace('SigXTalkR')
audit <- jsonlite::fromJSON(file.path(F,'audit/NEW_R_PYTHON_R_COMPLETION.json'))
predfile <- Sys.glob(file.path(F,'hgnn_outputs','*','pathways_*.csv'))
stopifnot(length(predfile)==1L, sha256_file(predfile)==audit$new_HGNN_predictions_sha256)
pp <- read.csv(predfile,check.names=FALSE,stringsAsFactors=FALSE)
ex <- readRDS(file.path(F,'r_objects/receiver_logCP10K_new.rds'))
stopifnot(nrow(pp)==245435,all(is.finite(pp$pred_label)),!anyDuplicated(pp[,1:3]),
   all(dim(ex)==c(11414,810)),sum(pp$pred_label>0.75)==40214)
ba <- read.delim(file.path(F,'prs_outputs/NEW_PRS_INPUT_AXES.tsv'))
stopifnot(all(as.matrix(pp[pp$pred_label>.75,1:3])==as.matrix(ba)))
raw0 <- readRDS(file.path(F,'prs_outputs/PRS_raw_new.rds'))
f0 <- SigXTalkR::Filter_results(raw0,PRS_thres=.01,remove_genes=TRUE)
stopifnot(nrow(raw0)==34787L,nrow(f0)==6192L)
active <- pp[pp$pred_label>pa,1:3]
stopifnot(all(unlist(active) %in% rownames(ex)))
builder <- source_function(file.path(O,'scripts/05_sigxtalk_prs.R'),'bounded_prs',globalenv())
fun <- builder(cfg)
ref <- 'PRS_calc_runtime_resource_function.R'
stopifnot(sha256_file(file.path(wd,'audit',ref))==sha256_file(file.path(F,'audit',ref)))
# Record diagnostics before the unchanged pinned importance collector.
reporter <- new.env(parent=ns)
reporter$Calculate_Importance <- function(ModelList) {
  d <- data.frame(pair=names(ModelList),i=seq_along(ModelList),
       model_class=vapply(ModelList,function(x)class(x)[1],character(1)),
       error=vapply(ModelList,function(x) if(inherits(x,"error"))gsub("[\n\r\t]"," ",conditionMessage(x)) else NA_character_,character(1)))
  write_tsv(d,file.path(wd,"pair_diagnostics.tsv"))
  get("Calculate_Importance",envir=ns)(ModelList)
}
environment(fun) <- reporter
cat("UTC",utc_now(),"PA",pa,"active",nrow(active),"pairs",nrow(unique(active[,2:3])),"\n")
stopifnot(!file.exists(file.path(wd,"raw.rds")))
set.seed(as.integer(cfg$seed))
raw <- fun(ex,active,cutoff=cfg$prs$coexpression_cutoff)
stopifnot(nrow(raw)>0,all(is.finite(raw$Weight)),all(raw$Weight>1e-5),!anyDuplicated(raw[,1:3]))
saveRDS(raw,file.path(wd,"raw_pending.rds"))
stopifnot(file.rename(file.path(wd,"raw_pending.rds"),file.path(wd,"raw.rds")))
cat("UTC",utc_now(),"positive",nrow(raw),"\n")
