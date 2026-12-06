args <- commandArgs(trailingOnly=TRUE)
root <- normalizePath(args[1])
out <- normalizePath(args[2])
source(file.path(root, 'scripts/sigxtalk_common.R'))
cfgfile <- file.path(root,'configs/sigxtalk.actual.json')
cfg <- jsonlite::fromJSON(cfgfile)
cfg$official_source <- file.path(root,cfg$official_source)
cfg$pairing_tsv <- file.path(dirname(root),"IVDD_CROSSCOHORT_SIGXTALK_SPATIAL_FCDB_V2","data_cache","legacy_bridge","00_audit",basename(cfg$pairing_tsv))
cfg$mode_dir <- out
setwd(out)
for (d in c("logs","folds","audit")) dir.create(d,showWarnings=FALSE)
load_runtime(cfg)
stopifnot(as.character(packageVersion("CellChat"))=="2.1.2")
mod <- file.path(root,cfg$module_dir)
formal <- file.path(mod,'formal_new')
inp <- file.path(root,cfg$input_dir)
prov <- file.path(formal,'audit/NEW_INPUT_PROVENANCE.json')
pro <- jsonlite::fromJSON(prov)
oldObj <- file.path(formal,'r_objects/cellchat_full_new.rds')
oldTable <- file.path(formal,'tables/CELLCHAT_ALL_SOURCE_TARGET_LR.tsv')
ccsource <- Sys.glob(file.path(mod,"official_upstream/CellChat-a0d*"))
inputs <- c(file.path(inp,c("counts.mtx.gz","genes.tsv","meta.tsv")),cfg$pairing_tsv,cfgfile,prov,oldObj,oldTable,file.path(inp,"RECOMPUTED_DONOR_ELIGIBILITY.tsv"),
            file.path(root,c("scripts/sigxtalk_common.R","scripts/03_prepare_sigxtalk.R")),
            file.path(cfg$official_source,"R/MLNconstruct.R"),
            file.path(ccsource,c("data/CellChatDB.human.rda","R/modeling.R","R/utilities.R","R/analysis.R")))
hash <- unname(vapply(inputs, sha256_file, ''))
stopifnot(identical(hash[1:5], c(unname(unlist(pro$new_input_file_hashes)),pro$config_sha256)))
manifest <- data.frame(path=inputs,bytes=file.size(inputs),sha256=hash,description=c(
  "GSE230808 fixed integer counts, 36601 x 2520", "36601 ordered features","2520 cell IDs with original labels",
  "Donor to AF/NP sample pairs","Original formal configuration","Original hashes and dimensions",
  "Pooled object, 3 group axes and full interaction arrays","Original 9-direction returned LR records",
  "Donor eligibility and quartiles","R loader and body audit","Original formal preparation script",
  "Pinned SigXTalkR Infer_CCI","CellChat 2.1.2 human DB",rep("CellChat 2.1.2 source",3)))
write_tsv(manifest,"INPUT_MANIFEST.tsv")
chk <- list()
check <- function(label,obs,exp,ok=isTRUE(obs==exp)) {
  chk[[length(chk)+1L]] <<- data.frame(check=label,expected=exp,observed=obs,status=if(ok) 'PASS' else 'FAIL')
  write_tsv(do.call(rbind,chk),"BASELINE_CHECK.tsv")
  if(!ok) stop(label)
}
check('Original raw matrix, genes, identities, pairing and configuration SHA256 matches',5,5)
x <- as(Matrix::readMM(gzfile(inputs[1])),'CsparseMatrix')
genes <- readLines(inputs[2])
m <- read.delim(inputs[3],check.names=FALSE,stringsAsFactors=FALSE)
check("Integer, nonnegative counts and positive cell totals",all(x@x==floor(x@x)&x@x>=0) && all(Matrix::colSums(x)>0),TRUE)
check("Features",nrow(x),36601)
check("Cells",ncol(x),2520)
check("No duplicate original IDs",anyDuplicated(genes)+anyDuplicated(m$cell_id),0)
rownames(x) <- genes; colnames(x) <- m$cell_id; rownames(m) <- m$cell_id
pair <- read.delim(inputs[4])
pair <- pair[match(m$donor_id,pair$donor_id),]
check("GSM pairing, series and condition",all(m$gsm==ifelse(m$bridge_group=="AF_stromal",pair$AF_gsm,pair$NP_gsm) & m$geo_series=="GSE230808" & m$condition=="diseased"),TRUE)
q <- read.delim(inputs[9]);write_tsv(q,"audit/original_eligibility.tsv")
q <- q[match(m$donor_id,q$donor_id),]
hi <- m$bridge_group=="NP_GEP2_high";lo <- m$bridge_group=="NP_GEP2_low"
check("Original high/low labels meet frozen quartiles",all(m$GEP2_top25_UCell[hi]>=q$q75[hi]) && all(m$GEP2_top25_UCell[lo]<=q$q25[lo]),TRUE)
groups <- c("AF_stromal","NP_GEP2_high","NP_GEP2_low")
counts <- as.matrix(table(m$donor_id,m$bridge_group))[,groups]
donors <- rownames(counts)
check("Donor IDs",paste(donors,collapse=","),"SP21.007,SP21.011,SP21.013,SP21.014,SP21.016,SP21.017")
check("AF/high/background cell counts",paste(colSums(counts),collapse="/"),"900/810/810")
check("Original donor composition",all(counts[,1]==150) && all(counts[,2:3]==ifelse(donors=='SP21.014',60,150)),TRUE)
write_tsv(data.frame(donor_id=donors,counts),"donor_group_counts.tsv")
write_tsv(m[,c("cell_id","gsm","donor_id","bridge_group","GEP2_top25_UCell")],"fixed_cell_labels.tsv")
old <- readRDS(oldObj)
check("Saved full cell identity and label order",identical(rownames(old@meta),m$cell_id) && identical(as.character(old@meta$labels),m$bridge_group),TRUE)
aligned <- CellChatDB.human
aligned$interaction <- aligned$interaction[rownames(old@DB$interaction),,drop=FALSE]
check("Installed human DB identical after aligning interaction keys",isTRUE(all.equal(old@DB, aligned,tolerance=0)),TRUE)
ref <- read.delim(oldTable,quote="",check.names=FALSE)
z <- subsetCommunication(old,thresh=1)
check("Nine-direction export matches frozen table",isTRUE(all.equal(as.data.frame(lapply(z,function(v) if(is.factor(v)) as.character(v) else v)),ref,tolerance=1e-12,check.attributes=FALSE)),TRUE)
for (g in groups[-1]) {
  a <- z[z$source==groups[1] & z$target==g,]
  check(paste(g,"returned/displayed"),paste(nrow(a),sum(a$pval<0.05),sep='/'),if(g==groups[2]) '103/73' else '62/20')
}
fn <- c("createCellChat","subsetData","identifyOverExpressedGenes","identifyOverExpressedInteractions","computeCommunProb","filterCommunication","computeCommunProbPathway","aggregateNet","subsetCommunication")
writeLines(unlist(lapply(fn,function(n)c(n,capture.output(args(get(n,asNamespace("CellChat"))))))),"audit/installed_defaults.txt")
writeLines(c(capture.output(sessionInfo()),capture.output(RNGkind()),"Infer_CCI seed 20261017. Future sequential. One BLAS/OpenMP thread."),"ENVIRONMENT.txt")
db <- old@DB$interaction
subunits <- function(k) {
  if(!k %in% rownames(old@DB$complex)) return(k)
  a <- as.character(unlist(old@DB$complex[k,,drop=FALSE]))
  paste(a[!is.na(a)&nzchar(a)],collapse="|")
}
components <- unique(c(as.character(db$ligand),as.character(db$receptor)))
components <- setNames(vapply(components,subunits,''),components)
write_tsv(data.frame(key=names(components),subunits=components),"audit/database_subunits.tsv")
runs <- c("FULL",donors)
run <- function(id) {
  dest <- file.path("folds",id)
  keep <- if(id=="FULL") seq_len(nrow(m)) else which(m$donor_id!=id)
  a <- m[keep,,drop=FALSE]
  done <- paste0(dest,".done.tsv")
  if(file.exists(done)) {
    cat(id,"checkpoint\n")
    if(id=="FULL") check("Replayed full net, maximum absolute difference (checkpoint)",read.delim(done)$max_net_diff,0)
    return(read.delim(done))
  }
  cat(id,utc_now(),"start\n")
  t0 <- proc.time()[3]
  obj <- Seurat::CreateSeuratObject(counts=x[,keep,drop=FALSE],meta.data=a,min.cells=0,min.features=0)
  obj <- Seurat::NormalizeData(obj,normalization.method='LogNormalize',scale.factor=10000,verbose=FALSE)
  obj <- Seurat::FindVariableFeatures(obj,selection.method='vst',nfeatures=2000,verbose=FALSE)
  Seurat::Idents(obj) <- 'bridge_group'
  set.seed(as.integer(cfg$seed))
  cci <- SigXTalkR::Infer_CCI(obj,use_spatial=FALSE,db_use='human')
  stopifnot(identical(rownames(cci@meta),a$cell_id),identical(as.character(cci@meta$labels),a$bridge_group),identical(cci@DB,old@DB))
  diff <- NA_real_
  if (id=="FULL") {
    check("Replayed full net identical axes",identical(dimnames(cci@net$prob),dimnames(old@net$prob)),TRUE)
    diff <- max(abs(cci@net$prob-old@net$prob),abs(cci@net$pval-old@net$pval))
    check("Replayed full net, maximum absolute difference",diff,0)
    writeLines(capture.output(str(cci@options)),"audit/full_options.txt")
  }
  lr <- CellChat::subsetCommunication(cci,thresh=1)
  gz <- gzfile(paste0(dest,".lr.tsv.gz"),'wt')
  write_tsv(lr,gz); close(gz)
  net <- cci@net
  saveRDS(list(net=net,netP=cci@netP,LR=cci@LR,var.features=cci@var.features,options=cci@options,meta=cci@meta),paste0(dest,".results.rds"))
  ary <- do.call(rbind,lapply(groups[-1],function(g)
    data.frame(target=g,interaction_name=dimnames(net$prob)[[3]],array_prob=net$prob[groups[1],g,],array_p=net$pval[groups[1],g,])))
  gz <- gzfile(paste0(dest,".net.tsv.gz"),'wt');write_tsv(ary,gz);close(gz)
  cts <- as.numeric(table(a$bridge_group)[groups])
  rr <- data.frame(run=id,omitted_donor=if(id=="FULL") "NONE" else id,n_donors=length(unique(a$donor_id)),n_cells=nrow(a),AF_stromal=cts[1],NP_GEP2_high=cts[2],NP_GEP2_low=cts[3],n_LR_screened_in=dim(net$prob)[3],n_all_directions_returned=nrow(lr),cell_id_order_sha256=digest::digest(paste(a$cell_id,collapse="\n"),serialize=FALSE,algo="sha256"),seconds=unname(proc.time()[3]-t0),max_net_diff=diff,status="COMPLETED")
  write_tsv(rr,done)
  cat(id,utc_now(),"complete\n")
  rr
}
rr <- list()
for (r in runs) {
  log <- file(paste0('logs/',r,'.log'),open="at")
  sink(log);sink(log,type="message")
  res <- tryCatch(run(r),error=function(e){message(conditionMessage(e));NULL})
  sink(type="message");sink();close(log)
  if(is.null(res)) {if(r=="FULL") stop('Full replay failed. See logs/FULL.log'); next}
  rr[[r]] <- res
  write_tsv(do.call(rbind,rr),"full_and_lodo_input_manifest.tsv")
  gc()
}
stopifnot(length(rr)==7)
