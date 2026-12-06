args=commandArgs(TRUE)
setwd(args[1])
suppressPackageStartupMessages({library(Matrix);library(UCell)})
stopifnot(packageVersion("UCell")=="2.4.0")
data.table::setDTthreads(1)
genes=readLines("genes")
cells=readLines("cells")
feat=readLines("members")
stopifnot(all(feat %in% genes))
p=readBin("p",integer(),length(cells)+1L)
n=tail(p,1)
x=sparseMatrix(i=readBin("i",integer(),n)+1L,p=p,x=readBin("x",numeric(),n),
               dims=c(length(genes),length(cells)),dimnames=list(genes,cells))
cat("UCell",dim(x),length(feat),as.character(Sys.time()),"\n")
if (grepl("^GSM7235346:",cells[1])) {
  r=StoreRankings_UCell(x,maxRank=1500,ncores=1,chunk.size=200,ties.method="average")
  cat("Diagnostic maximum stored rank for this donor",max(r),"\n")
  rm(r)
}
s=ScoreSignatures_UCell(matrix=x,features=list(GEP2=feat),maxRank=1500,
                        ncores=1,chunk.size=200,ties.method="average")
stopifnot(identical(rownames(s),cells))
write.table(data.frame(cell_id=cells,UCell=s[,1]),"scores",sep="\t",row.names=FALSE,quote=FALSE)
writeLines(capture.output(sessionInfo()),"session")
