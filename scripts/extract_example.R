# Rebuild the non-identifying worked input from a post-QC Seurat object.
suppressPackageStartupMessages(library(SeuratObject))
args<-commandArgs(TRUE)
stopifnot(length(args)==2L)
obj<-readRDS(args[1])
age<-read.delim(args[2],check.names=FALSE)
id<-vapply(strsplit(colnames(obj),"-"),function(z) grep("^TSP",z,value=TRUE),character(1))
print(table(id))
years<-age[[3]][match(id,age$ID)]
stopifnot(!anyNA(years),length(unique(id))==3,ncol(obj)==12441)
genes<-c("MTATP6P1","IL1B","RPL11","RPS14","GRN","SPINT2")
assay<-obj@assays$RNA
raw_counts<-as.matrix(assay@counts[genes,,drop=FALSE])
normal<-as.matrix(assay@data[genes,,drop=FALSE])
group<-ifelse(years>=60,"Old","Young")
print(table(group))
data<-data.frame(group=group,t(raw_counts),t(normal),row.names=NULL)
names(data)<-c("group",paste0("count_",genes),paste0("expr_",genes))
# Remove the original cell order. No donor or cell identifiers are exported.
set.seed(88)
data<-data[sample.int(nrow(data)),]
write.table(data,"inputs/bladder.tsv",sep="\t",row.names=FALSE,quote=FALSE)
