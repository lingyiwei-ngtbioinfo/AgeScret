# Run on local source files. Retain only the necessary summary variables.
args <- commandArgs(TRUE)
stopifnot(length(args)==2)
fig <- args[1]; six <- args[2]
dir.create("inputs",showWarnings=FALSE)
one <- file.path(fig,"Fig1.nFeatures_nCells.human_summary")
two <- file.path(fig,"Fig2.cellType")
for (name in c("studyID-abbr.txt","nFeatures_nCells.human_summary.txt","study-tissue.agePer.txt","tissue-abbr.txt"))
  stopifnot(file.copy(file.path(one,name),"inputs",overwrite=TRUE))
stopifnot(file.copy(file.path(two,"celltype_per.txt"),"inputs",overwrite=TRUE))
a <- read.delim(file.path(one,"allCells_age.txt"),colClasses=c("character","NULL","character","NULL","NULL","NULL"))
write.table(unique(a),"inputs/ages.tsv",row.names=FALSE,sep="\t",quote=FALSE)
d <- readRDS(file.path(two,"agingMarker_exp.rds"))
print(unique(grep("fibroblast",d$cellType,ignore.case=TRUE,value=TRUE)))
d <- subset(d,tolower(cellType)=="fibroblast" & ageGrp %in% c("Young","Old"),select=c(gene,ageGrp,exp))
stopifnot(nrow(d)>0)
rownames(d)<-NULL
saveRDS(d,"inputs/fibroblast.rds")
d <- readRDS(file.path(two,"celltypingMarker_exp.rds"))
m <- vapply(split(seq_len(nrow(d)),d$cellType),function(i) colMeans(d[i,3:(ncol(d)-1)],na.rm=TRUE),numeric(ncol(d)-3))
rownames(m)<-names(d)[3:(ncol(d)-1)]
saveRDS(m,"inputs/marker_means.rds")
folder <- "scrna_mc_oldGreater_tissuelevel_corrpositive0.7_coverage0.6_corr_matrix_sub_over_threshold0.7"
net <- read.csv(file.path(six,"liu_genePair",paste0(folder,".csv")))
net <- subset(net,study=="3.human_GSE81547" & tissue=="Pancreas",select=c(source,target,pearsonCor,cellType))
stopifnot(nrow(net)>0)
write.csv(net,"inputs/pancreas_edges.csv",row.names=FALSE)
tab <- read.delim(file.path(six,"filtered_exp.celltypeMarkers_vs_genesInOtherCelltypes.pseudotimeBy_1celltypeMarker",folder,"exp","3.human_GSE81547~Pancreas.exp.txt"))
for(g in c("RPL11","RPS14","GRN","SPINT2")){
  ranks <- lapply(Sys.glob(file.path(six,"ageGrp_byMed.filtered_exp","3.human_GSE81547-disease-Pancreas","Pancreas.*",paste0(g,".txt"))),function(path){
    v <- read.delim(path,header=FALSE)
    setNames(seq_len(nrow(v)),v$V1[order(v$V2)])
  })
  rank <- do.call(c,ranks)
  stopifnot(length(ranks)==4,!anyDuplicated(names(rank)))
  d <- tab[tab$cell %in% names(rank),c("cellType","geneSet_cellType","cell","exp")]
  d$cell_ID <- unname(rank[d$cell]);d$cell <- NULL;rownames(d)<-NULL
  stopifnot(nrow(d)>0)
  saveRDS(d,paste0("inputs/",g,".rds"))
}
