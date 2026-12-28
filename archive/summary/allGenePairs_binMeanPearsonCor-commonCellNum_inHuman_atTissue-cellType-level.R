library(readr)
library(reshape2)



path <- "work/output/summary/"
save.path1 <- "work/output/summary/20230328_10humanStudies_tissue-cellType-level_1ageGrpGE50cells/allGenePairs_binMeanPearsonCor_mtx_pLT0.2_1ageGrpGE50genes/"
save.path2 <- "work/output/summary/20230328_10humanStudies_tissue-cellType-level_1ageGrpGE50cells/allGenePairs_commonCellNum_mtx_pLT0.2_1ageGrpGE50genes/"

for (p in readr::read_lines(paste0(path, "20230328_10humanStudies_tissue-cellType-level_path.cor.txt"))) {
	study <- strsplit(p, "/")[[1]][3]
	group <- "normal"
	if (study == "3.human_GSE81547" | study == "HCA.human_disease.PulmonaryFibrosisGSE135893" | grepl("young-frail|MS5", p)) {
		group <- "disease"
	}
	if (study == "16.human_peripheralBlood" | study == "HCA.human_normal+disease.TCellsHumanCentralNervousSystem") {
		study <- paste0(study, ":", strsplit(p, "/")[[1]][5])
	}
	for (f in dir(gsub("sep/", "", p), "txt")) {
print(f)
		tissue <- paste0(stringr::str_to_title(strsplit(strsplit(f, "[.]")[[1]][1], "_")[[1]]), collapse = " ")
		cellType <- paste0(stringr::str_to_title(strsplit(strsplit(f, "[.]")[[1]][2], "_")[[1]]), collapse = " ")
		if (tissue == "Lungs") {
			tissue <- "Lung"
		}
		if (tissue == "Csf") {
			tissue <- "Cerebrospinal Fluid"
		}
		label <- paste(study, group, tissue, cellType, sep = ":")

		x <- read_delim(paste0(p, "../", f), delim = "\t", col_names = T)
		cor <- acast(x[, c("gene1", "gene2", "cor_pearson.binMean")], gene1 ~ gene2)
		commonCell_oldNum <- acast(x[, c("gene1", "gene2", "cell_n.o")], gene1 ~ gene2)
		commonCell_youngNum <- acast(x[, c("gene1", "gene2", "cell_n.y")], gene1 ~ gene2)
		write.table(cor, paste0(save.path1, "allGenePairs_binMeanPearsonCor_mtx_pLT0.2_1ageGrpGE50genes.", label, ".txt"), quote = F, sep = "\t", row.names = T, col.names = NA)
		write.table(commonCell_oldNum, paste0(save.path2, "allGenePairs_commonCellNum_mtx_pLT0.2_1ageGrpGE50genes.oldGrp.", label, ".txt"), quote = F, sep = "\t", row.names = T, col.names = NA)
		write.table(commonCell_youngNum, paste0(save.path2, "allGenePairs_commonCellNum_mtx_pLT0.2_1ageGrpGE50genes.youngGrp.", label, ".txt"), quote = F, sep = "\t", row.names = T, col.names = NA)
	}
}

