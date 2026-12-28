path <- "work/output/summary/"
save.path <- "work/output/summary/20230328_10humanStudies_tissue-cellType-level_1ageGrpGE50cells/agingMarkers-related_genePairCor_pLT0.2_1ageGrpGE50genes.sep/"
ageMk.path <- "work/data/"

ageMk <- c()
for (f in dir(ageMk.path, "agingMarkers_minamino_by")) {
	ageMk <- c(ageMk, as.character(read.table(paste0(ageMk.path, f), header = F)$V1))
}
ageMk <- unique(ageMk)



for (p in readr::read_lines(paste0(path, "20230328_10humanStudies_tissue-cellType-level_path.cor.txt"))) {
	study <- strsplit(p, "/")[[1]][3]
	group <- "normal"
	if (study == "3.human_GSE81547" | study == "HCA.human_disease.PulmonaryFibrosisGSE135893" | grepl("young-frail|MS5", p)) {
		group <- "disease"
	}

	if (study == "16.human_peripheralBlood" | study == "HCA.human_normal+disease.TCellsHumanCentralNervousSystem") {
		study <- paste0(study, ":", strsplit(p, "/")[[1]][5])
	}
	cor.df <- data.frame()
	for (f in dir(p, "txt")) {
print(f)
		id <- as.numeric(strsplit(f, "[.]")[[1]][3])
		tissue <- paste0(stringr::str_to_title(strsplit(strsplit(f, "[.]")[[1]][1], "_")[[1]]), collapse = " ")
		cellType <- paste0(stringr::str_to_title(strsplit(strsplit(f, "[.]")[[1]][2], "_")[[1]]), collapse = " ")
		if (tissue == "Lungs") {
			tissue <- "Lung"
		}
		if (tissue == "Csf") {
			tissue <- "Cerebrospinal Fluid"
		}
		label <- paste(study, group, tissue, cellType, sep = ":")

		if (id == 1) {
			x <- read.table(paste0(p, f), header = T, sep = "\t", stringsAsFactors = F)
		} else {
			x <- read.table(paste0(p, f), header = F, sep = "\t", stringsAsFactors = F)
		}
		if (sum(x$gene1 %in% ageMk | x$gene2 %in% ageMk) == 0) { next }
		x1 <- x[x$gene1 %in% ageMk | x$gene2 %in% ageMk, ]
		cor.df1 <- data.frame(study = study, group = group, tissue = tissue, cellType = cellType, x1, stringsAsFactors = F)
		
		if (nrow(cor.df) == 0) {
			cor.df <- cor.df1
		} else {
			cor.df <- rbind(cor.df, cor.df1)
		}
	}
	write.table(cor.df, paste0(save.path, "agingMarkers-related_genePairCor_pLT0.2_1ageGrpGE50genes.", study, ".txt"), quote = F, sep = "\t", row.names = F, col.names = T)
}

