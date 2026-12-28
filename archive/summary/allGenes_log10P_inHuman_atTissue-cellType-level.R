path <- "work/output/summary/"
save.path <- "work/output/summary/20230328_10humanStudies_tissue-cellType-level_1ageGrpGE50cells/agingMarkers-related_genePairCor_pLT0.2_1ageGrpGE50genes.sep/"

df <- data.frame()
p.df <- data.frame()
fc.df <- data.frame()
all.df <- data.frame()
for (p in readLines(paste0(path, "20230328_10humanStudies_tissue-level_path.txt"))) {
	study <- strsplit(p, "/")[[1]][3]
	group <- "normal"
	if (study == "3.human_GSE81547" | study == "HCA.human_disease.PulmonaryFibrosisGSE135893" | grepl("young-frail|MS5", p)) {
		group <- "disease"
	}

	if (study == "16.human_peripheralBlood" | study == "HCA.human_normal+disease.TCellsHumanCentralNervousSystem") {
		study <- paste0(study, ":", strsplit(p, "/")[[1]][5])
	}
	for (f in dir(p, "txt")) {
		if (! grepl("[A-z][.][A-Z]", f)) { next } # or: if (length(strsplit(f, "[.]")[[1]]) == 3) { next }
		tissue <- paste0(stringr::str_to_title(strsplit(strsplit(f, "[.]")[[1]][1], "_")[[1]]), collapse = " ")
		cellType <- paste0(stringr::str_to_title(strsplit(strsplit(f, "[.]")[[1]][2], "_")[[1]]), collapse = " ")
		if (tissue == "Lungs") {
			tissue <- "Lung"
		}
		if (tissue == "Csf") {
			tissue <- "Cerebrospinal Fluid"
		}
		df <- rbind(df, data.frame(study = study, group = group, tissue = tissue, cellType = cellType, stringsAsFactors = F))
		label <- paste(study, group, tissue, cellType, sep = ":")

		x <- read.table(paste0(p, f), header = T, sep = "\t", stringsAsFactors = F)
		x <- x[x$num.old >= 50 & x$num.young >= 50, ]
		
		p.df1 <- data.frame(x$gene, ifelse(x$log2FC_O2Y > 0, abs(log10(x$p.Ogr)), -abs(log10(x$p.Ygr))), stringsAsFactors = F)
		colnames(p.df1) <- c("gene", label)
		if (nrow(p.df) == 0) {
			p.df <- p.df1
		} else {
			p.df <- merge(p.df, p.df1, by = "gene", all = T)
		}

		fc.df1 <- data.frame(x$gene, x$log2FC_O2Y)
		colnames(fc.df1) <- c("gene", label)
		if (nrow(fc.df) == 0) {
			fc.df <- fc.df1
		} else {
			fc.df <- merge(fc.df, fc.df1, by = "gene", all = T)
		}

		if (nrow(x) > 0) {
			all.df <- rbind(all.df, cbind(study = study, group = group, tissue = tissue, cellType = cellType, x, stringsAsFactors = F))
		}
	}

}
write.table(df, paste0(save.path, "study-tissue-cellType_list.txt"), quote = F, sep = "\t", row.names = F, col.names = T)
write.table(p.df, paste0(save.path, "gene-tissue-cellType_mtx.log10P_greaterSide.txt"), quote = F, sep = "\t", row.names = F, col.names = T)
write.table(fc.df, paste0(save.path, "gene-tissue-cellType_mtx.log2FC_old2young.txt"), quote = F, sep = "\t", row.names = F, col.names = T)
write.table(all.df, paste0(save.path, "old2young-cellType_list.log2FC_t-test_cellNum.txt"), quote = F, sep = "\t", row.names = F, col.names = T)


