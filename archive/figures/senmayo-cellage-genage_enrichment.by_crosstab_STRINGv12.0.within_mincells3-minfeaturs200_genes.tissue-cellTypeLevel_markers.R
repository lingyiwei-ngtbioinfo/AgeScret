library(ggplot2)
library(RColorBrewer)




# studyID <- read.table("work/output/summary.paperGraphs/Fig1.nFeatures_nCells.human_summary/studyID-abbr.txt", header = T, sep = "\t")[, "abbr"]
# names(studyID) <- read.table("work/output/summary.paperGraphs/Fig1.nFeatures_nCells.human_summary/studyID-abbr.txt", header = T, sep = "\t")[, "studyID"]
# tissue.df <- read.table("work/output/summary.paperGraphs/Fig1.nFeatures_nCells.human_summary/tissue-abbr.txt", row.names = 1, sep = "\t", header = T)
studyID <- read.table("work/output/summary.paperGraphs/Fig1.nFeatures_nCells.human_summary/studyID-abbr.txt", header = T, sep = "\t")[, "abbr"]
names(studyID) <- read.table("work/output/summary.paperGraphs/Fig1.nFeatures_nCells.human_summary/studyID-abbr.txt", header = T, sep = "\t")[, "studyID"]
tissue.df <- read.table("work/output/summary.paperGraphs/Fig1.nFeatures_nCells.human_summary/tissue-abbr.txt", row.names = 1, sep = "\t", header = T)
# tissue.df <- tissue.df[-which(row.names(tissue.df) == "Skeletal_muscle"), ]
tissue.df$row.names1 <- tools::toTitleCase(gsub("_", " ", row.names(tissue.df)))
tissue.df1 <- unique(tissue.df[, c("abbr", "row.names1")])$abbr
names(tissue.df1) <- unique(tissue.df[, c("abbr", "row.names1")])$row.names1




# path <- "work/output/summary.paperGraphs/Fig.senmayo-cellage-genage_enrichment/from_liuyuting/"
# geneset.path <- "work/data/papers/others/SenMayo/我给liuyuting的，她用来做了marker filtering（没做synonyms）/"
# string.path <- "work/output/summary.paperGraphs/Fig.senmayo-cellage-genage_enrichment/output.STRING-db_v12.0/"
# gene.path <- "work/output/summary.paperGraphs/Fig.senmayo-cellage-genage_enrichment/data.gene_list/gene_list.mincells3_minfeaturs200/"
# save.path <- "work/output/summary.paperGraphs/Fig.senmayo-cellage-genage_enrichment/output.enrichment/by_STRING-db_v12.0/"
path <- "work/output/summary.paperGraphs/Fig.senmayo-cellage-genage_enrichment/from_liuyuting/"
geneset.path <- "work/data/reference_sets/"
string.path <- "work/output/summary.paperGraphs/Fig.senmayo-cellage-genage_enrichment/output.STRING-db_v12.0/"
gene.path <- "work/output/summary.paperGraphs/Fig.senmayo-cellage-genage_enrichment/data.gene_list/gene_list.mincells3_minfeaturs200/"
save.path <- "work/output/summary.paperGraphs/Fig.senmayo-cellage-genage_enrichment/output.enrichment/by_STRING-db_v12.0/"

raw.string.path <- "work/resources/STRING/v12.0/"
all.genes <- list()
for (f in dir(raw.string.path, "human_unique_scoreGE")) {
	gp <- read.table(paste0(raw.string.path, f), header = T, sep = "\t")
	score <- strsplit(gsub("human_unique_scoreGE", "", f), "[.]")[[1]][1]
	all.genes[[score]] <- sort(unique(unlist(gp)))
}


# network.ct <- read.csv(paste0(path, "scrna_mc_oldGreater_tissuelevel_corrpositive0.7_coverage0.8_corr_matrix_sub_over_threshold0.7.csv"), stringsAsFactors = F)
# network.ct$study1 <- paste(studyID[sapply(strsplit(network.ct$study, ":"), `[`, 1)], sapply(strsplit(network.ct$study, ":"), `[`, 2), sep = ":")
# network.ct$study1 <- gsub(":NA", "", network.ct$study1)
# network.ct[network.ct$tissue == "Cerebrospinal Fluid", "tissue"] <- "CSF"
# network.ct$tissue1 <- tissue.df1[network.ct$tissue]



file <- dir(path, "RNCGTrue.csv$")[grepl("tissuelevel", dir(path, "RNCGTrue.csv$"))]
flag <- "celltypeLevel"

x <- read.csv(paste0(path, file))
x$study1 <- paste(studyID[sapply(strsplit(x$study, ":"), `[`, 1)], sapply(strsplit(x$study, ":"), `[`, 2), sep = ":")
x$study1 <- gsub(":NA", "", x$study1)
x[x$tissue == "Cerebrospinal Fluid", "tissue"] <- "CSF"
x$tissue1 <- tissue.df1[x$tissue]
x[x$study == "18.human_CrossTissueImmuneCells" & x$tissue == "Lung", "tissue"] <- "Lungs"
	
df <- data.frame()
for (std in unique(x$study)) {
	std1 <- gsub("[+]", "[+]", strsplit(std, ":")[[1]][1])
	# gene.file <- paste0(gene.path, dir(gene.path, pattern = std1))
	# genes <- readLines(gene.file)
	
	for (t in unique(x[x$study == std, "tissue"])) {
		t1 <- tissue.df1[t]
		for (ct in unique(unique(x[x$study == std & x$tissue == t, "cellType"]))) {
			markers <- unique(x[x$study == std & x$tissue == t & x$cellType == ct, "marker_and_related"])

			for (geneset.file in dir(geneset.path)) { # SenMayo, CellAge, GenAge
				geneset.genes <- readLines(paste0(geneset.path, geneset.file))
				geneset <- strsplit(geneset.file, "_|[1-9]")[[1]][1]
				geneset1 <- ifelse(geneset != "SenMayo", tolower(geneset), geneset)
			
				for (score in as.numeric(names(all.genes))) {
					all.genes1 <- all.genes[[as.character(score)]]
					markers1 <- intersect(all.genes1, markers)
					geneset.genes1 <- intersect(all.genes1, geneset.genes)
				
					inGeneset_inMarkers <- intersect(geneset.genes1, markers1)
					inGeneset_NOTinMarkers <- setdiff(geneset.genes1, markers1) # 含有一部分不在all genes里面的基因，所以构成的cross-table不是那么严谨
					NOTinGeneset_inMarkers <- setdiff(markers1, geneset.genes1)
					NOTinGeneset_NOTinMarkers <- setdiff(all.genes1, c(geneset.genes, markers))
				
					mtx <- matrix(c(length(inGeneset_inMarkers), length(inGeneset_NOTinMarkers), length(NOTinGeneset_inMarkers), length(NOTinGeneset_NOTinMarkers)), nrow = 2, byrow = T)
					colnames(mtx) <- c("in_markers", "NOTin_markes")
					row.names(mtx) <- c("in_geneset", "NOTin_geneset")
				
					p <- fisher.test(mtx)$p.value
					p.gr <- fisher.test(mtx, alternative = "greater")$p.value
					p.ls <- fisher.test(mtx, alternative = "less")$p.value
			
					df <- rbind(df, data.frame(geneset = geneset, STRING_score = score, STRING_shell = 0, level = flag, study = std, study.abbr = studyID[strsplit(std, ":")[[1]][1]], tissue = t, tissue.abbr = t1, celltype = ct, inGeneset_inMarkers = length(inGeneset_inMarkers), inGeneset_NOTinMarkers = length(inGeneset_NOTinMarkers), NOTinGeneset_inMarkers = length(NOTinGeneset_inMarkers), NOTinGeneset_NOTinMarkers = length(NOTinGeneset_NOTinMarkers), p = p, p_greater = p.gr, p_less = p.ls, stringsAsFactors = F))
				}
			
				for (string.file in dir(string.path, "nodes.csv")) {
					score <- as.numeric(strsplit(gsub("string.ge", "", string.file), "_")[[1]][1])
					shell <- as.numeric(strsplit(gsub(".nodes.csv", "", string.file), "_step")[[1]][2])
					string <- read.csv(paste0(string.path, string.file), header = T, stringsAsFactors = F)
					string.genes <- string[string[, geneset1] != -1, "Id"]
				
					all.genes1 <- all.genes[[as.character(score)]]
					markers1 <- intersect(all.genes1, markers)
				
					inGeneset_inMarkers <- intersect(string.genes, markers1)
					inGeneset_NOTinMarkers <- setdiff(string.genes, markers1) # 含有一部分不在all genes里面的基因，所以构成的cross-table不是那么严谨
					NOTinGeneset_inMarkers <- setdiff(markers1, string.genes)
					NOTinGeneset_NOTinMarkers <- setdiff(all.genes1, c(string.genes, markers1))
				
					mtx <- matrix(c(length(inGeneset_inMarkers), length(inGeneset_NOTinMarkers), length(NOTinGeneset_inMarkers), length(NOTinGeneset_NOTinMarkers)), nrow = 2, byrow = T)
					colnames(mtx) <- c("in_markers", "NOTin_markes")
					row.names(mtx) <- c("in_geneset", "NOTin_geneset")
				
					p <- fisher.test(mtx)$p.value
					p.gr <- fisher.test(mtx, alternative = "greater")$p.value
					p.ls <- fisher.test(mtx, alternative = "less")$p.value
			
					df <- rbind(df, data.frame(geneset = geneset, STRING_score = score, STRING_shell = shell, level = flag, study = std, study.abbr = studyID[strsplit(std, ":")[[1]][1]], tissue = t, tissue.abbr = t1, celltype = ct, inGeneset_inMarkers = length(inGeneset_inMarkers), inGeneset_NOTinMarkers = length(inGeneset_NOTinMarkers), NOTinGeneset_inMarkers = length(NOTinGeneset_inMarkers), NOTinGeneset_NOTinMarkers = length(NOTinGeneset_NOTinMarkers), p = p, p_greater = p.gr, p_less = p.ls, stringsAsFactors = F))
				}
			}
		}	
	}
}
df$q <- p.adjust(df$p, method = "bonferroni")
df$q_greater <- p.adjust(df$p_greater, method = "bonferroni")
df$q_less <- p.adjust(df$p_less, method = "bonferroni")
write.table(df, paste0(save.path, flag, "_markers_enrichment.txt"), row.names = F, col.names = T, sep = "\t", quote = F)


