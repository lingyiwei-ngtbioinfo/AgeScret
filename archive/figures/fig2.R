library(ggplot2)
library(tools) # for toTitleCase
library(Seurat)
library(reshape2)
library(RColorBrewer)
library(gplots)
library(colorRamps) # for blue2yellow
library(fields) # for designer.colors



ctMk.path <- "work/data/"
ctMk <- data.frame()
for (f in dir(ctMk.path, "human")[grepl("20201218", dir(ctMk.path, "human"))]) {
	x.ctMk <- read.delim(paste0(ctMk.path, f), header = T, comment.char = "", sep = "\t")
	ctMk <- rbind(ctMk, data.frame(katsuumi = x.ctMk[, 2], synonym = x.ctMk[, 3]))
}
ctMk <- unique(ctMk)
# dup <- ctMk[ctMk[, 1] %in% names(table(ctMk[, 1])[table(ctMk[, 1]) > 1]), ]
# dup <- data.frame(t(sapply(unique(dup[, 1]), function(a) { dup[dup[, 1] == a, 2] })))
# colnames(dup) <- c("synonym1", "synonym2")
ctMk.human <- unique(ctMk[, 2])



path <- "work/output/summary.paperGraphs/Fig2.cellType/"
x <- read.table(paste0(path, "cluster-cellType_cellNum.txt"), header = T, sep = "\t")

studyID <- read.table(paste0(path, "../Fig1.nFeatures_nCells.human_summary/studyID-abbr.txt"), header = T, sep = "\t")[, "abbr"]
names(studyID) <- read.table(paste0(path, "../Fig1.nFeatures_nCells.human_summary/studyID-abbr.txt"), header = T, sep = "\t")[, "studyID"]
studyID <- c(studyID, "HCA.human_normal+disease.TCellsHumanCentralNervousSystem (healthy6)" = "Pappalardo,Sci Immu,2020 (healthy6)", "HCA.human_normal+disease.TCellsHumanCentralNervousSystem (MS5)" = "Pappalardo,Sci Immu,2020 (MS5)", "16.human_peripheralBlood (young-frail)" = "Luo,Nat Aging,2022 (young-frail)", "16.human_peripheralBlood (young-healthyOld)" = "Luo,Nat Aging,2022 (young-healthyOld)")

tissue.df <- read.table(paste0(path, "../Fig1.nFeatures_nCells.human_summary/tissue-abbr.txt"), row.names = 1, sep = "\t", header = T)

study.colors <- c(brewer.pal(12, "Set3")[3], brewer.pal(9, "Set1"), brewer.pal(8, "Set2")[c(5, 7)])
names(study.colors) <- c("TSC,Science,2022", "Conda,Science,2022", "Eraslan,Science,2022", "Madissoon,Gen Biol,2019", "James,Nat Immu,2020", "Pappalardo,Sci Immu,2020\n(healthy6)", "Pappalardo,Sci Immu,2020\n(MS5)", "Enge,Cell,2017", "Gan,Bone Res,2021", "Habermann,Sci Adv,2020", "Luo,Nat Aging,2022\n(young-frail)", "Luo,Nat Aging,2022\n(young-healthyOld)")

age <- read.table(paste0(path, "../Fig1.nFeatures_nCells.human_summary/allCells_age.txt"), header = T, sep = "\t")
                    




# df <- data.frame()
# for (std in unique(x$study)) {
	# df1 <- data.frame()
	# for (t in unique(x[x$study == std, "tissue"])) {
		# tmp <- x[x$study == std & x$tissue == t, ]
		# tmp$study <- studyID[tmp$study]
		# if (!is.na(tissue.df[t, "abbr"])) {
			# tmp$tissue <- tissue.df[t, "abbr"]
		# } else {
			# if (sum(!is.na(tissue.df[gsub("[1|2]$", "", t), "abbr"]))) {
				# tmp$tissue <- tissue.df[gsub("[1|2]$", "", t), "abbr"]
			# } else {
				# tmp$tissue <- tissue.df[gsub("_", " ", gsub("[1|2]$", "", t)), "abbr"]
			# }
		# }
		# df1 <- rbind(df1, tmp)
	# }
	# for (t in unique(df1$tissue)) {
		# tmp <- data.frame()
		# for (ct in unique(df1[df1$tissue == t, "cellType"])) {
			# ncell <- sum(df1[df1$tissue == t & df1$cellType == ct, "cellNumber"])
			# tmp <- rbind(tmp, data.frame(study = std, tissue = t, cellType = ct, cellNumber = ncell, stringsAsFactors = F))
		# }
		# tmp$per <- tmp$cellNumber / sum(tmp$cellNumber)
		# df <- rbind(df, tmp)
	# }
# }
# df$study <- studyID[df$study]
# write.table(df, paste0(path, "celltype_per.txt"), row.names = F, col.names = T, sep = "\t", quote = F)

df <- read.table(paste0(path, "celltype_per.txt"), header = T, sep = "\t")
df$study <- gsub(" [(]", "\n(", df$study)
t <- table(df[, c("study", "tissue")])
# t[t > 1] <- 1
df$study <- factor(df$study, levels = as.factor(names(sort(rowSums(t)))))

g <- ggplot(df) + geom_bar(aes(x = tissue, y = per, fill = cellType), stat = "identity", color = "black", linewidth = 0.2)
g <- g + facet_grid(study ~ .)
g <- g + theme_bw() + theme(text = element_text(size = 15, color = "black", family = "serif"), axis.text.x = element_text(angle = 315, vjust = 0.5, hjust = 0, color = "black", size = 15), strip.background = element_blank(), strip.text.y = element_text(angle = 0, hjust = 0, size = 15, face = "bold"), legend.title = element_blank(), panel.grid = element_blank(), axis.title = element_blank(), axis.ticks = element_blank())
g <- g + guides(fill = guide_legend(ncol = 1))

pdf(paste0(path, "fig2.celltype-cellNum.pdf"), height = 16, width = 20)
print(g)
dev.off()



ageMk <- readLines("work/data/agingMarkers_minamino_byHumanGSE131778synonyms.txt")
# ！！！年龄信息

rds.path <- "work/summary5/celltyping_rds_backup/"
lists <- paste0(rds.path, dir(rds.path)[!grepl("[.]txt", dir(rds.path))], "/")
lists1 <- c()
for (l in lists) {
	if (length(dir(l, "[.]rds")) == 0) {
		lists1 <- c(lists1, paste0(l, dir(l), "/"))
	} else {
		lists1 <- c(lists1, l)
	}
}

exp.df <- data.frame()
for (l in lists1) {
	std <- gsub(rds.path, "", l)
	std <- strsplit(std, "/")[[1]]
	if (length(std) > 1) {
		std <- paste0(std[1], " (", std[2], ")")
	}
	std.age <- age[age$study == studyID[std], 2 : 6]
	
	for (f in dir(l)) {
		t <- gsub("[.]rds", "", f)
		if (!is.na(tissue.df[t, "abbr"])) {
			t1 <- tissue.df[t, "abbr"]
		} else {
			if (sum(!is.na(tissue.df[gsub("[1|2]$", "", t), "abbr"]))) {
				t1 <- tissue.df[gsub("[1|2]$", "", t), "abbr"]
			} else {
				t1 <- tissue.df[gsub("_", " ", gsub("[1|2]$", "", t)), "abbr"]
			}
		}
		std.t.age <- std.age[std.age$tissue1 == t1, ]
		std.t.age <- std.t.age[!is.na(std.t.age$cell), ]
		row.names(std.t.age) <- std.t.age$cell
		
		x <- readRDS(paste0(l, f))
		exp <- FetchData(x, vars = ageMk)
		exp$cellType <- x@meta.data[row.names(exp), "cellType"]
		exp$ageGrp <- std.t.age[row.names(exp), "ageGrp"]
		exp <- exp[!is.na(exp$cellType), ]
		exp1 <- melt(exp)
		# exp1 <- exp1[exp1$value > 0, ]
		colnames(exp1)[3 : 4] <- c("gene", "exp")
		exp.df <- rbind(exp.df, data.frame(study = studyID[std], tissue = t1, exp1))
	}
}
saveRDS(exp.df, paste0(path, "agingMarker_exp.rds"))


exp.df <- readRDS(paste0(path, "agingMarker_exp.rds"))
exp.df$study <- gsub(" [(]", "\n(", exp.df$study)
exp.df$study <- factor(exp.df$study, levels = as.factor(names(study.colors)))
exp.df$ageGrp <- factor(exp.df$ageGrp, levels = as.factor(c("Young", "Old", "Frail")))


# aging marker exp for studies
g <- ggplot(exp.df) + geom_violin(aes(x = gene, y = exp, fill = study), color = "black", linewidth = 1.1, width = 0.8)
g <- g + facet_grid(study ~ ., scales = "free")
g <- g + theme_bw() + theme(text = element_text(size = 15, color = "black", family = "serif"), axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 1, size = 15, color = "black"), strip.background = element_blank(), strip.text.y = element_text(angle = 0, hjust = 0, size = 15, face = "bold"), legend.title = element_blank(), panel.grid = element_blank(), axis.title = element_blank(), axis.ticks = element_blank(), legend.position = "none")
# g <- g + guides(fill = guide_legend(ncol = 1))
g <- g + scale_y_continuous(trans = "log10")
g <- g + scale_fill_manual(values = study.colors, breaks = names(study.colors))

pdf(paste0(path, "fig2.study-agingMarkerExp.pdf"), height = 16, width = 16)
print(g)
dev.off()


# aging markers exp in young-old groups for tissues or celltypes
for (gene in unique(as.character(exp.df$gene))) {
	g1 <- ggplot(exp.df[!is.na(exp.df$ageGrp) & exp.df$gene == gene & exp.df$ageGrp != "Frail", ])
	g1 <- g1 + geom_violin(aes(x = ageGrp, y = exp, fill = ageGrp, ), color = "black", linewidth = 1.1, width = 0.8, position = position_dodge(width = 0.8))
	g1 <- g1 + facet_wrap(tissue ~ ., nrow = 4)
	g1 <- g1 + theme_bw() + theme(text = element_text(size = 15, color = "black", family = "serif"), axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 1, size = 15, color = "black"), strip.background = element_blank(), strip.text = element_text(size = 15, face = "bold"), legend.title = element_blank(), panel.grid = element_blank(), axis.title = element_blank(), axis.ticks = element_blank(), legend.position = "none", plot.title = element_text(hjust = 0.5, size = 18, face = "bold"))
	g1 <- g1 + scale_y_continuous(trans = "log10")
	g1 <- g1 + scale_fill_manual(values = brewer.pal(8, "Dark2")[c(1, 2, 8)], breaks = c("Young", "Old", "Frail"))
	g1 <- g1 + labs(title = gene)
	
	pdf(paste0(path, "fig2.tissue-agingMarkerExp.sep_by_gene/fig2.tissue-agingMarkerExp.", gene, ".pdf"), height = 9, width = 11)
	print(g1)
	dev.off()
}

for (t in unique(exp.df$tissue)) {
	g1 <- ggplot(exp.df[!is.na(exp.df$ageGrp) & exp.df$tissue == t & exp.df$ageGrp != "Frail", ])
	g1 <- g1 + geom_violin(aes(x = ageGrp, y = exp, fill = ageGrp, ), color = "black", linewidth = 1.1, width = 0.8, position = position_dodge(width = 0.8))
	g1 <- g1 + facet_wrap(gene ~ ., nrow = 4)
	g1 <- g1 + theme_bw() + theme(text = element_text(size = 15, color = "black", family = "serif"), axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 1, size = 15, color = "black"), strip.background = element_blank(), strip.text = element_text(size = 15, face = "bold"), legend.title = element_blank(), panel.grid = element_blank(), axis.title = element_blank(), axis.ticks = element_blank(), legend.position = "none", plot.title = element_text(hjust = 0.5, size = 18, face = "bold"))
	g1 <- g1 + scale_y_continuous(trans = "log10")
	g1 <- g1 + scale_fill_manual(values = brewer.pal(8, "Dark2")[c(1, 2, 8)], breaks = c("Young", "Old", "Frail"))
	g1 <- g1 + labs(title = t)
	
	pdf(paste0(path, "fig2.tissue-agingMarkerExp.sep_by_tissue/fig2.tissue-agingMarkerExp.", t, ".pdf"), height = 8, width = 10)
	print(g1)
	dev.off()
}

for (gene in unique(as.character(exp.df$gene))) {
	g1 <- ggplot(exp.df[!is.na(exp.df$ageGrp) & exp.df$gene == gene & exp.df$ageGrp != "Frail", ])
	g1 <- g1 + geom_violin(aes(x = ageGrp, y = exp, fill = ageGrp, ), color = "black", linewidth = 1.1, width = 0.65, position = position_dodge(width = 0.8))
	g1 <- g1 + facet_wrap(cellType ~ ., nrow = 6)
	g1 <- g1 + theme_bw() + theme(text = element_text(size = 15, color = "black", family = "serif"), axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 1, size = 15, color = "black"), strip.background = element_blank(), strip.text = element_text(size = 15, face = "bold"), legend.title = element_blank(), panel.grid = element_blank(), axis.title = element_blank(), axis.ticks = element_blank(), legend.position = "none", plot.title = element_text(hjust = 0.5, size = 18, face = "bold"))
	g1 <- g1 + scale_y_continuous(trans = "log10")
	g1 <- g1 + scale_fill_manual(values = brewer.pal(8, "Dark2")[c(1, 2, 8)], breaks = c("Young", "Old", "Frail"))
	g1 <- g1 + labs(title = gene)
	
	pdf(paste0(path, "fig2.celltype-agingMarkerExp.sep_by_gene/fig2.tissue-agingMarkerExp.", gene, ".pdf"), height = 15, width = 18)
	print(g1)
	dev.off()
}

for (ct in unique(exp.df$cellType)) {
	g1 <- ggplot(exp.df[!is.na(exp.df$ageGrp) & exp.df$cellType == ct & exp.df$ageGrp != "Frail", ])
	g1 <- g1 + geom_violin(aes(x = ageGrp, y = exp, fill = ageGrp, ), color = "black", linewidth = 1.1, width = 0.8, position = position_dodge(width = 0.8))
	g1 <- g1 + facet_wrap(gene ~ ., nrow = 4)
	g1 <- g1 + theme_bw() + theme(text = element_text(size = 15, color = "black", family = "serif"), axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 1, size = 15, color = "black"), strip.background = element_blank(), strip.text = element_text(size = 15, face = "bold"), legend.title = element_blank(), panel.grid = element_blank(), axis.title = element_blank(), axis.ticks = element_blank(), legend.position = "none", plot.title = element_text(hjust = 0.5, size = 18, face = "bold"))
	g1 <- g1 + scale_y_continuous(trans = "log10")
	g1 <- g1 + scale_fill_manual(values = brewer.pal(8, "Dark2")[c(1, 2, 8)], breaks = c("Young", "Old", "Frail"))
	g1 <- g1 + labs(title = ct)
	
	pdf(paste0(path, "fig2.celltype-agingMarkerExp.sep_by_celltype/fig2.tissue-agingMarkerExp.", gsub("/", "-", ct), ".pdf"), height = 8, width = 10)
	print(g1)
	dev.off()
}





# ctMk.df <- data.frame()
# for (l in lists1) {
	# std <- gsub(rds.path, "", l)
	# std <- strsplit(std, "/")[[1]]
	# if (length(std) > 1) {
		# std <- paste0(std[1], " (", std[2], ")")
	# }
	
	# for (f in dir(l)) {
		# t <- gsub("[.]rds", "", f)
		# if (!is.na(tissue.df[t, "abbr"])) {
			# t1 <- tissue.df[t, "abbr"]
		# } else {
			# if (sum(!is.na(tissue.df[gsub("[1|2]$", "", t), "abbr"]))) {
				# t1 <- tissue.df[gsub("[1|2]$", "", t), "abbr"]
			# } else {
				# t1 <- tissue.df[gsub("_", " ", gsub("[1|2]$", "", t)), "abbr"]
			# }
		# }
		
		# x <- readRDS(paste0(l, f))
		# exp <- FetchData(x, vars = ctMk.human)
		# exp$cellType <- x@meta.data[row.names(exp), "cellType"]
		# # colnames(exp)[colnames(exp) %in% dup[, 2]] <- setdiff(dup[match(colnames(exp), dup[, 2]), 1], NA)
		# exp <- exp[!is.na(exp$cellType), ]
		
		# exp1 <- data.frame(matrix(NA, nrow = nrow(exp), ncol = length(ctMk.human) + 1, dimnames = list(row.names(exp), c(ctMk.human, "cellType"))))
		# exp1[, colnames(exp)] <- exp
				
		# ctMk.df <- rbind(ctMk.df, data.frame(study = studyID[std], tissue = t1, exp1))
	# }
# }
# saveRDS(ctMk.df, paste0(path, "celltypingMarker_exp.rds"))
ctMk.df <- readRDS(paste0(path, "celltypingMarker_exp.rds"))

ctMk.df1 <- data.frame()
for (ct in unique(ctMk.df$cellType)) {
# for (ct in unique(sapply(strsplit(ctMk.df$cellType, "-|/"), `[`, 1))) {
	ctMk.df1 <- rbind(ctMk.df1, colMeans(ctMk.df[ctMk.df$cellType == ct, 3 : (ncol(ctMk.df) - 1)], na.rm = T)) # colSums做的heatmap版本保存为：celltypingMarker_heatmap(sums)X.pdf
	# ctMk.df1 <- rbind(ctMk.df1, colSums(ctMk.df[grepl(ct, ctMk.df$cellType), 3 : (ncol(ctMk.df) - 1)], na.rm = T))
	row.names(ctMk.df1)[nrow(ctMk.df1)] <- ct
}
colnames(ctMk.df1) <- colnames(ctMk.df)[3 : (ncol(ctMk.df) - 1)]
ctMk.mtx <- t(as.matrix(ctMk.df1))



ctMk.mtx1 <- t(apply(ctMk.mtx, MARGIN = 1, function(r) { scale(r) }))
colnames(ctMk.mtx1) <- colnames(ctMk.mtx)
ctMk.mtx1 <- ctMk.mtx1[rowSums(is.na(ctMk.mtx1)) < ncol(ctMk.mtx1), ]
# ctMk.mtx1 <- ctMk.mtx1[, colSums(ctMk.mtx1 > 0) > 0]

colors <- rev(designer.colors(n = 100, col = brewer.pal(10, "RdYlBu")))
lmat <- matrix(c(4, 3, 2, 1), nrow = 2, byrow = T)
lwid <- c(1, 4)
lhei <- c(1, 16)

dist.col <- dist(t(ctMk.mtx1), method = "euclidean")
hclust.col <- hclust(dist.col, method = "ward.D2")
colv <- as.dendrogram(hclust.col)
colv <- reorder(colv, colMeans(ctMk.mtx1))

dist.row <- dist(ctMk.mtx1, method = "euclidean")
hclust.row <- hclust(dist.row, method = "ward.D2")
rowv <- as.dendrogram(hclust.row)
rowv <- reorder(rowv, rowMeans(ctMk.mtx1))

ctMk.mtx2 <- ctMk.mtx1
ctMk.mtx2[ctMk.mtx2 > abs(min(ctMk.mtx1, na.rm = T))] <- abs(min(ctMk.mtx1, na.rm = T))

pdf(paste0(path, "celltypingMarker_heatmap.pdf"), width = 8, height = 18)
heatmap.2(ctMk.mtx2, Rowv = rowv, Colv = colv, dendrogram = "both", col = colors, margins = c(17, 4.5), cexRow = 0.7, trace = "none", keysize = 0.8, lmat = lmat, lwid = lwid, lhei = lhei, key.title = NA, key.xlab = NA, key.ylab = NA, density.info = "none", adjCol = c(1, 0.5))
dev.off()









