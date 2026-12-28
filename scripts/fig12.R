dir.create("results",showWarnings=FALSE)
library(ggplot2)
library(reshape2)
library(tools) # for toTitleCase
library(RColorBrewer)


path <- "inputs/"

studyID <- read.table(paste0(path, "studyID-abbr.txt"), header = T, sep = "\t")[, "abbr"]
names(studyID) <- read.table(paste0(path, "studyID-abbr.txt"), header = T, sep = "\t")[, "studyID"]

ncell <- read.table(paste0(path, "nFeatures_nCells.human_summary.txt"), header = T, sep = "\t", stringsAsFactors = F)[, c("study", "tissue", "project", "raw_nCells", "nCells")]
ncell$study <- studyID[ncell$study]

study.colors <- c(brewer.pal(12, "Set3")[3], brewer.pal(9, "Set1"), brewer.pal(8, "Set2")[c(5, 7)])



# tissue.df <- data.frame(raw_tissue = ncell$tissue)
# tissue.df$tissue <- toTitleCase(gsub("_", " ", tissue.df$raw_tissue))
# tissue.df[tissue.df$tissue == "Lungs", "tissue"] <- "Lung"
# tissue.df[tissue.df$tissue %in% c("Breast", "Mammary"), "tissue"] <- "Breast (Mammary)" # Breast, Mammary
# tissue.df[tissue.df$tissue %in% c("Large Intestine", "Colon", "Caecum"), "tissue"] <- "Large Intestine (Colon, Caecum)" # Large_Intestine, Colon, Caecum
# tissue.df[tissue.df$tissue %in% c("Jejunum Epithelial", "Jejunum Lamina Propria", "Ileum", "Small Intestine"), "tissue"] <- "Small Intestine (Jejunum Epithelial, Jejunum Lamina Propria, Ileum)" # Jejunum Epithelial, Jejunum Lamina Propria, Ileum, Small Intestine
# tissue.df[grepl("Lymph", tissue.df$tissue), "tissue"] <- "Lymph (Lymph Node)" # Lymph, Lymph_Node
# tissue.df[grepl("Blood", tissue.df$tissue), "tissue"] <- "Blood (Peripheral Blood)" # Blood, Peripheral Blood
# tissue.df[grepl("Muscle", tissue.df$tissue), "tissue"] <- "Muscle (Skeletal Muscle)" # Muscle, Skeletal Muscle
# tissue.df[grepl("Esophagus", tissue.df$tissue), "tissue"] <- "Esophagus (Esophagus Mucosa, Esophagus Muscularis)" # Esophagus, Esophagus Mucosa, Esophagus Muscularis
# tissue.df$abbr <- sapply(strsplit(tissue.df$tissue, " [(]"), `[`, 1)
# tissue.df <- unique(tissue.df)
# write.table(tissue.df, paste0(path, "tissue-abbr.txt"), sep = "\t", row.names = F, col.names = T, quote = F)
tissue.df <- read.table(paste0(path, "tissue-abbr.txt"), row.names = 1, sep = "\t", header = T)

ncell$tissue1 <- tissue.df[ncell$tissue, "abbr"]




# study - tissue - cell number
tmp <- unique(ncell[ncell$study != "Pappalardo,Sci Immu,2020" & ncell$study != "Luo,Nat Aging,2022", c("study", "tissue1")])
ncell1 <- data.frame()
for (i in 1 : nrow(tmp)) {
	std <- tmp[i, "study"]
	t <- tmp[i, "tissue1"]
	# print(ncell[ncell$study == std & ncell$tissue1 == t, "project"])
	ncell1 <- rbind(ncell1, data.frame(study = std, tissue = t, t(data.frame(colSums(ncell[ncell$study == std & ncell$tissue1 == t, c("raw_nCells", "nCells")]))), row.names = NULL))
}

tmp <- unique(ncell[ncell$study == "Pappalardo,Sci Immu,2020", c("study", "tissue1", "project")])
for (i in 1 : nrow(tmp)) {
	std <- tmp[i, "study"]
	t <- tmp[i, "tissue1"]
	pro <- tmp[i, "project"]
	pro1 <- ifelse(grepl("healthy", pro), "healthy6", "MS5")
	ncell1 <- rbind(ncell1, data.frame(study = paste0(std, " (", pro1, ")"), tissue = t, t(data.frame(colSums(ncell[ncell$study == std & ncell$tissue1 == t & ncell$project == pro, c("raw_nCells", "nCells")]))), row.names = NULL))
}

tmp <- unique(ncell[ncell$study == "Luo,Nat Aging,2022", c("study", "tissue1", "project")])
std <- unique(tmp$study)
t <- unique(tmp$tissue1)
ncell1 <- rbind(ncell1, data.frame(study = paste0(std, " (young-frail)"), tissue = t, t(data.frame(colSums(ncell[ncell$study == std & ncell$tissue1 == t & grepl("^Frail|^Young", ncell$project), c("raw_nCells", "nCells")]))), row.names = NULL))
ncell1 <- rbind(ncell1, data.frame(study = paste0(std, " (young-healthyOld)"), tissue = t, t(data.frame(colSums(ncell[ncell$study == std & ncell$tissue1 == t & grepl("^Frail|^Old", ncell$project), c("raw_nCells", "nCells")]))), row.names = NULL))

# ncell1$raw_nCells <- ncell1$raw_nCells + 1500
ncell2 <- melt(ncell1)
t <- table(ncell1[, c("study", "tissue")])
ncell2$study <- factor(ncell2$study, levels = as.factor(names(sort(rowSums(t), decreasing = T))))
ncell2$tissue <- factor(ncell2$tissue, levels = as.factor(sort(unique(ncell2$tissue))))

g.ncell <- ggplot(ncell2) + geom_point(aes(x = study, y = tissue, size = value, shape = variable, color = tissue), stroke = 0.6)
g.ncell <- g.ncell + theme_bw() + theme(text = element_text(color = "black", family = "serif", size = 15), axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 1, color = "black", size = 15), axis.text.y = element_text(color = "black", size = 15), legend.title = element_blank(), legend.text = element_text(size = 15), axis.title = element_blank(), plot.title = element_text(size = 22, hjust = 0.5, face = "bold"), axis.ticks = element_blank(), axis.line = element_line(linewidth = 0.2, color = "black"))
g.ncell <- g.ncell + scale_shape_manual(values = c(1, 16), labels = c("before QC", "after QC"))
g.ncell <- g.ncell + scale_size_continuous(range = c(2, 15), breaks = c(10000, 20000, 50000, 100000, 150000, 200000))
g.ncell <- g.ncell + guides(color = "none")
g.ncell <- g.ncell + labs(title = "Cell number")

pdf(paste0("results/", "fig1.study-tissue.cell_number.pdf"), width = 8, height = 14)
print(g.ncell)
dev.off()

# total cell number of each study
ncell3 <- data.frame(nCells = sapply(unique(ncell1$study), function(a) { sum(ncell1[ncell1$study == a, "nCells"]) }))
ncell3$study <- row.names(ncell3)
ncell3$study <- factor(ncell3$study, levels = as.factor(levels(ncell2$study)))

g.ncell1 <- ggplot(ncell3) + geom_bar(aes(x = study, y = nCells, fill = study), width = 0.7, linewidth = 1.1, stat = "identity", color = "black")
g.ncell1 <- g.ncell1 + theme_bw() + theme(text = element_text(color = "black", family = "serif", size = 15), plot.title = element_text(size = 22, hjust = 0.5, face = "bold"), axis.ticks = element_blank(), panel.grid = element_blank(), legend.position = "none", axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 1, color = "black", size = 15), axis.text.y = element_text(color = "black", size = 15), axis.title.x = element_blank(), axis.title.y = element_text(face = "bold", size = 18))
g.ncell1 <- g.ncell1 + labs(y = "Cell number")
g.ncell1 <- g.ncell1 + scale_fill_manual(values = study.colors)

pdf(paste0("results/", "fig1.study-tissue.cell_number.total.pdf"), width = 9, height = 7)
print(g.ncell1)
dev.off()



age <- read.table(paste0(path, "study-tissue.agePer.txt"), head = T, stringsAsFactors = F, sep = "\t")
age$study <- factor(age$study, levels = as.factor(levels(ncell2$study)))
age$tissue1 <- factor(age$tissue1, levels = as.factor(levels(ncell2$tissue)))

g.age <- ggplot(age) + geom_bar(aes(x = "", y = Freq, fill = ageGrp), stat = "identity")
g.age <- g.age + facet_grid(tissue1 ~ study, switch = "both")
g.age <- g.age + coord_polar(theta = "y")
g.age <- g.age + theme_bw() + theme(text = element_text(color = "black", family = "serif", size = 15), legend.title = element_blank(), axis.title = element_blank(), plot.title = element_text(size = 22, hjust = 0.5, face = "bold"), axis.text = element_blank(), axis.ticks = element_blank(), panel.border = element_blank(), panel.grid = element_blank(), strip.background = element_blank(), legend.position = "inside", legend.position.inside = c(-0.25, -0.1), legend.text = element_text(size = 15), strip.text.y.left = element_text(angle = 0, hjust = 1, vjust = 0.5, size = 15), strip.text.x.bottom = element_text(angle = 90, hjust = 1, vjust = 0.5, size = 15)) # 这个strip.text.x.bottom特别难转成45度
g.age <- g.age + scale_y_continuous(expand = c(0, 0))
g.age <- g.age + scale_fill_manual(values = brewer.pal(8, "Dark2")[c(1, 2, 8)], breaks = c("Young", "Old", "Frail"))

pdf(paste0("results/", "fig1.study-tissue.ageGrp_per.pdf"), width = 9, height = 14)
print(g.age)
dev.off()



# study - tissue - cell age
age.df <- read.table(paste0(path, "ages.tsv"), header = T, sep = "\t")
age.df1 <- unique(age.df[, c("study", "age")])
age.df1 <- age.df1[!is.na(age.df1$age), ]
age.df1$age <- vapply(strsplit(age.df1$age, "-"),function(a) median(as.numeric(a)),numeric(1))
age.df1 <- rbind(age.df1, data.frame(study = "Luo,Nat Aging,2022 (young-frail)", age = c(30.7 - 10, 30.7, 30.7 + 10, 88 - 5.8, 88, 88 + 5.8)))
age.df1 <- rbind(age.df1, data.frame(study = "Luo,Nat Aging,2022 (young-healthyOld)", age = c(30.7 - 10, 30.7, 30.7 + 10, 85.8 - 11.1, 85.8, 85.8 + 11.1)))
age.df1$study <- factor(age.df1$study, levels = as.factor(levels(ncell2$study)))

g.age1 <- ggplot(age.df1) + geom_boxplot(aes(x = study, y = age, fill = study), width = 0.6, linewidth = 1.1)
g.age1 <- g.age1 + theme_classic() + theme(text = element_text(color = "black", family = "serif", size = 15), plot.title = element_text(size = 22, hjust = 0.5, face = "bold"), axis.ticks = element_blank(), panel.grid = element_blank(), legend.position = "none", axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 1, color = "black", size = 15), axis.text.y = element_text(color = "black", size = 15), axis.title.x = element_blank(), axis.title.y = element_text(face = "bold", size = 18))
g.age1 <- g.age1 + labs(y = "Age")
g.age1 <- g.age1 + scale_fill_manual(values = study.colors)

pdf(paste0("results/", "fig1.study-tissue.study_age.pdf"), width = 9, height = 7)
print(g.age1)
dev.off()















df <- read.table(paste0(path, "celltype_per.txt"), header = T, sep = "\t")
df$study <- gsub(" [(]", "\n(", df$study)
t <- table(df[, c("study", "tissue")])
# t[t > 1] <- 1
df$study <- factor(df$study, levels = as.factor(names(sort(rowSums(t)))))

g <- ggplot(df) + geom_bar(aes(x = tissue, y = per, fill = cellType), stat = "identity", color = "black", linewidth = 0.2)
g <- g + facet_grid(study ~ .)
g <- g + theme_bw() + theme(text = element_text(size = 15, color = "black", family = "serif"), axis.text.x = element_text(angle = 315, vjust = 0.5, hjust = 0, color = "black", size = 15), strip.background = element_blank(), strip.text.y = element_text(angle = 0, hjust = 0, size = 15, face = "bold"), legend.title = element_blank(), panel.grid = element_blank(), axis.title = element_blank(), axis.ticks = element_blank())
g <- g + guides(fill = guide_legend(ncol = 1))

pdf(paste0("results/", "fig2.celltype-cellNum.pdf"), height = 16, width = 20)
print(g)
dev.off()
library(gplots)
library(fields)
ctMk.mtx <- readRDS("inputs/marker_means.rds")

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

pdf(paste0("results/", "celltypingMarker_heatmap.pdf"), width = 8, height = 18)
heatmap.2(ctMk.mtx2, Rowv = rowv, Colv = colv, dendrogram = "both", col = colors, margins = c(17, 4.5), cexRow = 0.7, trace = "none", keysize = 0.8, lmat = lmat, lwid = lwid, lhei = lhei, key.title = NA, key.xlab = NA, key.ylab = NA, density.info = "none", adjCol = c(1, 0.5))
dev.off()
exp.df <- readRDS("inputs/fibroblast.rds")
exp.df$ageGrp <- factor(exp.df$ageGrp,levels=c("Young","Old"))
exp.df <- subset(exp.df, is.finite(exp) & exp>0)
exp.df$cellType <- "Fibroblast"

for (ct in unique(exp.df$cellType)) {
	g1 <- ggplot(exp.df[!is.na(exp.df$ageGrp) & exp.df$cellType == ct & exp.df$ageGrp != "Frail", ])
	g1 <- g1 + geom_violin(aes(x = ageGrp, y = exp, fill = ageGrp, ), color = "black", linewidth = 1.1, width = 0.8, position = position_dodge(width = 0.8))
	g1 <- g1 + facet_wrap(gene ~ ., nrow = 4)
	g1 <- g1 + theme_bw() + theme(text = element_text(size = 15, color = "black", family = "serif"), axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 1, size = 15, color = "black"), strip.background = element_blank(), strip.text = element_text(size = 15, face = "bold"), legend.title = element_blank(), panel.grid = element_blank(), axis.title = element_blank(), axis.ticks = element_blank(), legend.position = "none", plot.title = element_text(hjust = 0.5, size = 18, face = "bold"))
	g1 <- g1 + scale_y_continuous(trans = "log10")
	g1 <- g1 + scale_fill_manual(values = brewer.pal(8, "Dark2")[c(1, 2, 8)], breaks = c("Young", "Old", "Frail"))
	g1 <- g1 + labs(title = ct)
	
	pdf(paste0("results/", "fig2.tissue-agingMarkerExp.", gsub("/", "-", ct), ".pdf"), height = 8, width = 10)
	print(g1)
	dev.off()
}
