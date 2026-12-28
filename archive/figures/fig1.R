library(ggplot2)
library(reshape2)
library(tools) # for toTitleCase
library(RColorBrewer)


path <- "work/output/summary.paperGraphs/Fig1.nFeatures_nCells.human_summary/"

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

pdf(paste0(path, "fig1.study-tissue.cell_number.pdf"), width = 8, height = 14)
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

pdf(paste0(path, "fig1.study-tissue.cell_number.total.pdf"), width = 9, height = 7)
print(g.ncell1)
dev.off()






# real age young-old cell number
age.path <- "work/output/summary.age-ageGrpB# yMed_forLiuyuting/"
# age <- data.frame()
# age.df <- data.frame()
# for (f in dir(age.path, "^cellAge")) {
	# std1 <- gsub("[.]txt", "", gsub("cellAge_", "", f))
	# std <- paste(strsplit(std1, "_")[[1]][1 : 2], collapse = "_")
	# x <- read.table(paste0(age.path, f), header = T, sep = "\t", stringsAsFactors = F)
	# x$tissue1 <- tissue.df[x$tissue, "abbr"]
	# age.df <- rbind(age.df, data.frame(study = std1, x))
	# tmp <- table(x[, c("tissue1", "ageGrp")])
	# tmp <- tmp / rowSums(tmp)
	# age <- rbind(age, data.frame(study = std1, tmp, stringsAsFactors = F))
# }
# age$study <- gsub("_young-frail", " (young-frail)", gsub("_young-healthyOld", " (young-healthyOld)", gsub("_MS5", " (MS5)", gsub("_healthy6", " (healthy6)", age$study))))
# age$study <- paste0(studyID[sapply(strsplit(age$study, " "), `[`, 1)], ifelse(grepl(" ", age$study), paste0(" ", sapply(strsplit(age$study, " "), `[`, 2)), ""))
# write.table(age, paste0(path, "study-tissue.agePer.txt"), quote = F, sep = "\t", row.names = F, col.names = T)

# age.df$study <- gsub("_young-frail", " (young-frail)", gsub("_young-healthyOld", " (young-healthyOld)", gsub("_MS5", " (MS5)", gsub("_healthy6", " (healthy6)", age.df$study))))
# age.df$study <- paste0(studyID[sapply(strsplit(age.df$study, " "), `[`, 1)], ifelse(grepl(" ", age.df$study), paste0(" ", sapply(strsplit(age.df$study, " "), `[`, 2)), ""))
# write.table(age.df, paste0(path, "allCells_age.txt"), quote = F, sep = "\t", row.names = F, col.names = T)

age <- read.table(paste0(path, "study-tissue.agePer.txt"), head = T, stringsAsFactors = F, sep = "\t")
age$study <- factor(age$study, levels = as.factor(levels(ncell2$study)))
age$tissue1 <- factor(age$tissue1, levels = as.factor(levels(ncell2$tissue)))

g.age <- ggplot(age) + geom_bar(aes(x = "", y = Freq, fill = ageGrp), stat = "identity")
g.age <- g.age + facet_grid(tissue1 ~ study, switch = "both")
g.age <- g.age + coord_polar(theta = "y")
g.age <- g.age + theme_bw() + theme(text = element_text(color = "black", family = "serif", size = 15), legend.title = element_blank(), axis.title = element_blank(), plot.title = element_text(size = 22, hjust = 0.5, face = "bold"), axis.text = element_blank(), axis.ticks = element_blank(), panel.border = element_blank(), panel.grid = element_blank(), strip.background = element_blank(), legend.position = c(-0.25, -0.1), legend.text = element_text(size = 15), strip.text.y.left = element_text(angle = 0, hjust = 1, vjust = 0.5, size = 15), strip.text.x.bottom = element_text(angle = 90, hjust = 1, vjust = 0.5, size = 15)) # 这个strip.text.x.bottom特别难转成45度
g.age <- g.age + scale_y_continuous(expand = c(0, 0))
g.age <- g.age + scale_fill_manual(values = brewer.pal(8, "Dark2")[c(1, 2, 8)], breaks = c("Young", "Old", "Frail"))

pdf(paste0(path, "fig1.study-tissue.ageGrp_per.pdf"), width = 9, height = 14)
print(g.age)
dev.off()



# study - tissue - cell age
age.df <- read.table(paste0(path, "allCells_age.txt"), header = T, sep = "\t")
age.df1 <- unique(age.df[, c("study", "age")])
age.df1 <- age.df1[!is.na(age.df1$age), ]
age.df1$age <- ifelse(grepl("-", age.df1$age), sapply(sapply(strsplit(age.df1$age, "-"), as.numeric), "median"), as.numeric(age.df1$age))
age.df1 <- rbind(age.df1, data.frame(study = "Luo,Nat Aging,2022 (young-frail)", age = c(30.7 - 10, 30.7, 30.7 + 10, 88 - 5.8, 88, 88 + 5.8)))
age.df1 <- rbind(age.df1, data.frame(study = "Luo,Nat Aging,2022 (young-healthyOld)", age = c(30.7 - 10, 30.7, 30.7 + 10, 85.8 - 11.1, 85.8, 85.8 + 11.1)))
age.df1$study <- factor(age.df1$study, levels = as.factor(levels(ncell2$study)))

g.age1 <- ggplot(age.df1) + geom_boxplot(aes(x = study, y = age, fill = study), width = 0.6, linewidth = 1.1)
g.age1 <- g.age1 + theme_classic() + theme(text = element_text(color = "black", family = "serif", size = 15), plot.title = element_text(size = 22, hjust = 0.5, face = "bold"), axis.ticks = element_blank(), panel.grid = element_blank(), legend.position = "none", axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 1, color = "black", size = 15), axis.text.y = element_text(color = "black", size = 15), axis.title.x = element_blank(), axis.title.y = element_text(face = "bold", size = 18))
g.age1 <- g.age1 + labs(y = "Age")
g.age1 <- g.age1 + scale_fill_manual(values = study.colors)

pdf(paste0(path, "fig1.study-tissue.study_age.pdf"), width = 9, height = 7)
print(g.age1)
dev.off()















