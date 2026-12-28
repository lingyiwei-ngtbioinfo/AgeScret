library(ggplot2)
library(RColorBrewer)
library(reshape2)
library(matrixStats)
library(mgcv)
library(patchwork)
library(dplyr)



path <- "work/summary5/output/20241120_forLIUYUTING/expPattern_byPseudotime/20241217_7studies-tissues/"
genePair_path <- paste0(path, "liu_genePair/")
exp_path <- paste0(path, "ageGrp_byMed.filtered_exp/")
save.path <- paste0(path, "filtered_exp.celltypeMarkers_vs_genesInOtherCelltypes.pseudotimeBy_1celltypeMarker/")
tissues <- read.table(paste0(genePair_path, "candidate_studies-tissues.txt"), header = F, stringsAsFactors = F, sep = "\t")
colnames(tissues) <- c("study", "tissue")


for (gp_file in rev(dir(genePair_path, "[0-9].csv"))[c(2, 4)]) {
	gp_folder <- gsub("[.]csv$", "", gp_file)
	gp <- read.csv(paste0(genePair_path, gp_file), header = T, stringsAsFactors = F, sep = ",")
	for (std in tissues$study) {
		t <- tissues[tissues$study == std, "tissue"]
		gp2 <- gp[gp$study == std & gp$tissue == t, c("source", "target", "cellType")]
		celltypes <- sort(unique(gp2$cellType))
		colors <- c(brewer.pal(9, "Set1"), brewer.pal(8, "Set2"), brewer.pal(8, "Set3"))[1 : length(celltypes)]
		names(colors) <- celltypes
		
		# ave.df <- data.frame()
		# exp.df <- data.frame()
		# for (ct in celltypes) {
			# exp_path1 <- paste0(exp_path, dir(exp_path)[grep(gsub("[+]", "[+]", gsub(":", "[:]", std)), dir(exp_path))], "/", gsub(" ", "_", t), ".", gsub(" ", "_", ct), "/")
			# for (geneset_ct in celltypes) {
				# genes <- sort(unique(as.character(as.matrix(gp2[gp2$cellType == geneset_ct, c("source", "target")]))))
					
				# exp.df1 <- data.frame()
				# for (gene in genes) {
					# if (! file.exists(paste0(exp_path1, gene, ".txt"))) { next }
					# exp <- read.table(paste0(exp_path1, gene, ".txt"))
					# colnames(exp) <- c("cell", "exp", "ageGrp")
					# exp.df1 <- rbind(exp.df1, data.frame(geneSet_cellType = geneset_ct, gene = gene, exp))
				# }
				
				# if (nrow(exp.df1) == 0) { next }
				# exp.df2 <- dcast(data = exp.df1[, c("gene", "cell", "exp")], cell ~ gene)
				# genes1 <- intersect(genes, colnames(exp.df2[2 : ncol(exp.df2)]))
				# if (length(genes1) > 1) {
					# exp.df2$genes_num <- rowSums(!is.na(exp.df2[, genes1]))
				# } else {
					# exp.df2$genes_num <- rowSums(data.frame(!is.na(exp.df2[, genes1])))
				# }
				# exp.df2 <- exp.df2[exp.df2$genes_num > 0, ]
				# if (length(genes1) > 1) {
					# exp.df2$mean <- rowMeans(exp.df2[, genes1], na.rm = T)
					# exp.df2$sd <- rowSds(as.matrix(exp.df2[, genes1]), na.rm = T)
				# } else {
					# exp.df2$mean <- exp.df2[, genes1]
					# exp.df2$sd <- 0
				# }
				# exp.df2$se <- exp.df2$sd / sqrt(length(genes1))
				# exp.df2$CI_lower <- exp.df2$mean - 1.96 * exp.df2$se
				# exp.df2$CI_upper <- exp.df2$mean + 1.96 * exp.df2$se	
				
				# ave.df <- rbind(ave.df, data.frame(cellType = ct, geneSet_cellType = geneset_ct, exp.df2[, c("cell", "genes_num", "mean", "sd", "se", "CI_lower", "CI_upper")], stringsAsFactors = F))
				# exp.df <- rbind(exp.df, data.frame(cellType = ct, exp.df1))
			# }
		# }
		# write.table(ave.df, paste0(save.path, gp_folder, "/exp/", paste(std, t, sep = "~"), ".ave.txt"), row.names = F, col.names = T, quote = F, sep = "\t")
		# write.table(exp.df, paste0(save.path, gp_folder, "/exp/", paste(std, t, sep = "~"), ".exp.txt"), row.names = F, col.names = T, quote = F, sep = "\t")

		ave.df <- read.table(paste0(save.path, gp_folder, "/exp/", paste(std, t, sep = "~"), ".ave.txt"), header = T, sep = "\t", stringsAsFactors = F)
		exp.df <- read.table(paste0(save.path, gp_folder, "/exp/", paste(std, t, sep = "~"), ".exp.txt"), header = T, sep = "\t", stringsAsFactors = F)

		for (ct in celltypes) {
			markers <- sort(unique(as.character(as.matrix(gp2[gp2$cellType == ct, c("source", "target")])))) # all markers of this celltype, used as pseudotime markers
			for (marker in markers) {
print(c(gp_file, std, t, ct, marker))
				pseudotime <- data.frame()
				for (ct1 in celltypes) {
print(c(gp_folder, std, t, ct, ct1, marker))
					exp_path1 <- paste0(exp_path, dir(exp_path)[grep(gsub("[+]", "[+]", gsub(":", "[:]", std)), dir(exp_path))], "/", gsub(" ", "_", t), ".", gsub(" ", "_", ct1), "/")
					if (! file.exists(paste0(exp_path1, marker, ".txt"))) { next }
					marker_exp <- read.table(paste0(exp_path1, marker, ".txt"))
					marker_exp <- marker_exp[order(marker_exp$V2), ]
					row.names(marker_exp) <- marker_exp[, 1]
					marker_exp <- marker_exp[, -1]
					colnames(marker_exp) <- c("exp", "ageGrp")
					marker_exp$pseudo_exp <- marker_exp$exp / max(marker_exp$exp) * nrow(marker_exp)
					marker_exp$cell_ID <- 1 : nrow(marker_exp)
					pseudotime <- rbind(pseudotime, marker_exp)
				}
				# ave.df1 <- ave.df[ave.df$cell %in% row.names(pseudotime), ]
				# ave.df1$cell <- factor(ave.df1$cell, levels = as.factor(row.names(pseudotime)))
				# ave.df1$marker_exp <- pseudotime[ave.df1$cell, "exp"]
				# ave.df1$marker_pseudoexp <- pseudotime[ave.df1$cell, "pseudo_exp"]
				# ave.df1$cell_ID <- pseudotime[ave.df1$cell, "cell_ID"]
				# celltypes1 <- as.character(unique(ave.df1$geneSet_cellType))
				
				cts <- sort(unique(gp2[gp2$source == marker | gp2$target == marker, "cellType"]))
				
				exp.df1 <- exp.df[exp.df$cell %in% row.names(pseudotime), ]
				exp.df1$cell <- factor(exp.df1$cell, levels = as.factor(row.names(pseudotime)))
				exp.df1$marker_exp <- pseudotime[exp.df1$cell, "exp"]
				exp.df1$marker_pseudoexp <- pseudotime[exp.df1$cell, "pseudo_exp"]
				exp.df1$cell_ID <- pseudotime[exp.df1$cell, "cell_ID"]
				celltypes1 <- as.character(unique(exp.df1$geneSet_cellType))
				
				# # g <- ggplot(ave.df1)
				# # g <- g + geom_line(aes(x = cell, y = mean, group = interaction(cellType, geneSet_cellType)))
				# # g <- g + geom_smooth(aes(x = cell_ID, y = mean, group = interaction(cellType, geneSet_cellType)), color = "yellow")
				# # g <- g + facet_grid(geneSet_cellType ~ cellType, scales = "free", switch = "y")

				# g <- ggplot(ave.df1)
				# g <- g + geom_smooth(aes(x = cell_ID, y = mean, group = geneSet_cellType, color = geneSet_cellType, fill = geneSet_cellType), alpha = 0.2, linewidth = 1.5, span = 0.5)
				# g <- g + facet_wrap(. ~ cellType, scales = "free", nrow = 1)
				# g <- g + theme_classic() + theme(text = element_text(color = "black", face = "bold"), axis.ticks = element_blank(), axis.text.x = element_blank(), axis.text.y = element_text(size = 12), panel.grid.major = element_blank(), panel.grid.minor = element_blank(), strip.background = element_blank(), strip.text.x = element_text(size = 14, face = "bold.italic", color = "grey40"), legend.title = element_text(size = 16), legend.text = element_text(size = 14, face = "plain"), strip.text.y = element_blank(), axis.title.x = element_text(face = "bold.italic", size = 18), axis.title.y = element_text(size = 18), plot.title = element_text(vjust = 0.5, hjust = 0.5, size = 14), plot.subtitle = element_text(vjust = 0.5, hjust = 0.5, size = 20))
				# g <- g + labs(x = paste0("Pseudotime by ", marker, "\n(marker of ", paste(cts, collapse = ", "), ")"), y = "Expression", title = paste(std, t, sep = ": "), subtitle = paste(ct, marker, sep = ": "))
				# g <- g + scale_color_manual(values = colors[celltypes1], name = "Genes from celltypes:")
				# g <- g + scale_fill_manual(values = colors[celltypes1], name = "Genes from celltypes:")
				# g <- g + scale_x_discrete(expand = c(0.01, 0))
				
				# pdf(paste0(save.path, gp_folder, "/", paste(std, t, ct, marker, sep = "~"), ".pdf"), width = 6 + length(unique(ave.df1$cellType)) * 3, height = 4.2)
				# print(g)
				# dev.off()

				g <- ggplot(exp.df1)
				if (min(table(unique(exp.df1[, c(1, 2, 4)])[, 1 : 2])) < 10) {
					g <- g + geom_smooth(aes(x = cell_ID, y = exp, group = geneSet_cellType, color = geneSet_cellType, fill = geneSet_cellType), method = "loess", alpha = 0.2, linewidth = 1.5, span = 0.6)
				} else {
					g <- g + geom_smooth(aes(x = cell_ID, y = exp, group = geneSet_cellType, color = geneSet_cellType, fill = geneSet_cellType), alpha = 0.2, linewidth = 1.5, span = 0.4)
				}
				g <- g + facet_wrap(. ~ cellType, scales = "free", nrow = 1)
				g <- g + theme_classic() + theme(text = element_text(color = "black", face = "bold"), axis.ticks = element_blank(), axis.text.x = element_blank(), axis.text.y = element_text(size = 12), panel.grid.major = element_blank(), panel.grid.minor = element_blank(), strip.background = element_blank(), strip.text.x = element_text(size = 14, face = "bold.italic", color = "grey40"), legend.title = element_text(size = 16), legend.text = element_text(size = 14, face = "plain"), strip.text.y = element_blank(), axis.title.x = element_text(face = "bold.italic", size = 18), axis.title.y = element_text(size = 18), plot.title = element_text(vjust = 0.5, hjust = 0.5, size = 14), plot.subtitle = element_text(vjust = 0.5, hjust = 0.5, size = 20))
				g <- g + labs(x = paste0("Pseudotime by ", marker, "\n(marker of ", paste(cts, collapse = ", "), ")"), y = "Expression", title = paste(std, t, sep = ": "), subtitle = paste(ct, marker, sep = ": "))
				g <- g + scale_color_manual(values = colors[celltypes1], name = "Genes from celltypes:")
				g <- g + scale_fill_manual(values = colors[celltypes1], name = "Genes from celltypes:")
				g <- g + scale_x_discrete(expand = c(0.01, 0))
								
				pdf(paste0(save.path, gp_folder, "/", paste(std, t, ct, marker, sep = "~"), ".pdf"), width = 6 + length(unique(exp.df1$cellType)) * 3, height = 4.2)
				print(g)
				dev.off()
			}
		}
	}
}	
		



