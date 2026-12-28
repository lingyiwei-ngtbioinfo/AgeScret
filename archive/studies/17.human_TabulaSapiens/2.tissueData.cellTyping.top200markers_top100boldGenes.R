library(Seurat)
library(ggplot2)
library(grid)



marker_rank <- 200
bold_rank <- 100


path <- "work/output/17.human_TabulaSapiens/cellTypeMarker20201218/clustering.QCby_nCount_mitoPer/"
save.path <- paste0("work/output/17.human_TabulaSapiens/cellTypeMarker20201218/cellTyping/top", marker_rank, "markers_top", bold_rank, "boldGenes/")

cellMk <- read.delim("work/data/cellTypeMarkers_minamino2TabulaSapiensSynonyms.20201218.txt", header = T, sep = "\t", stringsAsFactors = F, comment.char = "")
cellMk <- cellMk[cellMk$submarker_flag != "*", c(1, 3, 4, 6)]
colnames(cellMk) <- c("cellType", "gene", "mainFlag", "mainCategory")
cellMk$cellType1 <- sapply(strsplit(cellMk$cellType, "-"), `[`, 1)
cellMk$cellType2 <- sapply(strsplit(cellMk$cellType, "-"), `[`, 2)
cellMk$cellType3 <- sapply(strsplit(cellMk$cellType, "-"), `[`, 3)
# cellMk$cellType <- gsub("[+]", "plus", cellMk$cellType)
# cellMk$cellType <- gsub("[(]", "~", cellMk$cellType)
# cellMk$cellType <- gsub("[)]", "=", cellMk$cellType)



nDim <- 25
for (f in dir(path, "rds")) {
	name <- gsub("[.]rds", "", f)
	# print(name)
	file <- paste0(path, f)
	x1 <- readRDS(file)
	nCell <- ncol(GetAssayData(x1, "data"))

	markers <- read.table(paste0(path, name, "_markers.txt"), sep = "\t", header = T, stringsAsFactors = F)

	cluCellNum <- data.frame(table(x1[['seurat_clusters']]))
	colnames(cluCellNum) <- c("cluster", "cellNumber")
	write.table(cluCellNum, paste0(save.path, name, "_clusterCellNumber.txt"), quote = F, sep = "\t", row.names = F, col.names = T)

	ct <- data.frame()
	for (c in levels(x1[['seurat_clusters']]$seurat_clusters)) {
		if (cluCellNum[cluCellNum$cluster == c, "cellNumber"] / sum(cluCellNum$cellNumber) < 0.01) { next } 
		markers_tmp <- markers[markers$cluster == c & markers$avg_logFC > 0, ]
		rank <- match(cellMk$gene, markers_tmp$gene)
		ct_tmp <- data.frame(cluster = c, cell_n = cluCellNum[cluCellNum$cluster == c, "cellNumber"], cellMarker = cellMk$gene, rank = rank, p_val = markers_tmp[rank, "p_val"], p_val_adj = markers_tmp[rank, "p_val_adj"], cellType = cellMk$cellType, cellType1 = cellMk$cellType1, cellType2 = cellMk$cellType2, cellType3 = cellMk$cellType3, mainFlag = cellMk$mainFlag, stringsAsFactors = F)
		ct_tmp <- ct_tmp[order(ct_tmp$rank), ]
		ct <- rbind(ct, ct_tmp)
	}
	ct <- ct[!is.na(ct$rank), ]
	ct <- ct[ct$rank <= marker_rank, ]
	# ct <- ct[ct$p_val_adj < 0.05, ] # default
	write.table(ct, paste0(save.path, name, "_cellTypeMapping.txt"), quote = F, sep = "\t", row.names = F, col.names = T)
	# ct <- read.table(paste0(save.path, name, "_cellTypeMapping.txt"), header = T, sep = "\t", stringsAsFactors = F)

	ct1 <- data.frame()
	for (c in unique(ct$cluster)) {
		ct_tmp <- ct[ct$cluster == c, ]
		ct_tmp <- ct_tmp[order(ct_tmp$cellType), ]
		ct_uniq <- unique(ct_tmp$cellType)
		cellType <- NA
		if (length(ct_uniq) == 1) { # only 1 candidate cell type
			cellType <- ct_uniq
		} else { # >= 2 candidate cell types
			ct_uniq.global <- ct_uniq[grepl("Global", ct_uniq)]
			ct_uniq.exglobal <- ct_uniq[! grepl("Global", ct_uniq)]
			ct_uniq.global_parent <- sub("-Global", "", ct_uniq[grepl("Global", ct_uniq)])
			global_flag1 <- length(ct_uniq.global) > 0 & length(ct_uniq.exglobal) > 0
			global_flag2 <- FALSE
			if (global_flag1) {
				if (sum(sapply(ct_uniq.global_parent, function(a) { grepl(a, ct_uniq.exglobal) })) > 0) {
					global_flag2 <- TRUE
				}
			}
			global_flag <- global_flag1 & global_flag2
			if (global_flag) { # non-Global canddidate cell types (xxx-Global) exist, and Global's parent candidate cell types (xxx-others) exist
				ct_uniq1 <- ct_uniq[! grepl("Global", ct_uniq)]
				ct_tmp1 <-  ct_tmp[ct_tmp$cellType %in% ct_uniq.exglobal, ]
				if (length(ct_uniq1) == 1) { # only 1 non-Global candidate cell type
					cellType <- ct_uniq1
				} else if (length(ct_uniq1) > 1) { # >= 2 non-Global candidate cell types
					ct_uniq2 <- unique(ct_tmp1[ct_tmp1$rank <= bold_rank & ct_tmp1$mainFlag == "*", "cellType"])
					if (length(ct_uniq2) == 1) { # only 1 non-Global main-gene candidate cell type
						cellType <- ct_uniq2
					} else if (length(ct_uniq2) > 1) { # >= 2 non-Global main-gene candidate cell types --> calculate score
						score <- sapply(ct_uniq2, function(a) { r <- which(ct_tmp1$cellType == a); sum(ct_tmp1[r, "rank"]) / length(r) })
						score1 <- min(score)
						cellType <- names(score[score == score1])
					} else if (length(ct_uniq2) == 0) { # no non-Global main-gene candidate cell types --> calculate score
						score <- sapply(ct_uniq1, function(a) { r <- which(ct_tmp1$cellType == a); sum(ct_tmp1[r, "rank"]) / length(r) })
						score1 <- min(score)
						cellType <- names(score[score == score1])
					}
				}
			}
			
			global_flag3 <- FALSE
			if (length(ct_uniq.global_parent) > 0) {
				if (sum(sapply(ct_uniq.global_parent, function(a) { grepl(a, cellType) })) > 0) {
					global_flag3 <- TRUE
				}
			}
			if (! global_flag | (global_flag & ! global_flag3)) { # xxx-others (cell types with same parent of Global candidates) is not most possible cellType, or Global candidate cell types do not exsit, or only Global candidate cell types exist --> make Global candidates into scoring with others equally
				ct_uniq2 <- unique(ct_tmp[ct_tmp$rank <= bold_rank & ct_tmp$mainFlag == "*", "cellType"])
				if (length(ct_uniq2) == 1) { # only 1 main-gene candidate cell type
					cellType <- ct_uniq2
				} else if (length(ct_uniq2) > 1) { # >= 2 non-Global main-gene candidate cell types --> calculate score
					score <- sapply(ct_uniq2, function(a) { r <- which(ct_tmp$cellType == a); sum(ct_tmp[r, "rank"]) / length(r) })
					score1 <- min(score)
					cellType <- names(score[score == score1])
				} else if (length(ct_uniq2) == 0) { # no non-Global main-gene candidate cell types --> calculate score
					score <- sapply(ct_uniq, function(a) { r <- which(ct_tmp$cellType == a); sum(ct_tmp[r, "rank"]) / length(r) })
					score1 <- min(score)
					cellType <- names(score[score == score1])
				}
			}
		}

		cellMarker_ary <- ct_tmp[ct_tmp$cellType %in% cellType, "cellMarker"]
		cellMarker_flag_ary <- ct_tmp[ct_tmp$cellMarker %in% cellMarker_ary & ct_tmp$cellType %in% cellType, "mainFlag"]
		rank_ary <- ct_tmp[ct_tmp$cellType %in% cellType, "rank"]
		df.ary <- data.frame(cellMarker = cellMarker_ary, flag = cellMarker_flag_ary, rank = rank_ary, stringsAsFactors = F)
		df.ary <- unique(df.ary)
		df.ary <- df.ary[order(df.ary$cellMarker), ]
		df.ary$cellMarker_flag <- paste0(df.ary$cellMarker, df.ary$flag)
		cellMarker <- paste(df.ary$cellMarker_flag, collapse = ",")
		rank <- paste(df.ary$rank, collapse = ",")
		ct1 <- rbind(ct1, data.frame(cluster = c, cellType = cellType, cellMarker = cellMarker, geneRank = rank, stringsAsFactors = F))
	}
	ct1$mainCategory <- cellMk[match(ct1$cellType, cellMk$cellType), "mainCategory"]
	write.table(ct1, paste0(save.path, name, "_cellType.txt"), quote = F, sep = "\t", row.names = F, col.names = T)
	# ct1 <- read.table(paste0(save.path, name, "_cellType.txt"), header = T, sep = "\t", stringsAsFactors = F)


	# t-sne plot
	tsne_flag <- TRUE
	tryCatch ( {
		x1 <- RunTSNE(object = x1, reduction = "pca", dims = 1 : nDim, do.fast = T, perplexity = 50)
	}, error = function(e) { tsne_flag <<- FALSE } )
	if (tsne_flag) {
		x1 <- RunTSNE(object = x1, reduction = "pca", dims = 1 : nDim, do.fast = T, perplexity = 50)
	} else {
print(c(folder, name))
		x1 <- RunTSNE(object = x1, reduction = "pca", dims = 1 : nDim, do.fast = T, perplexity = 50, check_duplicates = FALSE)
	}
	x1[['cellType']] <- ct1[match(as.character(Idents(x1)), ct1$cluster), "cellType"]
	saveRDS(x1, paste0(save.path, name, ".rds"))

	pdf(file = paste0(save.path, name, "_tsne.pdf"), width = 16)
	lo <- grid.layout(nrow = 1, ncol = 3, width = c(7.1, 0.2, 8.7), heights = 1)
	pushViewport(viewport(layout = lo))
	pushViewport(viewport(layout.pos.row = 1, layout.pos.col = 1))
        print(DimPlot(x1, reduction = "tsne", pt.size = 2, label = T, label.size = 12), newpage = F)
	popViewport()
	pushViewport(viewport(layout.pos.row = 1, layout.pos.col = 3))
	print(DimPlot(x1, group.by = 'cellType', reduction = "tsne", pt.size = 2, label = T, label.size = 6.5), newpage = F)
	popViewport()
	popViewport()
       	dev.off()
}











