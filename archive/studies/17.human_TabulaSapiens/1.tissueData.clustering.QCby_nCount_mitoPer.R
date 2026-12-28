library(Seurat)
library(ggplot2)
library(grid)



path <- "work/data/17.human_TabulaSapiens/"
save.path <- "work/output/17.human_TabulaSapiens/cellTypeMarker20201218/clustering.QCby_nCount_mitoPer/"





nDim <- 25
for (f in dir(path, pattern = "rds$")) {
	name <- strsplit(f, "[.]")[[1]][1]
	print(name)
	file <- paste0(path, f)
	x0 <- readRDS(file)
	counts <- GetAssayData(x0, slot = "counts")
	counts <- counts[grepl("TSP", rownames(counts)), ]

	if (name == "Lung" | name == "Lymph_Node" | name == "Blood") {
		counts1 <- counts[1 : (ceiling(nrow(counts) / 2)), ]
		counts2 <- counts[(ceiling(nrow(counts) / 2) + 1) : nrow(counts), ]
		counts1.t <- t(as.matrix(counts1))
		counts2.t <- t(as.matrix(counts2))
		counts.t <- cbind(counts1.t, counts2.t)
	} else {
		counts.t <- t(as.matrix(counts))
	}
	x <- CreateSeuratObject(counts = counts.t, min.cells = 3, min.features = 200, project = name) # row.names得是基因才行

	# QC # 虽然readme.md里写着什么facs_selection，但是我用的是droplet标准
	qc <- 'nCount_RNA >= 2000'

	# x1 <- subset(x, features = row.names(x)[!grepl("^ERCC-", row.names(x))]) # special for this paper
	x1 <- x

	# mitochondrial RNAs
	mito.features <- grep("^MT-", row.names(x1))
	if (! all(is.na(mito.features))) {
		percent.mito <- PercentageFeatureSet(x1, features = mito.features) / 100
		x1[['percent.mito']] <- percent.mito
		qc <- paste(qc, 'percent.mito <= 0.1', sep = " & ")
	}

	qc1 <- paste('WhichCells(x1, expression =', qc, ')')
	selected <- eval(parse(text = qc1))
	x1 <- subset(x1, cells = selected)
	# qc <- paste(qc, 'rm ERCC- genes', sep = " & ")
	sta <- data.frame(tissue = name, project = name, raw_nFeatures = nrow(x), raw_nCells = ncol(x), nFeatures = nrow(GetAssayData(x1, slot = "data")), nCells = ncol(GetAssayData(x1, slot = "data")), qc = qc, stringsAsFactors = F)
	if (name == "Bladder") {
		write.table(sta, paste0(save.path, "QC_nFeatures_nCells.txt"), quote = F, sep = "\t", row.names = F, col.names = T, append = F)
	} else {
		write.table(sta, paste0(save.path, "QC_nFeatures_nCells.txt"), quote = F, sep = "\t", row.names = F, col.names = F, append = T)
	}

	nCell <- ncol(GetAssayData(x1, "data"))
	nReso <- ifelse(nCell < 3000, 0.2, ifelse(nCell < 10000, 0.3, 0.4))

	x1 <- NormalizeData(x1, normalization.method = "LogNormalize")
	x1 <- FindVariableFeatures(x1)
	x1 <- ScaleData(x1, vars.to.regress = c("nCount_RNA", "percent.mito"))
	x1 <- RunPCA(x1, npcs = nDim)
	x1 <- FindNeighbors(x1, reduction = "pca", dims = 1 : nDim)
	x1 <- FindClusters(x1, resolution = nReso)

	x1@meta.data <- cbind(x1@meta.data, x0@meta.data[colnames(x1), setdiff(names(x0@meta.data), names(x1@meta.data))])

	active.assay <- "RNA" # use all genes
	markers <- FindAllMarkers(x1)
	write.table(markers, paste0(save.path, name, "_markers.txt"), quote = F, sep = "\t", row.names = F, col.names = T)
	saveRDS(x1, paste0(save.path, name, ".rds"))

	write(row.names(x), paste0(save.path, name, "_allGenes.txt"))
}











