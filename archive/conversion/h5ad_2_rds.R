library(Seurat)
# library(SeuratDisk) # for Conver + LoadH5Seurat
# library(hdf5r)
library(anndata) # for read_h5ad

path <- "work/data/17.human_TabulaSapiens/24 tissues/"
for (f in dir(path, pattern = ".h5ad$")) {
	h5file <- paste0(path, f)

	# # method 1. SeuratDisk (MacPro不能用)
	# Convert(h5file, dest = "h5seurat", overwrite = FALSE)
	# seuratfile <- sub("h5ad$", "h5seurat", h5file)
	# data <- LoadH5Seurat(seuratfile)

	# method 2. Seurat (Tabula Muris的数据好用，Tabula Sapiens的竟然不能读)
	# data <- ReadH5AD(h5file) # only for Seurat3, deprecated by Seurat4
	
	# # method 3. Seurat - error: An object with name X/shape does not exist in this group (MacPro不能用)
	# data <- Read10X_h5(h5file)
	
	# method 4. anndata
	h5 <- read_h5ad(h5file)
	counts <- h5$layers$get("raw_counts") # 这个矩阵是行名为cell列名为基因的，跟比一般的反着，一般的是行名是基因列名时cell。所以在服务器上用的时候需要给转置过来。
	# metadata <- h5$obs
	data <- CreateSeuratObject(counts = counts) # , meta.data = metadata
	if (nrow(h5) != ncol(data) | ncol(h5) != nrow(data)) {
		print(c(f, "h5ad", rev(dim(h5)), "Seurat", dim(data)))
	}

	rdsfile <- sub("TS_", "", sub("h5ad", "rds", h5file))
	saveRDS(data, rdsfile)
}



