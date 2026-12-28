print(Sys.time())

library(Seurat)
library(Rcpp) # for cppFunction




path <- "work/output/17.human_TabulaSapiens/cellTypeMarker20201218/cellTyping/top200markers_top100boldGenes/"
test.save.path <- "work/output/17.human_TabulaSapiens/cellTypeMarker20201218/singleGene.ex0expCells_exLE10countCells/old2young_t-test.cell_num/"
exp.save.path <- "work/output/17.human_TabulaSapiens/cellTypeMarker20201218/singleGene.ex0expCells_exLE10countCells/filtered_exp/"

age.file <- "work/data/17.human_TabulaSapiens/donor_summaries.txt"
age <- read.table(age.file, header = T, sep = "\t", stringsAsFactors = F)[, c("ID", "Age.Median.56.")]
age1 <- age$Age.Median.56.
names(age1) <- age$ID




########## ########## ########## ########## ########## ##########
# extract expression of one gene from a matrix
code1 <- "
		NumericVector expfn1 (NumericMatrix expmtx, int idx) {
			NumericVector v = expmtx(idx - 1, _);
			return v;
		}
	"
cppFunction(code1)
########## ########## ########## ########## ########## ##########




for (f in dir(path, pattern = "rds")) {
	name <- strsplit(f, "[.]")[[1]][1]
	name1 <- tolower(name)
# if (name != "TTTTT") { next }
	print(name)

	x1 <- readRDS(paste0(path, name, ".rds"))
	count <- GetAssayData(x1, slot = "counts")
	exp <- GetAssayData(x1, slot = "data")
	cells <- colnames(exp)
	### count <- as.matrix(data.frame(count))
	### colnames(count) <- cells
	### exp <- as.matrix(data.frame(exp))
	### colnames(exp) <- cells
	genes <- row.names(exp)
	genes <- gsub("/", "%", genes)
	agingMk1 <- genes
	aging_idx_ary <- match(agingMk1, genes)

	ageGrp1 <- c()
	ids <- c()
        for (i in cells) {
                tmp <- strsplit(i, "-")[[1]]
                id <- tmp[grep("^TSP", tmp)]
		ids <- c(ids, id)
		ageGrp <- age1[id]
		ageGrp1 <- c(ageGrp1, ageGrp)
        }
	names(ageGrp1) <- cells
	ageGrp1 <- ifelse(ageGrp1 >= 60, "Old", "Young")

	cellTypes <- unique(x1[['cellType']]$cellType)
	cellTypes <- sort(setdiff(cellTypes, "Unknown"))

	for (ct in cellTypes) {
# if (ct != "CTCTCTCTCT") { next }
		print(ct)
		ct1 <- gsub(" ", "_", ct)
		ct1 <- gsub("/", "_or_", ct1)
		exp.save.path1 <- paste0(exp.save.path, name, ".", ct1, "/")
		if (! dir.exists(exp.save.path1)) {
			dir.create(exp.save.path1)
                }

		cells.ct <- row.names(x1[['cellType']])[x1[['cellType']]$cellType == ct & !is.na(x1[['cellType']])]
		### count.ct <- count[, cells.ct]
		count.ct <- as.matrix(data.frame(count[, cells.ct]))
		colnames(count.ct) <- cells.ct
		### exp.ct <- exp[, cells.ct]
		exp.ct <- as.matrix(data.frame(exp[, cells.ct]))
		colnames(exp.ct) <- cells.ct
		
		df <- data.frame()
		cand_idx <- 0
		for (cand_g in genes) {
			cand_idx <- match(cand_g, genes) # cand_idx + 1

			cells.tmp <- cells.ct[expfn1(count.ct, cand_idx) > 10]
			exp.tmp <- expfn1(exp.ct, cand_idx)
			names(exp.tmp) <- cells.ct
			cells.tmp <- intersect(cells.tmp, cells.ct[exp.tmp > 0]) # simply: cells.tmp <- cells.ct[(expfn1(count.ct, cand_idx) > 10) & (expfn1(exp.ct, cand_idx) > 0)]
			exp.tmp <- exp.tmp[cells.tmp]
			nCells <- length(cells.tmp)
			exp.y <- as.numeric(exp.tmp[cells.tmp[ageGrp1[cells.tmp] == "Young"]])
			exp.o <- as.numeric(exp.tmp[cells.tmp[ageGrp1[cells.tmp] == "Old"]])
			n.y <- length(exp.y)
			n.o <- length(exp.o)

			exp.tmp1 <- data.frame(exp.tmp)
			exp.tmp1$grp <- ageGrp1[row.names(exp.tmp1)]

			if (nCells > 0) {
				write.table(exp.tmp1, paste0(exp.save.path1, cand_g, ".txt"), quote = F, sep = "\t", row.names = T, col.names = F)
			} else {
				write(NULL, paste0(exp.save.path1, cand_g, ".txt")) # write.table("", paste0(exp.save.path1, cand_g, ".txt"), quote = F, sep = "\t", row.names = F, col.names = F)
			}

			log <- p <- p.Ogr <- p.Ygr <- NA
			if (n.y > 0 & n.o > 0) {
				log <- log2(mean(exp.o) / mean(exp.y))
			}
			if ((n.y > 1 & n.o > 1) & (length(unique(exp.y)) > 1 & length(unique(exp.o)) > 1)) {
				p <- t.test(exp.y, exp.o)$p.value
				p.Ogr <- t.test(exp.y, exp.o, alternative = "less")$p.value
				p.Ygr <- t.test(exp.y, exp.o, alternative = "greater")$p.value
			}
			df <- rbind(df, data.frame(gene = cand_g, log2FC_O2Y = log, p = p, p.Ogr = p.Ogr, p.Ygr = p.Ygr, num = nCells, num.old = n.o, num.young = n.y, stringsAsFactors = F))
		}
		write.table(df, file = paste0(test.save.path, name, ".", ct1, ".txt"), quote = F, sep = "\t", row.names = F, col.names = T)
	}
}			
		





