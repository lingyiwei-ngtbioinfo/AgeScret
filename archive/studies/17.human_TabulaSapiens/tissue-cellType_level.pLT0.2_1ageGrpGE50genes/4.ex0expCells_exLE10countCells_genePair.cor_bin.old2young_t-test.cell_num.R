print(Sys.time())


library(Rcpp) # for cppFunction


test_num.path <- "work/output/17.human_TabulaSapiens/cellTypeMarker20201218/singleGene.ex0expCells_exLE10countCells/old2young_t-test.cell_num/"
exp.path <- "work/output/17.human_TabulaSapiens/cellTypeMarker20201218/singleGene.ex0expCells_exLE10countCells/filtered_exp/"
save.path <- "work/output/17.human_TabulaSapiens/cellTypeMarker20201218/tissue-cellType_level.pLT0.2_1ageGrpGE50genes.ex0expCells_exLE10countCells/"




########## ########## ########## ########## ########## ##########
# make 10-cell bins and calculate means for a vector
code2 <- "
		NumericVector binMean (NumericVector eexxpp) {
			int m = eexxpp.size();
			int n = m % 10 == 0 ? m / 10 : m / 10 + 1;
			NumericVector v(n);
			int len;
			for (int i = 0; i < n; i++) {
				len = (i + 1) * 10 > m ? m - i * 10 : 10;
				double ans = 0;
				for (int j = 0; j < len; j++) {
					ans = ans + eexxpp[i * 10 + j];
				}
				ans = ans / len;
				v[i] = ans;
			}
			return v;
		}
	"
cppFunction(code2)
########## ########## ########## ########## ########## ##########



########## ########## ########## ########## ########## ##########
# make 10-cell bins and calculate medians for a vector
code3 <- "
		NumericVector binMedian (NumericVector eexxpp) {
			int m = eexxpp.size();
			int n = m % 10 == 0 ? m / 10 : m / 10 + 1;
			NumericVector v(n);
			int len;
			for (int i = 0; i < n; i++) {
				len = (i + 1) * 10 > m ? m - i * 10 : 10;
				NumericVector vv(len);
				for (int j = 0; j < len; j++) {
					vv[j] = eexxpp[i * 10 + j];
				}
				unique(vv);
				if (len % 2 == 0) {
					v[i] = (vv[len / 2 - 1] + vv[len / 2]) / 2;
				} else {
					v[i] = vv[len / 2];
				}
			}
			return v;
		}
	"
cppFunction(code3)
########## ########## ########## ########## ########## ##########



# geneNum <- data.frame(tissue = character(0), cellType = character(0), gene_num = numeric(0), stringsAsFactors = F)
for (f in dir(test_num.path, pattern = "[A-z][.][A-Z]")) {
	name <- sub("[.]txt", "", f)
	tissue <- strsplit(name, "[.]")[[1]][1]
	tissue1 <- tolower(tissue)
	ct1 <- strsplit(name, "[.]")[[1]][2]
	ct <- sub("_or_", "/", ct1)
	ct <- gsub("_", " ", ct)
# if (tissue != "TTTTT") { next }
# if (ct != "CTCTCTCTCT") { next }
	exp.path1 <- paste0(exp.path, name, "/")
	
	df <- read.table(paste0(test_num.path, f), header = T, row.names = 1, sep = "\t")
	df <- df[! is.na(df$p), ]
	if (nrow(df) == 0) { next }
	df1 <- df[df$p < 0.2, ]
	df1 <- df1[df1$num.old >= 50 & df1$num.young >= 50, ]
	genes <- row.names(df1)
	if (length(genes) <= 1) { next }

	# geneNum <- rbind(geneNum, data.frame(tissue = tissue, cellType = ct, gene_num = length(genes), stringsAsFactors = F))
	
	stat <- data.frame(gene1 = character(0), gene2 = character(0), cor_pearson = numeric(0), cor_pearson.binMean = numeric(0), cor_pearson.binMedian = numeric(0), cor_spearman = numeric(0), cor_spearman.binMean = numeric(0), cor_spearman.binMedian = numeric(0), log2FC1_O2Y = numeric(0), p1 = numeric(0), p1.Ogr = numeric(0), p1.Ygr = numeric(0), grGrp1 = character(0), log2FC2_O2Y = numeric(0), p2 = numeric(0), p2.Ogr = numeric(0), p2.Ygr = numeric(0), grGrp2 = character(0), cell_n = numeric(0), cell_n.o = numeric(0), cell_n.y = numeric(0), stringsAsFactors = F)
	commonCellP <- data.frame(gene1 = character(0), gene2 = character(0), log2FC1_O2Y = numeric(0), p1 = numeric(0), p1.Ogr = numeric(0), p1.Ygr = numeric(0), grGrp1 = character(0), log2FC2_O2Y = numeric(0), p2 = numeric(0), p2.Ogr = numeric(0), p2.Ygr = numeric(0), grGrp2 = character(0), stringsAsFactors = F)

	print(Sys.time())
	genes1 <- genes  # Serial execution instead of a cluster job range
	gpn <- 0
	for (cand_g in genes1) {
		exp.old <- paste0(exp.path1, cand_g, ".txt")
		exp.save.path <- paste0(save.path, "filtered_exp/", name, "/")
		if (!file.exists(exp.save.path)) {
			dir.create(exp.save.path)
		}
		exp.new <- paste0(exp.save.path, cand_g, ".txt")
		file.copy(exp.old, exp.new)

		cand_idx <- match(cand_g, genes)
		cand_exp <- read.table(paste0(exp.path1, cand_g, ".txt"), header = F, sep = "\t", row.names = 1, stringsAsFactors = F)
		cand_cells <- row.names(cand_exp)

		for (aging_g in genes) {
			aging_idx <- match(aging_g, genes)
			if (aging_idx == cand_idx) { next }

			if (gpn != 0 & gpn %% 1000 == 0) {
				if (gpn == 1000) {
					if (genes1[1] == genes[1]) {
						write.table(stat, file = paste0(save.path, "stat/", name, ".nnnnn.txt"), quote = F, sep = "\t", row.names = F, col.names = T)
						write.table(commonCellP, file = paste0(save.path, "stat/commonCells_P/", name, ".nnnnn.txt"), quote = F, sep = "\t", row.names = F, col.names = T)
					} else {
						write.table(stat, file = paste0(save.path, "stat/", name, ".nnnnn.txt"), quote = F, sep = "\t", row.names = F, col.names = F)
						write.table(commonCellP, file = paste0(save.path, "stat/commonCells_P/", name, ".nnnnn.txt"), quote = F, sep = "\t", row.names = F, col.names = F)
					}
				} else {
					write.table(stat, file = paste0(save.path, "stat/", name, ".nnnnn.txt"), quote = F, sep = "\t", row.names = F, col.names = F, append = T)
					write.table(commonCellP, file = paste0(save.path, "stat/commonCells_P/", name, ".nnnnn.txt"), quote = F, sep = "\t", row.names = F, col.names = F, append = T)
				}
				stat <- data.frame(gene1 = character(0), gene2 = character(0), cor_pearson = numeric(0), cor_pearson.binMean = numeric(0), cor_pearson.binMedian = numeric(0), cor_spearman = numeric(0), cor_spearman.binMean = numeric(0), cor_spearman.binMedian = numeric(0), log2FC1_O2Y = numeric(0), p1 = numeric(0), p1.Ogr = numeric(0), p1.Ygr = numeric(0), grGrp1 = character(0), log2FC2_O2Y = numeric(0), p2 = numeric(0), p2.Ogr = numeric(0), p2.Ygr = numeric(0), grGrp2 = character(0), cell_n = numeric(0), cell_n.o = numeric(0), cell_n.y = numeric(0), stringsAsFactors = F)
				commonCellP <- data.frame(gene1 = character(0), gene2 = character(0), log2FC1_O2Y = numeric(0), p1 = numeric(0), p1.Ogr = numeric(0), p1.Ygr = numeric(0), grGrp1 = character(0), log2FC2_O2Y = numeric(0), p2 = numeric(0), p2.Ogr = numeric(0), p2.Ygr = numeric(0), grGrp2 = character(0), stringsAsFactors = F)
			}

			aging_exp <- read.table(paste0(exp.path1, aging_g, ".txt"), header = F, sep = "\t", row.names = 1, stringsAsFactors = F)
                	aging_cells <- row.names(aging_exp)
			cells <- intersect(cand_cells, aging_cells)
			n <- length(cells)
			if (n == 0) {
				n.o <- n.y <- 0
			} else {
				ageGrp1 <- aging_exp[cells, "V3"] # the same to cad_exp[cells, "V3"]
				names(ageGrp1) <- cells
				ageGrp2 <- ifelse(ageGrp1 == "Young", 1, 2)
				n.o <- sum(ageGrp1[cells] == "Old")
				n.y <- sum(ageGrp1[cells] == "Young")
			}

			exp <- data.frame(cand = cand_exp[cells, 1], aging = aging_exp[cells, 1], grp = ageGrp1[cells], stringsAsFactors = F)
			row.names(exp) <- cells
			exp <- exp[order(exp$cand, exp$aging, ageGrp2[cells]), ]
			exp$grp <- factor(exp$grp, levels = c("Young", "Old"))
			binmean.cand <- binMean(exp$cand)
			binmean.age <- binMean(exp$aging)
			binmedian.cand <- binMedian(exp$cand)
			binmedian.age <- binMedian(exp$aging)

			c_pearson <- cor(exp$aging, exp$cand)
			c_pearson.binMean <- cor(binmean.age, binmean.cand)
			c_pearson.binMedian <- cor(binmedian.age, binmedian.cand)
			c_spearman <- cor(exp$aging, exp$cand, method = "spearman")
			c_spearman.binMean <- cor(binmean.age, binmean.cand, method = "spearman")
			c_spearman.binMedian <- cor(binmedian.age, binmedian.cand, method = "spearman")

			candlog <- candp <- candp.Ogr <- candp.Ygr <- aginglog <- agingp <- agingp.Ogr <- agingp.Ygr <- NA
			if (length(table(ageGrp1[cells])) == 2) {
				candexp.y <- exp[exp$grp == "Young", "cand"]
				candexp.o <- exp[exp$grp == "Old", "cand"]
				candlog <- log2(mean(candexp.o) / mean(candexp.y))
				if (! ((length(unique(candexp.y)) == 1 | length(unique(candexp.o)) == 1) | length(candexp.y) <= 1 | length(candexp.o) <= 1)) {
					candp <- t.test(candexp.y, candexp.o)$p.value
					candp.Ogr <- t.test(candexp.y, candexp.o, alternative = "less")$p.value
					candp.Ygr <- t.test(candexp.y, candexp.o, alternative = "greater")$p.value
				}
				agingexp.y <- exp[exp$grp == "Young", "aging"]
				agingexp.o <- exp[exp$grp == "Old", "aging"]
				aginglog <- log2(mean(agingexp.o) / mean(agingexp.y))
				if (! ((length(unique(agingexp.y)) == 1 | length(unique(agingexp.o)) == 1) | length(agingexp.y) <= 1 | length(agingexp.o) <= 1)) {
					agingp <- t.test(agingexp.y, agingexp.o)$p.value
					agingp.Ogr <- t.test(agingexp.y, agingexp.o, alternative = "less")$p.value
					agingp.Ygr <- t.test(agingexp.y, agingexp.o, alternative = "greater")$p.value
				}
			}
			commonCellP1 <- data.frame(gene1 = cand_g, gene2 = aging_g, log2FC1_O2Y = candlog, p1 = candp, p1.Ogr = candp.Ogr, p1.Ygr = candp.Ygr, grGrp1 = ifelse(candp.Ogr < candp.Ygr, "Old", "Young"), log2FC2_O2Y = aginglog, p2 = agingp, p2.Ogr = agingp.Ogr, p2.Ygr = agingp.Ygr, grGrp2 = ifelse(agingp.Ogr < agingp.Ygr, "Old", "Young"), stringsAsFactors = F)
			commonCellP <- rbind(commonCellP, commonCellP1)

			origcandlog <- df[cand_g, "log2FC_O2Y"]
			origcandp <- df[cand_g, "p"]
			origcandp.Ogr <- df[cand_g, "p.Ogr"]
			origcandp.Ygr <- df[cand_g, "p.Ygr"]
			origaginglog <- df[aging_g, "log2FC_O2Y"]
			origagingp <- df[aging_g, "p"]
			origagingp.Ogr <- df[aging_g, "p.Ogr"]
			origagingp.Ygr <- df[aging_g, "p.Ygr"]

			stat1 <- data.frame(gene1 = cand_g, gene2 = aging_g, cor_pearson = c_pearson, cor_pearson.binMean = c_pearson.binMean, cor_pearson.binMedian = c_pearson.binMedian, cor_spearman = c_spearman, cor_spearman.binMean = c_spearman.binMean, cor_spearman.binMedian = c_spearman.binMedian, log2FC1_O2Y = origcandlog, p1 = origcandp, p1.Ogr = origcandp.Ogr, p1.Ygr = origcandp.Ygr, grGrp1 = ifelse(origcandp.Ogr < origcandp.Ygr, "Old", "Young"), log2FC2_O2Y = origaginglog, p2 = origagingp, p2.Ogr = origagingp.Ogr, p2.Ygr = origagingp.Ygr, grGrp2 = ifelse(origagingp.Ogr < origagingp.Ygr, "Old", "Young"), cell_n = n, cell_n.o = n.o, cell_n.y = n.y, stringsAsFactors = F)
			stat <- rbind(stat, stat1)
			gpn <- gpn + 1
		}
	}
	if (gpn <= 1000 & gpn > 0) {
		if (genes1[1] == genes[1]) {
			write.table(stat, file = paste0(save.path, "stat/", name, ".nnnnn.txt"), quote = F, sep = "\t", row.names = F, col.names = T)
			write.table(commonCellP, file = paste0(save.path, "stat/commonCells_P/", name, ".nnnnn.txt"), quote = F, sep = "\t", row.names = F, col.names = T)
		} else {
			write.table(stat, file = paste0(save.path, "stat/", name, ".nnnnn.txt"), quote = F, sep = "\t", row.names = F, col.names = F)
			write.table(commonCellP, file = paste0(save.path, "stat/commonCells_P/", name, ".nnnnn.txt"), quote = F, sep = "\t", row.names = F, col.names = F)
		}
	} else {
		write.table(stat, file = paste0(save.path, "stat/", name, ".nnnnn.txt"), quote = F, sep = "\t", row.names = F, col.names = F, append = T)
		write.table(commonCellP, file = paste0(save.path, "stat/commonCells_P/", name, ".nnnnn.txt"), quote = F, sep = "\t", row.names = F, col.names = F, append = T)
	}
	print("===================")
}
 
# geneNum$gene_pair <- (geneNum$gene_num ^ 2 - geneNum$gene_num)
# write.table(geneNum, file = paste0(save.path, "tissue-gene_number.txt"), quote = F, sep = "\t", row.names = F, col.names = T)


print(Sys.time())




