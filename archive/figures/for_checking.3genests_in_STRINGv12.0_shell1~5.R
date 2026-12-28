save.path <- "work/output/summary.paperGraphs/Fig.senmayo-cellage-genage_enrichment/output.STRING-db_v12.0/"

geneset.path <- "work/data/papers/others/SenMayo/我给liuyuting的，她用来做了marker filtering（没做synonyms）/"
genesets <- sapply(strsplit(dir(geneset.path), "_|[1-9]"), `[`, 1) # cellage, genage, SenMayo

string.path <- "work/resources/STRING/v12.0/"




for (string.file in dir(string.path, pattern = "^human_unique_scoreGE")) {
	score.cutoff <- gsub("[A-z]|[.]", "", string.file)
	string <- read.table(paste0(string.path, string.file), header = T, sep = "\t", stringsAsFactors = F, comment.char = "")

	for (shell in 1 : 5) {
		print(c(score.cutoff, shell))
		edges <- data.frame(Source = string$protein1, Target = string$protein2, Source_cellage = NA, Target_cellage = NA, Source_genage = NA, Target_genage = NA, Source_SenMayo = NA, Target_SenMayo = NA, stringsAsFactors = F)
		nodes <- data.frame(Id = unique(unlist(string[, c("protein1", "protein2")])), Label = NA, cellage = NA, genage = NA, SenMayo =  NA, stringsAsFactors = F)
		for (geneset.file in dir(geneset.path)) { # cellage, genage, SenMayo
			geneset <- strsplit(geneset.file, "_|[1-9]")[[1]][1]
			geneset.genes <- readLines(paste0(geneset.path, geneset.file))
	
			# 1st shell
			genepairs <- unique(rbind(string[string$protein1 %in% geneset.genes, ], string[string$protein2 %in% geneset.genes, ]))
			geneset.genes.instring <- unique(c(genepairs[genepairs$protein1 %in% geneset.genes, "protein1"], genepairs[genepairs$protein2 %in% geneset.genes, "protein2"]))

			nodes[nodes$Id %in% geneset.genes.instring, geneset] <- 0
			edges[, c(paste0("Source_", geneset), paste0("Target_", geneset))] <- data.frame(t(apply(edges, MARGIN = 1, function(r) { 
				if (r[1] %in% geneset.genes.instring & r[2] %in% geneset.genes.instring) { 
					return(c(0, 0))
				} else if (r[1] %in% geneset.genes.instring & (! r[2] %in% geneset.genes.instring)) { 
					return(c(0, 1))
				} else if ((! r[1] %in% geneset.genes.instring) & r[2] %in% geneset.genes.instring) { 
					return(c(1, 0))
				} else {
					return(c(NA, NA))
				}
			})))
			nodes.inLastShell <- unique(c(genepairs$protein1, genepairs$protein2))
			nodes[nodes$Id %in% nodes.inLastShell & is.na(nodes[, geneset]), geneset] <- shell
			
			if (shell > 1) {
				# 2~N shells
				for (s in 2 : shell) { # ！！！
					nodes.inLastShell <- unique(c(genepairs$protein1, genepairs$protein2))
					nodes1 <- nodes
					nodes1[nodes1$Id %in% nodes.inLastShell & is.na(nodes1[, geneset]), geneset] <- s - 1
					
					edges[edges$Source %in% nodes.inLastShell & is.na(edges[, paste0("Source_", geneset)]), paste0("Source_", geneset)] <- s - 1
					edges[edges$Target %in% nodes.inLastShell & is.na(edges[, paste0("Target_", geneset)]), paste0("Target_", geneset)] <- s - 1

					genepairs <- unique(rbind(string[string$protein1 %in% nodes.inLastShell, ], string[string$protein2 %in% nodes.inLastShell, ]))
				}
			
				nodes.inLastShell <- unique(c(genepairs$protein1, genepairs$protein2))
				nodes[nodes$Id %in% nodes.inLastShell & is.na(nodes[, geneset]), geneset] <- shell

				edges[edges$Source %in% nodes.inLastShell & is.na(edges[, paste0("Source_", geneset)]), paste0("Source_", geneset)] <- s
				edges[edges$Target %in% nodes.inLastShell & is.na(edges[, paste0("Target_", geneset)]), paste0("Target_", geneset)] <- s
			}
		}
		nodes[rowSums(nodes[, 3 : 5] == 0, na.rm = T) > 0, "Label"] <- nodes[rowSums(nodes[, 3 : 5] == 0, na.rm = T) > 0, "Id"]

		edges1 <- edges[rowSums(!is.na(edges[, 3 : 4])) == 2 | rowSums(!is.na(edges[, 5 : 6])) == 2 | rowSums(!is.na(edges[, 7 : 8])) == 2, ]
		edges1$Source_group <- apply(edges1[, grep("Source_", colnames(edges1))[1 : 3]], MARGIN = 1, function(r) { paste0(genesets[!is.na(r)], collapse = " & ") })
		edges1$Target_group <- apply(edges1[, grep("Target_", colnames(edges1))[1 : 3]], MARGIN = 1, function(r) { paste0(genesets[!is.na(r)], collapse = " & ") })

		nodes1 <- nodes[rowSums(!is.na(nodes[, 3 : 5])) > 0, ]
		nodes1$group <- apply(nodes1[, 3 : 5], MARGIN = 1, function(r) { paste0(genesets[!is.na(r)], collapse = " & ") })
		
		# table(unique(rbind(data.frame(gene = edges$Source, shell = edges$Source_SenMayo), data.frame(gene = edges$Target, shell = edges$Target_SenMayo)))$shell) == table(nodes1$SenMayo) # for checking
		
		nodes1[is.na(nodes1$Label), "Label"] <- ""
		nodes1[is.na(nodes1)] <- -1
		edges1[is.na(edges1)] <- -1

		write.csv(edges1, paste0(save.path, "string.ge", score.cutoff, "_step", shell, ".edges.csv"), row.names = F)
		write.csv(nodes1, paste0(save.path, "string.ge", score.cutoff, "_step", shell, ".nodes.csv"), row.names = F)
	}
}

