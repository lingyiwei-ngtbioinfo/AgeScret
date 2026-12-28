Info<-function(){
  "figure 4C & 4D"
  "(A).draw GO enrichment term cluter heatmap; (B).draw top 10 GO term barplot"

}

library('dplyr')
library('ggplot2')
library('tidyr')
library('patchwork')
library('grid')
library('readxl')
library('glue')
library('reshape2')
library('ComplexHeatmap')
library('circlize')
library('stringr')
library('RColorBrewer')
library('viridis')

generate_category <- function(go_list){
  # Define categories and keywords
  # categories <- list(
  #   "RNA Transcription Regulation" = c("transcription", "RNA polymerase", "gene expression", "transcription factor"),
  #   "RNA and DNA Metabolism" = c("DNA replication", "DNA repair", "RNA processing", "DNA metabolic", "RNA metabolic"),
  #   "Intracellular Transport" = c("transport", "vesicle", "endocytosis", "exocytosis", "Golgi", "intracellular"),
  #   "Signaling Transduction Pathways" = c("signaling", "kinase", "MAPK", "receptor", "cascade", "pathway"),
  #   "Ubiquitin Cycle" = c("ubiquitin", "proteasome", "protein degradation", "protein catabolic process")
  # )
  categories <- list(
    "DNA Repair and Replication" = c("dna repair", "dna replication", "double-strand break", "dna recombination"),
    "Signal Transduction" = c("signal transduction", "mapk", "wnt", "cellular response"),
    "Cell Cycle and Division" = c("cell cycle", "cell division", "mitotic", "proliferation"),
    "Metabolism" = c("metabolic process", "metabolism", "biosynthetic", "catabolic", "lipid", "carbohydrate", "amino acid"),
    "Protein Modification and Degradation" = c("ubiquitination", "phosphorylation", "protein modification", "proteasome", "post-translational"),
    "Immune Response" = c("immune response", "inflammatory", "defense response"),
    "Development and Differentiation" = c("development", "differentiation", "morphogenesis"),
    "Transport" = c("transport", "vesicle", "ion transport", "intracellular transport"),
    "Apoptosis and Cell Death" = c("apoptotic", "apoptosis", "necrosis", "programmed cell death", "cell death"),
    "Transcription and Translation" = c("transcription", "translation", "rna processing", "gene expression"),
    "Cytoskeleton and Cell Motility" = c("cytoskeleton", "cell motility", "actin", "microtubule"),
    "Response to Stress" = c("stress", "oxidative stress", "heat", "dna damage"),
    "Neuronal Function and Neurogenesis" = c("neuron", "synaptic", "neurogenesis", "axon"),
    "Organelle Organization" = c("organelle", "mitochondrion", "golgi", "endoplasmic reticulum"),
    "Cell Communication" = c("cell-cell", "junction", "signaling"),
    "Disease" = c("disease", "cancer", "tumor", "infection", "virus", "bacteria")
  )

  term_category <- rep("Uncategorized", length(go_list))

  for (i in seq_along(go_list)) {
    for (category in names(categories)) {
      if (any(str_detect(tolower(go_list[i]), tolower(categories[[category]])))) {
        term_category[i] <- category
        break  # Assign first matching category
      }
    }
  }

  return(data.frame(GO_Term = go_list, Category = term_category))
}

draw_heatmap <- function(go_biology_file_sign, organ_level, categorized_data, category_colors){
  go_biology_mtx <- dcast(go_biology_file_sign, Term ~ Organ, value.var = "Adjusted.P.value")
  rownames(go_biology_mtx) <- go_biology_mtx$Term
  go_biology_mtx <- as.matrix(go_biology_mtx[, -1])  # 移除 Term 列
  # 处理 NA 值
  go_biology_mtx[is.na(go_biology_mtx)] <- 0

  # 使用层次聚类来创建 clusters gap
  num_clusters <- 4
  row_dend <- hclust(dist(go_biology_mtx), method = "ward.D2")
  column_dend <- hclust(dist(t(go_biology_mtx)), method = "ward.D2")
  # 通过 `cutree` 进行行/列分类
  col_clusters <- cutree(column_dend, k = num_clusters)
  row_category <- categorized_data$Category[match(rownames(go_biology_mtx), categorized_data$GO_Term)]
  # gene color annotation
  row_anno <- HeatmapAnnotation(
    Category = row_category,
    col = list(Category = category_colors),
    show_legend = TRUE,
    which = "row"
  )
  # 颜色映射
  col_fun <- colorRamp2(c(0, 10), c("darkgrey", "yellow"))

  ht <- Heatmap(go_biology_mtx,
                name = glue("{organ_level}_GO_Biological_Process2023"),
                col = col_fun,
                width = unit(10, "cm"),
                height = unit(18, "cm"),
                cluster_rows = TRUE,
                cluster_columns = TRUE,
                # row_split = row_clusters,  # 根据 row_clusters 进行行分组
                column_split = col_clusters,  # 根据 col_clusters 进行列分组
                # column_labels = col_labels,  # 仅显示 focus marker
                show_column_names = TRUE,
                show_row_names = FALSE,
                row_names_gp = gpar(fontsize = 10),
                # column_names_gp = gpar(fontsize = 8, rot = 45),  # 旋转基因名以防止重叠
                clustering_distance_rows = "euclidean",
                clustering_method_rows = "ward.D2",
                clustering_distance_columns = "euclidean",
                clustering_method_columns = "ward.D2",
                column_title = organ_level,
                row_title = 'GO Biological Process 2023',
                right_annotation = row_anno,
                heatmap_legend_param = list(title = "-log10(Adjusted P-value)",
                                            title_position = "lefttop-rot")
  )
  output_file <- glue("./03figure/all_{organ_level}_GO_Biological_Process_heatmap.pdf")
  pdf(output_file, width = 10, height = 12)  # 设置PDF尺寸（单位：英寸）
  draw(ht)  # 绘制热图
  dev.off()  # 关闭设备，保存文件
}

draw_barplot <- function(go_biology_file_top, organ, category_data, category_colors){
  go_biology_file_top <- go_biology_file_top %>%
    mutate(category = category_data$Category[match(go_biology_file_top$Term, category_data$GO_Term)])

  p <- ggplot(go_biology_file_top, aes(x = reorder(Term, Adjusted.P.value), # 重新排序
                                       y = Adjusted.P.value, fill=category)) +
    geom_col() +  # geom_bar(stat="identity") 的简化写法
    scale_fill_manual(values = category_colors) +
    coord_flip()+
    labs(x="GO Term", y="-log10(Adjusted P-value)") +
    ggtitle(glue("{organ}")) +
    theme(
    plot.title = element_text(color="black", size=12, face="bold"))
    # facet_wrap(~Organ, scales = "free_y")
  return(p)
}

draw_top10_term_barplot <- function(go_biology_file_sign, organ_level, categorized_data, category_colors){
  # draw_top10_barplot
  go_biology_file_top <- go_biology_file_sign %>%
    group_by(Organ) %>%
    arrange(desc(`Adjusted.P.value`)) %>%
    slice_head(n = 10) %>% ungroup()

  organs <- unique(go_biology_file_top$Organ)
  plot_list <- list()
  for (i in seq_along(organs)){
    organ <- organs[i]
    go_biology_file_top_organ <- go_biology_file_top %>%
      filter(Organ == organs[i])
    p<-draw_barplot(go_biology_file_top_organ, organ, categorized_data, category_colors)
    plot_list[[i]] <- p
  }

  for (i in seq(1, length(plot_list), by = 6)) {
    # 截取当前这一行的 3 个图（注意越界问题，可加判断）
    subset_plots <- plot_list[i:min(i+5, length(plot_list))]
    final_plot <- wrap_plots(plotlist = subset_plots, ncol = 2)
    output_file <- glue("./03figure/top10_GO_Biological_Process_barplot_{organ_level}{i}.pdf")
    pdf(output_file, width = 18, height =10)  # 打开pdf
    print(final_plot)
    dev.off()  # 关闭设备，保存文件
  }

}
# GO enrichment results
#--------------------------------------------


path<-"./02result/ageGrp_byMedian/tissue-cellType_level/"
organ_level_tissue <- "tissue"
go_biology_file_tissue <- read.csv(glue("{path}20241010_tissueTypeCellLevel_GPNMB_noscale/enrichment/0markers&markers-related_corrtendency_positive/scrna_mc_oldGreater_tissuelevel_corrpositive0.7_coverage0.8_Adjusted P-value_result_table_GO_Biological_Process_2023_RNCGTrue.csv"),
                            stringsAsFactors = FALSE) %>%
                  filter(`Adjusted.P.value` > -log(0.05, base = 10)) # Adjusted.P.value transformed by -log10 already
organ_level_cell <- "cell type"
go_biology_file_cell <- read.csv(glue("{path}20241010_cellTypeCellLevel_GPNMB_noscale/enrichment/scrna_mc_oldGreater_cellTypelevel_corrpositive0.7_coverage0.8_Adjusted P-value_result_table_GO_Biological_Process_2023_RNCGTrue.csv"),
                            stringsAsFactors = FALSE) %>%
                  filter(`Adjusted.P.value` > -log(0.05, base = 10)) # Adjusted.P.value transformed by -log10 already

Term_list <- unique(c(go_biology_file_tissue$Term, go_biology_file_cell$Term))
categorized_data <- generate_category(Term_list)
unique_categories <- unique(categorized_data$Category)
unique_categories <- unique_categories[order(unlist(unique_categories))]  # sort categories

# Extract unique categories and assign colors
set.seed(12)
set3_modified <- brewer.pal(12, "Set3")
# 找到灰色所在位置（第9个）并替换为想要的颜色，比如 "#AAAAFF"
set3_modified[9] <- "#F05E1C"

dark2_modified <- brewer.pal(8, "Dark2")
# 找到灰色所在位置（第8个）并替换为想要的颜色，比如 "#BB44CC"
dark2_modified[8] <- "#2EA9DF"
my_palette <- c(set3_modified, dark2_modified)

category_colors <- structure(sample(my_palette, length(unique_categories)), names=unique_categories)
category_colors["Uncategorized"] <- "grey"  # 保留未分类的颜色

draw_heatmap(go_biology_file_tissue, organ_level_tissue, categorized_data, category_colors)
draw_heatmap(go_biology_file_cell, organ_level_cell, categorized_data, category_colors)

draw_top10_term_barplot(go_biology_file_tissue, organ_level_tissue, categorized_data, category_colors)
draw_top10_term_barplot(go_biology_file_cell, organ_level_cell, categorized_data, category_colors)