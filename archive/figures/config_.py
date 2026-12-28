import numpy as np
import pandas as pd
import math

from matplotlib import cm, pyplot as plt

# parameter
db = "scrna_mc"  # ["scrna_mt","scrna_4060t","scrna_4060c"]
greater = "old"  # ["young","both"]
reshape_by = "log2FC"  # ["log2FC","log10p"]
log10p_threshold = 3
FC = 1
log2FC_threshold = math.log(FC, 2)
plot_cut_off = 0.05
result_cutoff = 0.05
corr_tendency = "positive"
corr = 0.7

coverage = 0.8

# corr_list = [0.99, 0.98, 0.95, 0.9, 0.8, 0.7]
corr_list = [0.7, 0.8]
coverage_list = [0.6]
# coverage_list = [0.8, 0.5, 0.6, 0.7, ]
distance = 50  # cluster divided distance,  180-> 3 cluster  150-> 4 cluster 120->5 cluster
# n_clusters = 3
vip_scores_threshold = 1.65

if db.endswith('c'):
    data_level = "cell"
elif db.endswith('t'):
    data_level = 'tissue'
else:
    raise ValueError("define data level pls")

divide_by_organType_list = ['tissue', 'cellType']
gene_library_list = ["GO_Biological_Process_2023", "GO_Molecular_Function_2023", 'GO_Cellular_Component_2023',
                     'KEGG_2021_Human']
enr_by_list = ["Adjusted P-value", "Combined Score", ["Adjusted P-value", "Combined Score"]]
dataLevel_dir = "02result/ageGrp_byMedian/tissue-cellType_level"
out_dir = {
    'cellType': {
        "enr": f"{dataLevel_dir}/20241010_cellTypeCellLevel_GPNMB_noscale/enrichment/",
        "Combined Score": f"{dataLevel_dir}/20241010_cellTypeCellLevel_GPNMB_noscale/enrichment/combine_score/",
        "Adjusted P-value": f"{dataLevel_dir}/20241010_cellTypeCellLevel_GPNMB_noscale/enrichment/adjusted_pvalue/",
        "jaccard_clus": f"{dataLevel_dir}/20241010_cellTypeCellLevel_GPNMB_noscale/geneset_cluster/",
        "pesudotime_network": f"{dataLevel_dir}/20241010_cellTypeCellLevel_GPNMB_noscale/pesudotime_network/",
    },
    'tissue': {
        "enr": f"{dataLevel_dir}/20241010_tissueTypeCellLevel_GPNMB_noscale/enrichment/",
        "Combined Score": f"{dataLevel_dir}/20241010_tissueTypeCellLevel_GPNMB_noscale/enrichment/combine_score/",
        "Adjusted P-value": f"{dataLevel_dir}/20241010_tissueTypeCellLevel_GPNMB_noscale/enrichment/adjusted_pvalue/",
        "jaccard_clus": f"{dataLevel_dir}/20241010_tissueTypeCellLevel_GPNMB_noscale/geneset_cluster/",
        "pesudotime_network": f"{dataLevel_dir}/20241010_tissueTypeCellLevel_GPNMB_noscale/pesudotime_network/", }
}

# adjustable enrichment parameters
gene_library = gene_library_list[0]
divide_by_organType = divide_by_organType_list[1]
outdir_enr = out_dir[divide_by_organType]['enr']
enr_by = enr_by_list[0]
remove_non_coding_genes = True  # remove non-coding genes except 5 exceptions

gene_library_n_clusters = {"both": {"GO_Biological_Process_2023": 3,
                                    "GO_Molecular_Function_2023": 4,
                                    'GO_Cellular_Component_2023': 3,
                                    'KEGG_2021_Human': 3},
                           "positive": {"GO_Biological_Process_2023": 3,
                                        "GO_Molecular_Function_2023": 4,
                                        'GO_Cellular_Component_2023': 3,
                                        'KEGG_2021_Human': 4}}

gene_library_vip_scores = {"both": {"GO_Biological_Process_2023": 1.65,
                                    "GO_Molecular_Function_2023": 1.3,
                                    'GO_Cellular_Component_2023': 1.2,
                                    'KEGG_2021_Human': 1.2},
                           "positive": {"GO_Biological_Process_2023": 1.65,
                                        "GO_Molecular_Function_2023": 1.3,
                                        'GO_Cellular_Component_2023': 1.2,
                                        'KEGG_2021_Human': 1.2}}


class BasePath:
    def __init__(self, divide_by_organType: str, corr_tendency: str, corr: float, coverage: float,
                 remove_non_coding_genes: bool, pearsonCor_threshold: float = None, ):
        if pearsonCor_threshold is None:
            pearsonCor_threshold = corr
        self.divide_by_organType = divide_by_organType
        self.corr_tendencty = corr_tendency
        self.corr = corr
        self.coverage = coverage
        self.pearsonCor_mc_parquet_path = "01datasource/pearsonCor/ageGrp_byMedian/tissue-cellType_level/"
        self.corr_parquet_path = f"{self.pearsonCor_mc_parquet_path}mc_pearsonCor{corr_tendency}_threshold{corr}.parquet"
        self.corr_parquet_path_temp = f"{self.pearsonCor_mc_parquet_path}mc_pearsonCor{corr_tendency}_threshold{corr}_temp.parquet"
        self.remove_non_coding_genes = remove_non_coding_genes
        self.base_title = f"{db}_{greater}Greater_{divide_by_organType}level"
        self.base_title2 = f"corr{corr_tendency}{corr}_coverage{coverage}"
        self.organType_count_cluster_title = f"{self.base_title}_{self.base_title2}_organCount_clustermap_markerWithcorr_RNCG{self.remove_non_coding_genes}.pdf"
        self.jaccard_index_title = f"{self.base_title}_{self.base_title2}_jaccard_clustermatrix_markerWithcorr_RNCG{self.remove_non_coding_genes}.pdf"
        self.all_df_save_path = f"./{self.base_title}_{self.base_title2}_all_df_RNCG{remove_non_coding_genes}.csv"
        self.marker_and_related = f"./markerWithrelated/{self.base_title}_{self.base_title2}_marker_and_related_df_RNCG{remove_non_coding_genes}.csv"
        self.count_df_save_path = f"./markerWithrelated/{self.base_title}_count_df_RNCG{remove_non_coding_genes}.xlsx"
        self.save_enr_multiplot = f"{self.base_title}_{self.base_title2}_enrmultiplot_RNCG{remove_non_coding_genes}.pdf"  # save_enr_multiplot
        self.save_pesudotime_network = f"{self.base_title}_{self.base_title2}_pesudotime_network_over_threshold{pearsonCor_threshold}__RNCG{remove_non_coding_genes}"  # save_enr_multiplot
        self.save_corr_matrix_over_threshold = f"{self.base_title}_{self.base_title2}_corr_matrix_sub_over_threshold{pearsonCor_threshold}.csv"
        # self.dynamic_parameter(gene_library, distance)

    def dynamic_parameter(self, gene_library: str, distance: int | float | None):
        self.gene_library = gene_library
        self.distance = distance
        # enrichment path
        self.save_enr_df = f"{self.base_title}_{self.base_title2}_{enr_by}_term_df_{self.gene_library}_RNCG{self.remove_non_coding_genes}.csv"  # col-> organism, row-> genes, value->adjusted p-value
        self.save_result_table = f"{self.base_title}_{self.base_title2}_{enr_by}_result_table_{self.gene_library}_RNCG{self.remove_non_coding_genes}.csv"
        self.save_clustermap = f"{self.base_title}_{self.base_title2}_{enr_by}{plot_cut_off}_clus_{self.gene_library}_RNCG{self.remove_non_coding_genes}.pdf"
        self.save_cluster_network = f"{self.base_title}_{self.base_title2}_{enr_by}{plot_cut_off}_clus_dist{self.distance}_net_{self.gene_library}_RNCG{self.remove_non_coding_genes}.pdf"

        # plsda path
        self.plsda_plot_path = f"{self.base_title}_{self.base_title2}_{enr_by}{plot_cut_off}_plsdaplot_{self.gene_library}_dist{self.distance}_RNCG{self.remove_non_coding_genes}.pdf"
        self.plsda_vip_df_path = f"{self.base_title}_{self.base_title2}_{enr_by}{plot_cut_off}_vipscore_df_{self.gene_library}_dist{self.distance}_RNCG{self.remove_non_coding_genes}.csv"
        self.plsda_term_clustermap_path = f"{self.base_title}_{self.base_title2}_{enr_by}{plot_cut_off}_plsda_topvip_{self.gene_library}_dist{self.distance}_RNCG{self.remove_non_coding_genes}.pdf"
        self.save_clustermap_dist = f"{self.base_title}_{self.base_title2}_{enr_by}{plot_cut_off}_clus_dist{self.distance}_{self.gene_library}_RNCG{self.remove_non_coding_genes}.pdf"  # %(enr_by_,gene_library)


# These five non coding genes were present in known aging-related gene sets,
# so treated as exceptions and will not be removed in this study
remove_non_coding_genes_exceptions = ["RPL11", "RPS14", "RPS6KB1", "MT-CO1", "RPS6KA5"]

#  known aging-related gene sets
cellage_path = "01datasource/knowngeneset/cellage3.senescenceEffect_induce.txt"
geneage_path = "01datasource/knowngeneset/genage_human.txt"
senmayo_path = "01datasource/knowngeneset/SenMayo_gene_set.human.txt"
cellageset = pd.read_csv(cellage_path, header=None, delimiter=",")
geneageset = pd.read_csv(geneage_path, header=None, delimiter=",")
senmayoset = pd.read_csv(senmayo_path, header=None, delimiter=",")
knowngeneset = pd.concat([cellageset, geneageset, senmayoset])[0].unique().tolist()
knowngeneset.append("GPNMB")  # add GPNMN marker
experimental_markers=["GPNMB", "CDKN1A"]
# # investigate if non-coding gene in aging-related geneset
# from utils import common
# knowngeneset2=pd.Series(knowngeneset, name="gene")
# non_coding_in_geneset = knowngeneset2.map(common.map_non_coding_gene)
# print(knowngeneset2[non_coding_in_geneset])

## correlation path
pearsonCor_mt = "01datasource/ageGrpGE50cells/ageGrp_byMedian/tissue_level/allGenePairs_binMeanPearsonCor_mtx_pLT0.2_1ageGrpGE50genes/"
pearsonCor_mc = "01datasource/ageGrpGE50cells/ageGrp_byMedian/tissue-cellType_level/allGenePairs_binMeanPearsonCor_mtx_pLT0.2_1ageGrpGE50genes/"
pearsonCor_4060c = "01datasource/ageGrpGE50cells/ageGrp_by40-60/tissue-cellType_level/allGenePairs_binMeanPearsonCor_mtx_pLT0.2_1ageGrpGE50genes/"

# save_path
mc_path = "02result/ageGrp_byMedian/tissue-cellType_level/"
# index
# cell level
abbr_id_celllevel = pd.read_csv("01datasource/abbr_id_cell.csv", header=0, delimiter=",")
id_to_cell_celllevel = abbr_id_celllevel.set_index("abbr_id")["cellType"].to_dict()
id_to_tissue_celllevel = abbr_id_celllevel.set_index("abbr_id")["tissue"].to_dict()
id_to_group_celllevel = abbr_id_celllevel.set_index("abbr_id")["health_group"].to_dict()
id_to_study_celllevel = abbr_id_celllevel.set_index("abbr_id")["study"].to_dict()

id_to_full_id_celllevel = abbr_id_celllevel.set_index("abbr_id")["full_id"].to_dict()
tissue_to_id_celllevel = abbr_id_celllevel.groupby('tissue')['abbr_id'].apply(list).to_dict()
study_id = pd.read_csv("01datasource/study_id.csv", header=0, delimiter=",")
group_id = pd.read_csv("01datasource/group_id.csv", header=0, delimiter=",")
tissue_id = pd.read_csv("01datasource/tissue_id.csv", header=0, delimiter=",")
cell_id = pd.read_csv("01datasource/cell_id.csv", header=0, delimiter=",")
study_id = study_id.set_index("study")["study_id"].to_dict()
group_id = group_id.set_index("health_group")["group_id"].to_dict()
tissue_colors = tissue_id.set_index("tissue")["color"].to_dict()
cell_colors = cell_id.set_index("cell")["color"].to_dict()
tissue_id = tissue_id.set_index("tissue")["tissue_id"].to_dict()
cell_id = cell_id.set_index("cell")["cell_id"].to_dict()

cmp1 = plt.get_cmap('tab20').colors
cmp2 = plt.get_cmap('Pastel1').colors
cmp = cmp1 + cmp2

# tissue level
abbr_id_tissuelevel = pd.read_csv("01datasource/abbr_id_tissue.csv", header=0, delimiter=",")
id_to_tissue_tissuelevel = abbr_id_tissuelevel.set_index("abbr_id")["tissue"].to_dict()
tissue_to_id_tissuelevel = abbr_id_tissuelevel.groupby('tissue')['abbr_id'].apply(list).to_dict()

# enrichment
gene_sets = ["GO_Biological_Process_2023",
             "GO_Molecular_Function_2023",
             "KEGG_2021_Human",
             "Elsevier_Pathway_Collection",
             "WikiPathway_2023_Human",
             "Aging_Perturbations_from_GEO_up",
             "HMDB_Metabolites",
             "Metabolomics_Workbench_Metabolites_2022"
             ]  # "Tabula_Sapiens",
gene_test_sets = ["GO_Biological_Process_2023", "KEGG_2021_Human"]

kegg_hierarchy_file_2021 = "01datasource/kegg_2021/hsa00001.json"


# kegg_hierarchy_file_2021 = "01datasource/kegg_2021/hsa00001.keg"

def id_to_dict(data_level: str, id_to_: str):
    """map abbr_id to required id at required data level

    Parameters
    ----------
    data_level:
        str, 'cell' or 'tissue', the organ level of data source,
    id_to_:
        str, 'cellType','tissue','full_id'

    """
    match data_level:
        case "cell":
            abbr_id_df = pd.read_csv("01datasource/abbr_id_cell.csv", header=0, delimiter=",")
        case "tissue":
            abbr_id_df = pd.read_csv("01datasource/abbr_id_tissue.csv", header=0, delimiter=",")
        case _:
            raise ValueError("cell or tissue")

    match id_to_:
        case "cellType":
            return abbr_id_df.set_index("abbr_id")["cellType"].to_dict()
        case "tissue":
            return abbr_id_df.set_index("abbr_id")["tissue"].to_dict()
        case "full_id":
            return abbr_id_df.set_index("abbr_id")["full_id"].to_dict()

# %%
# import pandas as pd
# from utils import DrawTool
# import matplotlib.colors as mcolors
# fig, names = DrawTool.plot_colortable(mcolors.CSS4_COLORS)
# # plt.show()
# np.random.seed(0)
# cell_colors = np.random.choice(names, 47, replace=False)
# cell_id = pd.read_csv("01datasource/cell_id.csv", header=0, delimiter=",")
# cell_id["color"] = cell_colors
# cell_id.to_csv("01datasource/cell_id.csv", sep=",", index=False)
