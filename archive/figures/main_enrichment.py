"""enrichment analysis
- plot
- network

"""
import itertools
import math
import json
import os
import re
import time

import pandas as pd
import matplotlib.pyplot as plt

from utils import log, common
import config_
from visualize import clustermap, enrichment
from goatools.godag.go_tasks import get_go2parents_isa
from goatools.gosubdag.gosubdag import GoSubDag
from goatools.base import get_godag

logger = log.logger()


# def enrichr_clustermap(df,
#                        result_cutoff_: float,
#                        divide_by_organType_: str,
#                        enr_by_: str | list,
#                        gene_library_: str,
#                        save_enr_df: str,
#                        **kwargs):
#     """
#     Draw clustermap of enrichment results according to `Adjusted P-value`, `Combined Score` or its combination.
#
#     Parameters
#     ----------
#     df:
#         pd.DataFrame, long table['gene','group','tissue','cellType']
#     result_cutoff_:
#         float, cutoff threshold
#     divide_by_organType_:
#         str, tissue or cellType
#     enr_by:
#         str or list. `Adjusted P-value`, `Combined Score`, `[`Adjusted P-value`, `Combined Score`].
#         if list were provided, pls provide `combine_score_top`, int argument.
#     outdir_:
#         str, save folder path
#     gene_library_:
#         str, enrichment analysis library
#     **kwargs:
#         `combine_score_top`, int, pick top X terms decsending by combine score, setting this when enr_by are provided as list.
#
#     """
#     # draw enrichmentTerm-tissue clustermap.
#     combine_score_top = kwargs.get("combine_score_top", None)
#
#     result_table = enrichment.enr_by_organType_clus(df,
#                                                     divide_by_organType=divide_by_organType_,
#                                                     enr_by=enr_by_,
#                                                     p_result_cutoff=result_cutoff_,
#                                                     combine_score_top=combine_score_top,
#                                                     gene_library=gene_library_,
#                                                     data_level=data_level,
#                                                     save_df_dir=None)
#     # 为了画图，需要进行 -log10转换
#     result_table[enr_by_] = result_table[enr_by_].apply(lambda x: -math.log(x, 10))
#     # transform to Term-Organ values=enr_by pivot table for clustering
#     Term_df = pd.pivot_table(result_table, values=enr_by_, index="Term", columns="Organ", fill_value=0)
#     # print("term_df shape", Term_df.shape)
#
#     common.save_csv(Term_df,
#                     f"{outdir_enr}/{divide_by_organType_}_corr{corr}_coverage{coverage}_term_df_{gene_library_}.csv")
#     # print("before save", Term_df.head())
#     Term_df = common.read_csv(
#         f"{outdir_enr}/{divide_by_organType_}_corr{corr}_coverage{coverage}_term_df_{gene_library_}.csv")
#     print("read term df", Term_df.head())
#     g = clustermap.clustermap(Term_df,
#                               scale_axis=None,
#                               row_clusters=True,
#                               col_clusters=True,
#                               row_color=False,
#                               col_color=False,
#                               save_title=save_enrichr_graph,
#                               cbar_kws_label=f"-log10{enr_by_}",
#                               is_abbr_id=False,
#                               study_flag=False,
#                               group_flag=False,
#                               tissue_flag=False,
#                               cellType_flag=False,
#                               data_level=data_level,
#                               vmax=5,
#                               vmin=-5,
#                               vcenter=0,
#                               linewidths=0.01,
#                               xticklabels=8,
#                               yticklabels=6,
#                               title=f"{gene_library_}")
#     return g


# def enrichr_multi_plot(plot_cutoff_: float, divide_by_organType_: str, enr_by: str, ):
#     """enrichment analysis, draw enrichment plot graph for multi gene libraries
#     Parameters
#     ----------
#     plot_cutoff_:
#         float, the threshold for ploting, only used when ploting content is `Adjusted P-value`,`P-value`
#
#     """
#
#     # draw enrichment plot
#
#     enrichment.enr_by_organType(pivot_df,
#                                 divide_by_organType=divide_by_organType_,
#                                 data_level=data_level,
#                                 enr_by=enr_by,
#                                 plot_cut_off=plot_cutoff_,
#                                 save_df_dir=None,
#                                 save_plot_title=save_enr_multiplot)

def enrichment_single_run(gene_library, **kwargs):
    """
    enr_by: str or list. `Adjusted P-value`, `Combined Score`, `[`Adjusted P-value`, `Combined Score`].
    """
    if isinstance(enr_by, str):
        enr_by_ = enr_by
        combine_score_top = None
        # save_enrichr_graph = f"{outdir_enr}/{db}_{greater}Greater_log10p{log10p_threshold}_FC{FC}_{enr_by_}{
        # result_cutoff}_clus_{gene_library}.pdf"
    elif isinstance(enr_by, list):
        enr_by_ = enr_by[0]
        combine_score_top = 10
        # save_enrichr_graph = (
        #     f"{outdir_enr}/{db}_{greater}Greater_log10p{log10p_threshold}_FC{FC}_{enr_by[0]}{result_cutoff}"
        #     f"&{enr_by[1]}{combine_score_top}_clus_{gene_library}.pdf")
    else:
        raise KeyError("`enr_by` argument type error")

    if not common.file_is_exist(save_enr_df):
        result_table = enrichment.enrichr_clustermap(all_df, result_cutoff, divide_by_organType, enr_by_,
                                                     gene_library,
                                                     data_level=data_level,
                                                     combine_score_top=combine_score_top)

        # 为了画图，需要进行 -log10转换
        result_table[enr_by_] = result_table[enr_by_].apply(lambda x: -math.log(x, 10))
        result_table = result_table.sort_values(by="Combined Score", ascending=False)
        # result_table.loc[:, "GO"] = result_table["Term"].apply(lambda x: re.search(r'GO:\d+', x).group(0))
        # result_table.loc[:, "GO_parent"] = result_table["GO"].apply(go_parent_entry)  # contain None

        # result_table = add_increment_if_duplicate(result_table, "GO_parent", "Term")
        # transform to Term-Organ values=enr_by pivot table for clustering
        # Term_df = pd.pivot_table(result_table, values=enr_by_, index="GO_parent", columns="Organ", fill_value=0)
        Term_df = pd.pivot_table(result_table, values=enr_by_, index="Term", columns="Organ", fill_value=0)

        common.save_csv(result_table, save_result_table)
        common.save_csv(Term_df, save_enr_df, _index=True)
    else:
        # Term_df = common.read_csv(save_enr_df).set_index("GO_parent")
        Term_df = common.read_csv(save_enr_df).set_index("Term")


    g = clustermap.clustermap(Term_df,
                              scale_axis=None,
                              row_clusters=True,
                              col_clusters=True,
                              row_color=kwargs.get('row_color', False),
                              col_color=kwargs.get('col_color', False),
                              cbar_kws_label=f"-log10{enr_by_}",
                              is_abbr_id=False,
                              study_flag=False,
                              group_flag=False,
                              tissue_flag=False,
                              cellType_flag=False,
                              data_level=data_level,
                              vmax=4,
                              vmin=0,
                              vcenter=2.0,
                              linewidths=0.01,
                              xticklabels=8,
                              yticklabels=kwargs.get('yticklabels', 6),
                              figsize=kwargs.get('figsize', (15, 20)),
                              title=f"{gene_library}",
                              cmap_="Oranges",
                              save_path=save_clustermap)
    return g, Term_df


def go_parent_entry(goid: str):
    """
    Find the parent GO term of the given GO term.
    goid: str, GO term id. Example: GO:0061809
    return: str, parent GO term name.

    """
    obo_path = "./01datasource/go-basic.obo"
    godag = get_godag(obo_path, optional_attrs='relationship')
    # Create a subset of the GO DAG which contains:
    #   * The selected GO term and
    #   * All the GO terms above it
    gosubdag = GoSubDag(goid, godag, relationships=True, prt=False)
    go2parents = get_go2parents_isa(gosubdag.go2obj)
    prtfmt = '{NS} {GO} D{depth:02} {GO_name} d{dcnt}'
    dnct_list = []
    goid_parent_list = []
    # print is_a relationship method1
    try:
        for goid_parent in go2parents[goid]:
            info_ = gosubdag.go2nt[goid_parent]
            dnct_list.append(info_.dcnt)
            goid_parent_list.append(info_.GO_name)
            # print("goid_parent:", goid_parent)
            # print(prtfmt.format(**gosubdag.go2nt[goid_parent]._asdict()))
    except KeyError as e:
        logger.debug(e)
        return None
    idx = dnct_list.index(min(dnct_list))
    return goid_parent_list[idx]


def add_increment_if_duplicate(df, parent_column, term_column):
    """
    Add increment number to the duplicate GO_parent values if associated with different GO_term.
    If the same GO_term maps to the same GO_parent, do not increment.

    parent_column: str, column containing GO_parent values.
    term_column: str, column containing GO_term values.
    return: pd.DataFrame, like 'ROS metabolism(1)', 'ROS metabolism(2)'.
    """

    # 记录已见过的 (GO_parent, GO_term) 组合以及父项计数
    seen_go_term_parent = set()
    parent_count = {}

    new_column_values = []

    for go_parent, go_term in zip(df[parent_column], df[term_column]):
        if go_parent is None:
            go_parent = go_term
        if (go_parent, go_term) in seen_go_term_parent:
            # 如果 (GO_parent, GO_term) 已经存在，保持原 GO_parent
            new_value = go_parent
        else:
            # 记录新的组合
            seen_go_term_parent.add((go_parent, go_term))

            # 如果父项已经出现过，但与不同的子项关联，递增编号
            if go_parent in parent_count:
                parent_count[go_parent] += 1
                new_value = f"{go_parent}({parent_count[go_parent]})"
            else:
                parent_count[go_parent] = 0
                new_value = go_parent  # 第一次出现不加编号

        new_column_values.append(new_value)

    # 更新列
    df[parent_column] = new_column_values
    return df


if __name__ == "__main__":

    db = config_.db
    greater = config_.greater
    log10p_threshold = config_.log10p_threshold
    FC = config_.FC
    data_level = config_.data_level
    divide_by_organType_list = config_.divide_by_organType_list
    gene_library_list = config_.gene_library_list
    enr_by_list = config_.enr_by_list
    gene_library_ = config_.gene_library
    divide_by_organType = config_.divide_by_organType
    enr_by = config_.enr_by
    corr_tendency = config_.corr_tendency
    corr = config_.corr
    coverage = config_.coverage
    corr_list = config_.corr_list
    coverage_list = config_.coverage_list
    remove_non_coding_genes = config_.remove_non_coding_genes
    result_cutoff = config_.result_cutoff
    plot_cut_off = config_.plot_cut_off
    outdir_enr = config_.outdir_enr

    # enrichr_multi_plot(plot_cut_off, divide_by_organType, enr_by, )

    # run single enrichment
    basepath = config_.BasePath(divide_by_organType, corr_tendency, 0.7, 0.8, remove_non_coding_genes)
    all_df_save_path = basepath.marker_and_related  # markers & marker-related genes
    save_enr_multiplot = basepath.save_enr_multiplot
    if common.file_is_exist(all_df_save_path):
        all_df = common.read_csv(all_df_save_path).rename(columns={"marker_and_related": "gene"})
    else:
        raise FileNotFoundError("marker+marker correlation gene dataframe not found.")
    basepath.dynamic_parameter(gene_library_, distance=None)
    save_enr_df = os.path.join(outdir_enr,
                               basepath.save_enr_df)  # col-> organism, row-> genes, value->adjusted p-value
    print("save enr df:",save_enr_df)
    save_result_table = os.path.join(outdir_enr, basepath.save_result_table)
    save_clustermap = os.path.join(outdir_enr, basepath.save_clustermap)
    enrichment_single_run(gene_library_, yticklabels=1, figsize=(20, 45))
    # enrichment_single_run(gene_library_, enr_by=["Adjusted P-value", "Combined Score"])

    # run multiple enrichment
    # for corr in corr_list:
    #     for coverage in coverage_list:
    #         basepath = config_.BasePath(divide_by_organType, corr_tendency, corr, coverage, remove_non_coding_genes)
    #         all_df_save_path = basepath.marker_and_related  # markers & marker-related genes
    #         save_enr_multiplot = basepath.save_enr_multiplot
    #
    #         if common.file_is_exist(all_df_save_path):
    #             all_df = common.read_csv(all_df_save_path).rename(columns={"marker_and_related": "gene"})
    #         else:
    #             raise FileNotFoundError("marker+marker correlation gene dataframe not found.")
    #
    #         for gene_library in gene_library_list:
    #             basepath.dynamic_parameter(gene_library, distance=None)
    #             save_enr_df = os.path.join(outdir_enr,
    #                                        basepath.save_enr_df)  # col-> organism, row-> genes, value->adjusted p-value
    #             save_result_table = os.path.join(outdir_enr, basepath.save_result_table)
    #             save_clustermap = os.path.join(outdir_enr, basepath.save_clustermap)
    #             if gene_library == "GO_Biological_Process_2023":
    #                 enrichment_single_run(gene_library, yticklabels=1, figsize=(20, 45))
    #             else:
    #                 enrichment_single_run(gene_library)
    #             time.sleep(30)

    # run single enrichment for multiple correlation
    # for corr in corr_list:
    #     for coverage in coverage_list:
    #         basepath = config_.BasePath(divide_by_organType, corr_tendency, corr, coverage, remove_non_coding_genes)
    #         all_df_save_path = basepath.marker_and_related  # markers & marker-related genes
    #         save_enr_multiplot = basepath.save_enr_multiplot
    #
    #         if common.file_is_exist(all_df_save_path):
    #             all_df = common.read_csv(all_df_save_path).rename(columns={"marker_and_related": "gene"})
    #         else:
    #             raise FileNotFoundError("marker+marker correlation gene dataframe not found.")
    #
    #         basepath.dynamic_parameter(gene_library_, distance=None)
    #         save_enr_df = os.path.join(outdir_enr,
    #                                    basepath.save_enr_df)  # col-> organism, row-> genes, value->adjusted p-value
    #         save_result_table = os.path.join(outdir_enr, basepath.save_result_table)
    #         save_clustermap = os.path.join(outdir_enr, basepath.save_clustermap)
    #         if gene_library_ == "GO_Biological_Process_2023":
    #             enrichment_single_run(gene_library_, yticklabels=1, figsize=(20, 45))
    #         else:
    #             enrichment_single_run(gene_library_)
    #         time.sleep(30)
