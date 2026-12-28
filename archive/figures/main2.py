"""
create dataframe of markers & markers-related genes which screened by log2FC, log10pvalue, correlation, coverage.
- save all_df for following analysis

"""
from typing import Tuple, Any

import pandas as pd
from pandas import DataFrame

from old import clustering
from utils import log, common
import config_

logger = log.logger()


def calc_coverage(corr_df, divide_by_organType_: str):
    """Calculate marker-related genes coverage.

    Parameters
    ----------
    corr_df: pd.DataFrame, columns ["marker", "marker_related", "pearsonCor","study", "group", "tissue", "cellType"]
    divide_by_organType_: str, divide by tissue or cellType


    Example
    -------
    Bone has 6 cell types. If gene1 is present in 3 cell types in Bone,
    then the coverage would be 3/6 = 0.5.

    return corr_df: pd.DataFrame, columns ["marker", "marker_related", "pearsonCor", "study", "group", "tissue", "cellType", "organ_count", "gene_organ_count", "coverage"]
    """
    # corr_df.columns: ["marker", "marker_related", "pearsonCor", "group", "tissue", "cellType"]

    # Define the grouping column based on the organ type
    match divide_by_organType_:
        case "tissue":
            count_by_ = "cellType"
        case "cellType":
            count_by_ = "tissue"
        case _:
            raise KeyError("calc_coverage: Invalid divide_by_organType_ value")

    # Calculate total cellType number in each tissue, or total tissue number for each cellType
    organ_count_df = corr_df.groupby(divide_by_organType_)[count_by_].nunique().reset_index()
    organ_count_df = organ_count_df.rename(columns={count_by_: "organ_count"}).sort_values(by="organ_count",
                                                                                           ascending=True)
    corr_df = corr_df.merge(organ_count_df, on=divide_by_organType_)
    common.save_xlsx(organ_count_df, f"{divide_by_organType_}Include{count_by_}_count.xlsx", index_=True,
                     sheet_name_=f"corr{corr}_coverage{coverage}")

    # Calculate the number of unique cell types or tissues for each marker-related gene
    gene_organ_count_df = corr_df.groupby([divide_by_organType_, "marker_related"])[count_by_].nunique().reset_index()
    gene_organ_count_df.rename(columns={count_by_: "gene_organ_count"}, inplace=True)
    corr_df = corr_df.merge(gene_organ_count_df, on=[divide_by_organType_, "marker_related"])

    # Calculate coverage
    corr_df["coverage"] = corr_df["gene_organ_count"] / corr_df["organ_count"]
    print("test coverage", corr_df["coverage"].min(), corr_df["coverage"].max())
    return corr_df


def count_marker_related_genes(corr_df, df, divide_by_organType_: str):
    # Statistical analysis - gene counts
    count_df = pd.DataFrame()

    # Calculate the number of unique markers
    count_df["marker_count"] = df.groupby(by=[divide_by_organType_])["marker"].apply(
        lambda x: len(set(x))
    )

    # Calculate the number of unique marker-related genes
    count_df["marker_and_related_count"] = corr_df.groupby(by=[divide_by_organType_])["marker_and_related"].apply(
        lambda x: len(set(x))
    )

    # Fill NaN values with 0
    count_df = count_df.fillna(value=0)

    # Calculate the sum of unique values across both "marker" and "marker_related"
    # count_df["sum"] = corr_df.groupby(by=[divide_by_organType_]).apply(
    #     lambda x: len(set(x["marker"]).union(set(x["marker_and_related_count"])))
    # )

    count_df = count_df.sort_values(by=["marker_and_related_count"], ascending=False)
    return count_df


def screen_marker_related_genes(df: pd.DataFrame,
                                coverage: float,
                                divide_by_organType_: str,
                                corr_parquet_path: str,
                                remove_non_coding: bool):
    """
    screen out marker related gene according to correlation value and coverage.

    df:
        df.columns [ marker  log2FC  log10p  abbr_id study group  tissue  cellType]
    Return
    ------
    marker_and_related_df: pd.DataFrame, columns ["marker_and_related", "study", "group", "tissue", "cellType"]

    """
    # marker-related genes screend by correlation threshold
    corr_df = common.read_parquet(corr_parquet_path)
    ## corr_df.columns ["marker", "marker_related", "pearsonCor", study, group, tissue, cellType]

    # remove non-coding genes
    if remove_non_coding:
        corr_df = common.remove_non_coding_gene(corr_df, column_name="marker_related",
                                                exceptions=config_.remove_non_coding_genes_exceptions)
    # calculate coverage
    corr_df = calc_coverage(corr_df, divide_by_organType_)
    # print(corr_df["coverage"].min(), corr_df["coverage"].max())
    # fetch genes above defined coverage threshold
    corr_df = corr_df[corr_df["coverage"] >= coverage]

    # merge marker-related genes with marker genes
    corr_df_marker = corr_df[["marker", "study", "group", "tissue", "cellType"]].set_axis(
        ["marker", "study", "group", "tissue", "cellType"], axis=1)
    corr_df_marker_related = corr_df[["marker_related", "study", "group", "tissue", "cellType"]].set_axis(
        ["marker", "study", "group", "tissue", "cellType"], axis=1)

    corr_df_long = pd.concat([corr_df_marker, corr_df_marker_related],
                             axis=0).drop_duplicates()  # ["marker", "study", "group", "tissue", "cellType"]

    # merge correlated genes and orginal marker genes
    df_subset = df[["marker", "study", "group", "tissue", "cellType"]]
    marker_and_related_df = pd.concat([corr_df_long, df_subset], ignore_index=True, join="outer")
    marker_and_related_df = marker_and_related_df[
        ["marker", "study", "group", "tissue", "cellType"]].drop_duplicates().rename(
        columns={"marker": "marker_and_related"})

    # marker_and_related_df ["mmarker_and_related", "study", "group", "tissue", "cellType"]

    return marker_and_related_df


def fetch_markers_related_genes(corr_parquet_path: str, greater: str, coverage: int | float, divide_by_organType: str,
                                remove_non_coding_genes: bool) -> tuple[Any, DataFrame]:
    """
    Fetch marker genes and related genes from database according to log2FC, log10P and correlation, coverage threshold.

    Parameters
    ----------
    corr_parquet_path: str, path to parquet file
    coverage: int | float, coverage threshold
    divide_by_organType: str, divide by tissue or cellType
    remove_non_coding_genes: bool, remove non-coding genes

    Return
    ------
    marker_and_related_df: pd.DataFrame, columns ["marker_and_related", "study", "group", "tissue", "cellType"]
    df: pd.DataFrame, columns ["marker", "log2FC", "log10p", "abbr_id", "study", "group", "tissue", "cellType"]
    """
    # fetch marker genes from database according to log2FC and log10P threshold
    df = clustering.gene_from_geneset(db, geneset, log2FC_threshold, log10p_threshold, greater)
    df = df.rename(columns={"gene": "marker"})
    # df ->["marker", "log2FC", "log10p", "abbr_id"]
    ## dataframe abbr_id to study, group, tissue, cellType
    print("test fetch markers related genes: df columns", df.columns)
    df["study"] = df["abbr_id"].map(config_.id_to_study_celllevel)
    df["group"] = df["abbr_id"].map(config_.id_to_group_celllevel)
    df["tissue"] = df["abbr_id"].map(config_.id_to_tissue_celllevel)
    df["cellType"] = df["abbr_id"].map(config_.id_to_cell_celllevel)
    # df.columns [ marker  log2FC  log10p  abbr_id  study group  tissue  cellType]
    marker_and_related_df = screen_marker_related_genes(df,
                                                        coverage=coverage,
                                                        divide_by_organType_=divide_by_organType,
                                                        corr_parquet_path=corr_parquet_path,
                                                        remove_non_coding=remove_non_coding_genes)
    # marker_and_related_df.columns["marker", "study", "group", "tissue", "cellType"]
    return marker_and_related_df, df


def fetch_FC_and_logp(marker_and_related_df):
    def map_id(row):
        x_study = config_.study_id[row["study"]]
        x_group = config_.group_id[row["group"]]
        x_tissue = config_.tissue_id[row["tissue"]]
        x_cellType = config_.cell_id[row["cellType"]]
        return x_study + x_group + x_tissue + x_cellType

    marker_and_related_df["abbr_id"] = marker_and_related_df.apply(map_id, axis=1)
    print("test fetch_FC_and_logp: marker_and_related_df columns\n", marker_and_related_df.head(),
          marker_and_related_df.shape)
    geneset = marker_and_related_df["marker_and_related"].unique().tolist()
    query_df = clustering.gene_from_geneset(db, geneset, log2FC_threshold, log10p_threshold,
                                            greater)  # ["gene", "log2FC", "log10p", "abbr_id"]
    marker_and_related_df = marker_and_related_df.rename(columns={"marker_and_related": "gene"})
    marker_and_related_df = marker_and_related_df.merge(query_df, on=["gene", "abbr_id"], how="left")
    marker_and_related_df = marker_and_related_df.rename(columns={"gene": "marker_and_related"})
    return marker_and_related_df


if __name__ == "__main__":
    geneset = config_.knowngeneset
    db = config_.db
    greater = config_.greater
    reshape_by = config_.reshape_by
    log10p_threshold = config_.log10p_threshold
    log2FC_threshold = config_.log2FC_threshold
    data_level = config_.data_level

    # enrichment parameter
    plot_cut_off = config_.plot_cut_off
    result_cutoff = config_.result_cutoff
    divide_by_organType_list = config_.divide_by_organType_list
    gene_library_list = config_.gene_library_list
    enr_by_list = config_.enr_by_list
    gene_library = config_.gene_library
    divide_by_organType = config_.divide_by_organType
    enr_by = config_.enr_by
    # corr = config_.corr
    # coverage = config_.coverage
    corr_list = config_.corr_list
    coverage_list = config_.coverage_list
    remove_non_coding_genes = config_.remove_non_coding_genes
    outdir_enr = config_.out_dir[divide_by_organType]["enr"]
    corr_tendency = config_.corr_tendency

    for coverage in coverage_list:
        for corr in corr_list:
            basepath = config_.BasePath(divide_by_organType, corr_tendency, corr, coverage, remove_non_coding_genes)
            all_df_save_path = basepath.all_df_save_path  # markers & marker-related genes
            corr_df_save_path = basepath.marker_and_related  # marker-related genes
            corr_parquet_path = basepath.corr_parquet_path
            count_df_save_path = basepath.count_df_save_path
            base_title2 = basepath.base_title2
            if common.file_is_exist(corr_df_save_path):
                marker_and_related_df = common.read_csv(corr_df_save_path)
            else:
                # remove non-coding genes in marker-related genes if needed
                marker_and_related_df, df = fetch_markers_related_genes(corr_parquet_path, greater, coverage,
                                                                        divide_by_organType,
                                                                        remove_non_coding_genes)

                marker_and_related_df = fetch_FC_and_logp(marker_and_related_df)
                marker_and_related_df = marker_and_related_df.dropna(subset=["log2FC", "log10p"], how="any")
                print(marker_and_related_df.head(), marker_and_related_df.shape)
                common.save_csv(marker_and_related_df, corr_df_save_path)
                count_df = count_marker_related_genes(marker_and_related_df, df, divide_by_organType)
                common.save_xlsx(count_df, count_df_save_path, index_=True, sheet_name_=base_title2)

    # if common.file_is_exist(all_df_save_path):
    #     all_df = common.read_csv(all_df_save_path)
    # else:
    #     all_df = merge_markers_related_genes(corr_parquet_path)
    #     # all_df.columns[gene group tissue cellType log2FC log10p abbr_id]
    #     print("dataframe shape after corr&coverage screening", all_df.shape)
    #
    #     common.save_csv(all_df, all_df_save_path)

# %%
