"""Enrichment analysis for giving gene lists

"""
import math
import warnings
from json import JSONDecodeError

from visualize import clustermap
from matplotlib.axes import Axes

warnings.simplefilter(action='ignore', category=FutureWarning)
import os
import gseapy as gp
import pandas as pd
from gseapy import barplot, dotplot
from matplotlib import pyplot as plt

from utils import log, common
from Handlers.dfHandler import FormatHandler as FHandler
import config_

logger = log.logger()


class Enrichment:
    def __init__(self, gene_list: list, libraries: str | list, outdir: str | None, plot_cutoff: float) -> None:
        """Enrichment analysis in multiple human gene set library

        Parameters
        ----------
        gene_list:
            list, candidate genes
        library:
            str|list, gene set names, gseapy.get_library_name(organ) to read all gene sets.
        outdir:
            Path-like str, folder save path, None will not save dataframe
        plot_cutoff:
            float, the cutoff value for Adjusted P-value, only affect figure, not affect enr.results object.
        """
        self.enr = gp.enrichr(gene_list=gene_list,
                              gene_sets=libraries,
                              organism='Human',
                              cutoff=plot_cutoff,
                              outdir=outdir)
        self.plot_cutoff = plot_cutoff
        # if set outdir, if one of the libraries has no enrich iterm, it will raise valueError.
        # It is better to output dataframe and individual library adjusted log10p by enr.results manually

    @staticmethod
    def enr_library(organ):
        """return gene set library from gseapy of defined organ, example 'human','mouse'...  """
        return gp.get_library_name(organ)

    @property
    def enr_results(self):
        """return all results in dataframe format"""
        return self.enr.results

    @property
    def enr_results2d(self):
        """return only significant results screened by cutoff value in dataframe format"""
        return self.enr.res2d

    def dotplot_of_multi_library(self, ofname_: str | None, col: str):
        """draw dotplot

        Parameters:
        -----------
        ofname_:
            str | None, the Path-like output enrichment plot file name.If None, don't save plot.
        col:
            str, 'Adjusted P-value','Combined Score'. When 'Adjusted P-value', cutoff is set to 0.05.

        """

        try:
            # print("test dotplot_of_multi_library: start--", ofname_)
            ax = dotplot(self.enr.results,
                         column=col,
                         x='Gene_set',  # set x axis, so you could do a multi-sample/library comparsion
                         size=10,
                         top_term=5,
                         figsize=(14, 16),
                         cutoff=self.plot_cutoff,
                         title=f"multi-library enrichment analysis_{col}",
                         xticklabels_rot=45,  # rotate xtick labels
                         show_ring=True,  # set to False to revmove outer ring
                         marker='o',
                         ofname=ofname_
                         )
            if ax is not None:
                plt.setp(ax.get_xticklabels(), fontsize=6)
                plt.setp(ax.get_yticklabels(), fontsize=8)
                plt.close()
        except ValueError as e:
            logger.debug(f"dotplot failed for {e}")
        return ax


def enr_by_organType(pivot_df: pd.DataFrame,
                     divide_by_organType: str,
                     data_level: str,
                     enr_by: str,
                     save_df_dir: str | None,
                     save_plot_title: str | None,
                     plot_cut_off: float,

                     ) -> None | Axes | pd.DataFrame:
    """
    Conduct enrichment analysis by each organ type. Cutoff of  'Adjusted P-value'<=0.05

     Parameters
     -----------
     pivot_df:
        pd.DataFrame, row is genes, column is abbr_id
     divide_by_organType:
        str, 'cellType','tissue','full_id'
     enr_by:
        str,  'Adjusted P-value','Combined Score'
     data_level:
        str, 'cell' or 'tissue', the organ level of data source,
     save_df_dir:
        str, the Path-like output enrichment dataframe file name. If None, don't save dataframe.
        Notice: When drawing multi-library plot, if one library don't have term above cutoff, will cause all failure.
        It's better to set this parameter None, and process save_df and individual plot afterwards.
     save_plot_title:
        str, the Path-like output enrichment plot file name.If None, don't save plot.

    Return
    ---------
    multi library enrichmentplot:
        matplotlib.axes.Axes

     """
    id_to_organ_dict = config_.id_to_dict(data_level, divide_by_organType)

    abbr_id_list = pivot_df.columns
    new_column_index = [(id_to_organ_dict[abbr_id], abbr_id) for abbr_id in abbr_id_list]
    pivot_df.columns = pd.MultiIndex.from_tuples(new_column_index)
    unique_tissues = pivot_df.columns.get_level_values(0).unique()  # get level 0 column index (tissues)

    # print("test unique_tissues", unique_tissues)

    for tissue in unique_tissues:
        sub_pivot_df = pivot_df[tissue]
        # print("test sub_pivot_df", sub_pivot_df.columns)

        new_save_plot_title = common.insert_str(old_str=save_plot_title, insert_str=f"_{tissue}",
                                                find_syntax=".") if save_plot_title is not None else None
        reshape_df = _check_na(sub_pivot_df)

        outdir_ = os.path.join(save_df_dir, tissue) if save_df_dir is not None else None
        # do enrichment analysis
        Enr = Enrichment(gene_list=reshape_df.index.tolist(), libraries=config_.gene_sets, plot_cutoff=plot_cut_off,
                         outdir=outdir_)

        # draw multi-library plot
        ax = Enr.dotplot_of_multi_library(ofname_=new_save_plot_title, col=enr_by)


def _check_na(df):
    try:
        fhandler = FHandler(df)
        fhandler.drop_zero_col().drop_zero_row().drop_na_all().detect_na_in_df()
        reshape_df = fhandler.get_df()

    except AttributeError as e:
        logger.debug(f"dropna----> Columns {reshape_df.columns} failed for {e}")

    if reshape_df.empty:
        logger.debug(f"Columns {reshape_df.columns} empty dataframe")
        return
    return reshape_df


def enr_by_organType_clus(df: pd.DataFrame,
                          divide_by_organType: str,
                          gene_library: str,
                          data_level: str,
                          enr_by: str,
                          p_result_cutoff: float,
                          combine_score_top: int | None,
                          save_df_dir: str | None,

                          ) -> pd.DataFrame:
    """
    Conduct enrichment analysis by each organ type. Cutoff of  'Adjusted P-value'<=0.05

     Parameters
     -----------
     df:
        pd.DataFrame, long table, ['gene','study','group','tissue','cellType']
     divide_by_organType:
        str, 'cellType','tissue','full_id'
     enr_by:
        str,  'Adjusted P-value','Combined Score'
     data_level:
        str, 'cell' or 'tissue', the organ level of data source,
     save_df_title:
        str, the Path-like output enrichment dataframe file name.If None, don't save dataframe.

     """
    organ_list = df[divide_by_organType].unique()
    results_list = []
    logger.debug("---------------------------------------------------------------")
    for organ in organ_list:
        sub_df = df[df[divide_by_organType] == organ]
        outdir_ = os.path.join(save_df_dir, organ) if save_df_dir is not None else None

        # print(sub_pivot_df.columns)
        sub_df = _check_na(sub_df)
        if sub_df is None:
            break

        gene_list = sub_df["gene"]
        if len(gene_list) == 1:
            print("test gene_list2", gene_list, sub_df)
            gene_list = gene_list.tolist()
        # do enrichment analysis
        try:
            Enr = Enrichment(gene_list=gene_list, libraries=gene_library,
                             outdir=outdir_, plot_cutoff=p_result_cutoff)
        except Exception as e:
            print(f"Error: {e}")
            print(f"URL: {Enr.url}")
            print(f"Gene list: {gene_list}")
            print(f"Response Content: {Enr.response.text}")

        # enrichment results term
        enr_results = Enr.enr_results
        # pick results over adjusted p-value threshold
        enr_results = enr_results[enr_results[enr_by] < p_result_cutoff]

        if enr_results is None or enr_results.shape[0] < 1:
            break
        # pick top X terms according to descending combined score if it is not None
        if combine_score_top is not None:
            combine_score_top = min([combine_score_top, enr_results.shape[0]])
            enr_results = enr_results.sort_values(by='Combined Score', ascending=False).iloc[:combine_score_top]

        # add organism column
        enr_results["Organ"] = organ

        results_list.append(enr_results)

    # concatenate all organism results
    result_table = pd.concat(results_list, axis=0)

    return result_table


#
# def enr_by_organType_clus(pivot_df: pd.DataFrame,
#                           divide_by_organType: str,
#                           gene_library: str,
#                           data_level: str,
#                           enr_by: str,
#                           p_result_cutoff: float,
#                           combine_score_top: int | None,
#                           save_df_dir: str | None,
#
#                           ) -> pd.DataFrame:
#     """
#     Conduct enrichment analysis by each organ type. Cutoff of  'Adjusted P-value'<=0.05
#
#      Parameters
#      -----------
#      pivot_df:
#         pd.DataFrame, row is genes, column is abbr_id
#      divide_by_organType:
#         str, 'cellType','tissue','full_id'
#      enr_by:
#         str,  'Adjusted P-value','Combined Score'
#      data_level:
#         str, 'cell' or 'tissue', the organ level of data source,
#      save_df_title:
#         str, the Path-like output enrichment dataframe file name.If None, don't save dataframe.
#
#      """
#     id_to_organ_dict = config_.id_to_dict(data_level, divide_by_organType)
#
#     abbr_id_list = pivot_df.columns
#     new_column_index = [(id_to_organ_dict[abbr_id], abbr_id) for abbr_id in abbr_id_list]
#     pivot_df.columns = pd.MultiIndex.from_tuples(new_column_index)
#     unique_tissues = pivot_df.columns.get_level_values(
#         0).unique()  # get level 0 column index (tissues); level 1 is abbr_id index
#
#     results_list = []
#     for tissue in unique_tissues:
#         logger.debug("---------------------------------------------------------------")
#         sub_pivot_df = pivot_df[tissue]
#         outdir_ = os.path.join(save_df_dir, tissue) if save_df_dir is not None else None
#
#         # print(sub_pivot_df.columns)
#         reshape_df = _check_na(sub_pivot_df)
#         if reshape_df is None:
#             break
#
#         # do enrichment analysis
#         Enr = Enrichment(gene_list=reshape_df.index.tolist(), libraries=gene_library,
#                          outdir=outdir_, plot_cutoff=p_result_cutoff)
#
#         # enrichment results term
#         enr_results = Enr.enr_results
#         # pick results over adjusted p-value threshold
#         enr_results = enr_results[enr_results[enr_by] < p_result_cutoff]
#
#         if enr_results is None or enr_results.shape[0] < 1:
#             break
#         # pick top X terms according to descending combined score if it is not None
#         if combine_score_top is not None:
#             combine_score_top = min([combine_score_top, enr_results.shape[0]])
#             enr_results = enr_results.sort_values(by='Combined Score', ascending=False).iloc[:combine_score_top]
#
#         enr_results = _check_na(enr_results)
#         # if enr_results is None:
#         #     break
#         # add organism column
#         enr_results["Organ"] = tissue
#
#         results_list.append(enr_results)
#
#     # concatenate all organism results
#     result_table = pd.concat(results_list, axis=0)
#
#     return result_table

def enrichr_multi_plot(pivot_df, data_level: str, plot_cutoff_: float, divide_by_organType_: str, enr_by: str,
                       save_enr_multiplot_path: str):
    """enrichment analysis, draw enrichment plot graph for multi gene libraries
    Parameters
    ----------
    plot_cutoff_:
        float, the threshold for ploting, only used when ploting content is `Adjusted P-value`,`P-value`
    save_enr_multiplot_path:
        str, save_enr_multiplot = f"{outdir_}/{db}_{greater}Greater_log10p{log10p_threshold}_FC{FC}_enr.png"

    """

    # draw enrichment plot
    enr_by_organType(pivot_df,
                     divide_by_organType=divide_by_organType_,
                     data_level=data_level,
                     enr_by=enr_by,
                     plot_cut_off=plot_cutoff_,
                     save_df_dir=None,
                     save_plot_title=save_enr_multiplot_path)


def enrichr_clustermap(df,
                       result_cutoff_: float,
                       divide_by_organType_: str,
                       enr_by_: str | list,
                       gene_library_: str,
                       data_level: str,
                       combine_score_top: int | None,
                       ):
    """
    Draw clustermap of enrichment results according to `Adjusted P-value`, `Combined Score` or its combination.

    Parameters
    ----------
    df:
        pd.DataFrame, long table['gene','group','tissue','cellType']
    result_cutoff_:
        float, cutoff threshold
    divide_by_organType_:
        str, tissue or cellType
    enr_by:
        str or list. `Adjusted P-value`, `Combined Score`, `[`Adjusted P-value`, `Combined Score`].
        if list were provided, pls provide `combine_score_top`, int argument.

    gene_library_:
        str, enrichment analysis library

    `combine_score_top`, int, pick top X terms decsending by combine score, setting this when enr_by are provided as list.

    """
    # draw enrichmentTerm-tissue clustermap.
    result_table = enr_by_organType_clus(df,
                                         divide_by_organType=divide_by_organType_,
                                         enr_by=enr_by_,
                                         p_result_cutoff=result_cutoff_,
                                         combine_score_top=combine_score_top,
                                         gene_library=gene_library_,
                                         data_level=data_level,
                                         save_df_dir=None)

    return result_table

# def fetch_kegg_hierarchy(kegg_hierarchy_file:dict):
