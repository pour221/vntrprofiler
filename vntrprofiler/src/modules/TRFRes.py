import os
import re
import sys

import pandas as pd
from tqdm import tqdm
from bs4 import BeautifulSoup

class TRFRes:
    """
    The aim of TRFRes object is to parse TRF results.
    TRFRes object store path to folders with results, path to summary file,
    strain name, paths to loci results tables, is round down required and parsing results.
    """
    def __init__(self, summary_path: str, is_round=True) -> None:
        """
        To initialize TRFRes object it required path to summary file (from trf). And optional is_round - is round down
        copy number needed
        :param summary_path: str, path
        :param is_round: bool
        """
        self.summary = summary_path
        self.is_round = is_round
        self.folder_path = os.path.split(self.summary)[0]
        self.strain_name = os.path.split(self.folder_path)[1]

        self.links = self.get_links()
        self.loci_names = self.links.index.tolist()
        self.loci_res = {locus: self.parse_locus_table(self.links.loc[locus, 'locus_link']) for locus in self.loci_names}

    def __repr__(self):
        params = [f'{i}={j}' for i, j in self.__dict__.items()]
        return '\n'.join(params)

    def get_links(self) -> pd.DataFrame:
        '''
        Take path to summary trf file, parse it and get links to tables with loci data
        '''
        links = []
        with open(self.summary, 'r') as f:
            soup = BeautifulSoup(f, 'lxml')
        for link in soup.find_all('a'):
            links.append([link.get('href'), link.text])

        links_table = pd.DataFrame(index=[i[1] for i in links],
                                   data=[f'{self.folder_path}/{i[0]}' for i in links],
                                   columns=['locus_link'])
        return links_table

    def parse_locus_table(self, path: str) -> pd.DataFrame:
        '''
        Take path to locus trf file, parse it and get DataFrame with trf result for one locus
        '''
        columns_names = ['Indices', 'period_size', 'copy_number', 'consensus_size', 'percent_matches',
                         'percent_indels', 'score', 'A', 'C', 'G', 'T', 'entropy_0-2']
        df = pd.read_html(path)[0]
        df = df.rename(columns={key: value for key, value in zip(df.columns, columns_names)}).iloc[1:, :].drop(
            'Indices', axis=1)
        df['strain'] = [self.strain_name] * df.shape[0]
        df = df[['strain', *list(df.columns[:-1])]]
        if self.is_round:
            df['copy_number'] = df['copy_number'][df['copy_number'] != 'Copy Number']
            df['copy_number'] = (df['copy_number'].astype(float) // 1).astype(str)
        
        return df

class SummaryTRFRes:
    """
    The aim of SummaryTRFRes object is to summarise TRF results from TRFRes objects.
    """
    bar_format = '{desc:}|{bar}| {n_fmt:>5}/{total_fmt:<5} [{elapsed}]'
    def __init__(self,  loci_names: list[str], *args) -> None:
        """
        To initialize SummaryTRFRes required loci names (list) and TRFRes objects - as mush as needed to do summary
        :param loci_names: list[str]
        :param args: TRFRes objects
        """
        self.summary_results = {locus: pd.concat([pd.DataFrame(strain.loci_res.get(locus)) for strain in args]) for locus in loci_names}
        self.raw_res = self.per_locus_summary()

    def __repr__(self):
        return f'{self.summary_results}'

    def per_locus_summary(self) -> pd.DataFrame:
        """
        Do summary for each locus
        :return: pd.DataFrame
        """
        raw_loci_table = pd.DataFrame()
        for locus in tqdm(self.summary_results, ascii=True,
                           desc=f'Summarise:'.ljust(30),
                           total=len(self.summary_results),
                           ncols=100, file=sys.stdout,
                           bar_format=self.bar_format):
            cur_locus_table = self.fix_duplicate_idx(self.raw_pick_values(self.summary_results[locus], locus))
            if not cur_locus_table.index.is_unique:
                cur_locus_table = self.fix_duplicate_idx(cur_locus_table)
            raw_loci_table = pd.concat([raw_loci_table, cur_locus_table], axis=1)

        return raw_loci_table


    def raw_pick_values(self, raw_locus_table: pd.DataFrame, locus_name: str):
        """
        Main logic of summarise trf results. It must be used for each locus separetly. Return DataFrame
        with two columns: copy_number and period_size_table_{num}. Strains are using as index (like in whole method).
        If there are two or more most frequent period size, it may be more rows in result DataFrame then total number
        of strains.
        :param raw_locus_table: pd.DataFrame
        :param locus_name: str
        :return:
        """

        if raw_locus_table.empty:
            return pd.DataFrame()

        strains_with_locus = raw_locus_table['strain'].unique()
        most_frequent_size = raw_locus_table['period_size'].mode()
        # raw_locus_table.drop_duplicates(subset=['strain', 'period_size'])['period_size'].mode()
        
        if most_frequent_size.shape[0] > 1:
            several_most_frequent_size = list(most_frequent_size)
            res_locus_df = self.several_most_freq_handle(raw_locus_table,
                                                         several_most_frequent_size,
                                                         locus_name,
                                                         strains_with_locus)

            return res_locus_df

        else:
            the_best_frequent_size = str(int(most_frequent_size[0]))
            res_locus_df = self.one_most_freq_handle(raw_locus_table,
                                                   the_best_frequent_size,
                                                   locus_name,
                                                   strains_with_locus)
            return res_locus_df


    @classmethod
    def one_most_freq_handle(cls, raw_locus_table: pd.DataFrame, target_size: int, locus_name: str,
                             strains_with_locus: list) -> pd.DataFrame:
        """
        Deal with one most frequent repeat size. For each strain check target size and add needed row (copy_number and
        period_size) in table. At the end there will be dump result file.
        :param raw_locus_table: DataFrame
        :param target_size: int
        :param locus_name: str
        :param strains_with_locus: list
        :return: DataFrame
        """
        raw_locus_table = raw_locus_table.copy().set_index('strain', drop=True)

        res_locus_df = pd.DataFrame()
        for strain in strains_with_locus:
            strain_df = raw_locus_table.loc[[strain], :]
            strain_df = strain_df[strain_df['period_size'] == target_size]

            if strain_df.shape[0] == 0:  # if there are no rows just pass and go forward
                continue

            elif strain_df.shape[0] == 1: #
                strain_df_to_concat = strain_df.loc[[strain], ['copy_number', f'period_size']].rename(
                        columns={'period_size':f'period_size_{locus_name}', 'copy_number': locus_name})
                res_locus_df = pd.concat([res_locus_df, strain_df_to_concat], axis=0)

            else: # if more than one row in strains df
                strain_df = strain_df[strain_df['period_size'] == target_size]
                max_match = strain_df['percent_matches'].max()
                strain_df = strain_df[strain_df['percent_matches'] == max_match]

                strain_df_to_concat = strain_df.loc[[strain], ['copy_number', f'period_size']].rename(
                        columns={'period_size': f'period_size_{locus_name}', 'copy_number': locus_name})
                res_locus_df = pd.concat([res_locus_df, strain_df_to_concat], axis=0)

        return res_locus_df



    @classmethod
    def several_most_freq_handle(cls, raw_locus_table: pd.DataFrame, target_sizes: int, locus_name: str,
                                 strains_with_locus: list) -> pd.DataFrame:
        """
        Deal with several most frequent repeat size. Actually start one_most_freq_handle in loop and added in result table
        :param raw_locus_table: DataFrame
        :param target_size: int
        :param locus_name: str
        :param strains_with_locus: list
        :return: DataFrame
        """
        res_locus_df = pd.DataFrame()
        for target_size in target_sizes:
            res_locus_df = pd.concat([res_locus_df, SummaryTRFRes.one_most_freq_handle(raw_locus_table,
                                                                                       target_size,
                                                                                       locus_name,
                                                                                       strains_with_locus)])

        return cls.fix_duplicate_idx(res_locus_df)

    @staticmethod
    def fix_duplicate_idx(df: pd.DataFrame) -> pd.DataFrame:
        """
        Take DataFrame, check its indexies and fix them (just add a number __1, __2 etc.) and return DataFrame with fixed index
        :param df: pd.DataFrame with duplicated index
        :return: pd.DataFrame with not duplicated index
        """
        counts = {}
        new_index = []

        for idx in df.index:
            if idx not in counts:
                counts[idx] = 0
                new_index.append(idx)
            else:
                counts[idx] += 1
                new_index.append(f'{idx}__{counts[idx]}')

        df.index = new_index
        return df
