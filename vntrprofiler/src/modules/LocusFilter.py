import re
import pandas as pd

from .TRFRes import SummaryTRFRes

class LocusFilter:
    """
    The aim of LocusFilter object is to perform final filtration of TRF results.
    Store locus_df, locus_name and result of filtering - clean_locus_df
    """
    def __init__(self, locus_df: pd.DataFrame) -> None:
        """
        To initialize LocusFilter object it required DataFrame with raw locus data.
        :param locus_df: DataFrame
        """
        self.raw_locus_df = locus_df
        self.locus_name = self.raw_locus_df.columns[0]
        self.clean_locus_df = self.filter_locus()

    def filter_locus(self) -> pd.DataFrame:
        """
        Determine which filtration strategy choose: one period size or several period_size
        :return:
        """
        unique_period_size = self.raw_locus_df.iloc[:, 1].dropna().unique()
        if unique_period_size.shape[0] == 1:
            return self.one_period_size_filer()
        else:
            return self.several_period_sizes_filer(unique_period_size)

    def one_period_size_filer(self) -> pd.DataFrame:
        """
        Filtration if there is only one period size
        :return:
        """
        groups = self.check_groups(self.raw_locus_df)
        if not groups:
            print(self.raw_locus_df)

        needed_index = self.get_largest_list(groups, self.raw_locus_df, self.locus_name).values()
        cur_locus_needed_group = self.clean_idx(self.raw_locus_df.loc[[i for j in needed_index for i in j], :])
        return  cur_locus_needed_group.iloc[:, :-1]

    def several_period_sizes_filer(self, unique_period_size) -> pd.DataFrame:
        """
        Filtration if there are several period size
        :param unique_period_size:
        :return:
        """
        split_dfs = [self.raw_locus_df.query(f'{self.raw_locus_df.columns[1]} == "{i}"') for i in unique_period_size]
        now_locus = self.clean_idx(self.get_largest_dataframe(split_dfs))
        self.raw_locus_df = SummaryTRFRes.fix_duplicate_idx(now_locus)
        return self.one_period_size_filer()


    @classmethod
    def check_groups(cls, df: pd.DataFrame) -> dict:
        """
        Check groups by suffix (__1, __2 etc).
        :param df: Dataframe
        :return: dict, {1:[strains], 2:[strains], etc.}
        """
        separate = {}
        for strain in df.dropna().index:
            match = re.match(r"^(.+?)(?:__(\d+))?$", strain)
            base_name, index = match.groups()
            if index is None:
                if '0' not in separate.keys():
                    separate['0'] = []
                separate['0'].append(strain)

            else:
                if index not in separate:
                    separate[index] = []
                separate[index].append(strain)
        return separate

    @classmethod
    def get_locus_polymorphism(cls, counts: pd.Series, total_sum=0) -> float:
        """
        Calculate Nei’s diversity index (DI)
        :param counts:
        :param total_sum:
        :return:
        """
        alleles = pd.to_numeric(counts.dropna(), errors="raise")
        n = len(alleles)

        if total_sum not in (0, n):
            raise ValueError("total_sum must equal the number of observed alleles")
        
        if n < 2:
            return float("-inf") # technically, skip index calculation if the number of alleles is less than 2

        frequencies = alleles.value_counts(normalize=True)
        return float(n / (n - 1) * (1 - (frequencies ** 2).sum()))

    @classmethod
    def get_largest_list(cls, groups, data, name=None):
        """
        Return largest list of list with the highest polymorphism
        :param groups:
        :param data:
        :param name:
        :return:
        """
        if not groups:
            return {}
        
        max_length = max(len(lst) for lst in groups.values())
        largest_lists = {key: lst for key, lst in groups.items() if len(lst) == max_length}

        if len(largest_lists) == 1:
            return largest_lists

        best_key = max(largest_lists, key=lambda key: cls.get_locus_polymorphism(
            data.loc[largest_lists[key], data.columns[0]]))
        
        return {best_key: largest_lists[best_key]}

    @classmethod
    def clean_idx(cls, df: pd.DataFrame) -> pd.DataFrame:
        """
        Remove suffix (__1, __2, etc.) from index
        :param df: pd.DataFrame
        :return: pd.DataFrame
        """
        cur_idx = df.index
        new_index = [i[:-3] if re.search(r'.+__\d$', i) else i for i in cur_idx]
        df.index = new_index
        return df

    @classmethod
    def get_largest_dataframe(cls, dfs):
        """
        Return the biggest dataframe or dataframe with the highest polymorphism
        :param dfs: list[DataFrame]
        :return: DataFrame
        """
        if not dfs:
            return None

        max_rows = max(df.shape[0] for df in dfs)
        largest_dfs = [df for df in dfs if df.shape[0] == max_rows]

        if len(largest_dfs) == 1:
            return largest_dfs[0]

        return max(largest_dfs, key=lambda df: cls.get_locus_polymorphism(df.iloc[:, 0]))