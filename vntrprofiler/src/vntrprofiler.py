import os, sys
from pathlib import Path

def run_pipeline(PATH_TO_FULL_GENOMES: str, PRIMERS_TABLE_PATH: str, TRF_PARAMS: str,
                 PROJECT_DIR: str, large_size: int, save_dump: bool, excel_needed: bool, is_fuzzy: bool, threshold: int,
                 is_round: bool, is_report: bool, ARTICLE_INFO: str) -> int:
    """
    Start the main algorithm.

    :param PATH_TO_FULL_GENOMES: str, path to folder with genomes in .fasta format
    :param PRIMERS_TABLE_PATH: str, path to table with primers in .csv or .xlsx formats
    :param TRF_PARAMS: str, trf parameters
    :param PROJECT_DIR: str, path to project directory (actually path to store results). It should be near PATH_TO_FULL_GENOMES
    :param save_dump: bool, specify if you need dump file (repeat sizes and copy numbers)
    :param excel_needed: bool, specify if you need .xlsx as result table
    :param is_fuzzy: bool, specify if you expect differences in primers (snps or something)
    :param threshold: int, fuzzy search threshold
    :param is_round: bool, round or not copy number
    :param debug: bool, specify if you need more console output
    :return: exit code
    """
    try:
        import subprocess
        import pandas as pd
        from datetime import datetime
        from tabulate import tabulate
        from tqdm import tqdm
        from Bio.Seq import Seq
        from Bio import SeqIO
        from Bio.SeqRecord import SeqRecord
        from .modules.Locus import Locus
        from .modules.TRFRes import TRFRes, SummaryTRFRes
        from .modules.LocusFilter import LocusFilter


    except ModuleNotFoundError:
        print(f'Some modules not found. Try to run "vntrprofiler check" or install dependencies by yourself')
        return 1

    start_time = datetime.now()
    primers_table_extension = os.path.splitext(PRIMERS_TABLE_PATH)[1]

    if primers_table_extension == '.xlsx':
        PRIMERS_DF = pd.read_excel(PRIMERS_TABLE_PATH)
    elif primers_table_extension == '.csv':
        PRIMERS_DF = pd.read_csv(PRIMERS_TABLE_PATH)
    else:
        raise ValueError(f'Unsupported primers table format {primers_table_extension}')

    # PPL VARIABLES
    bar_format = '{desc:}|{bar}| {n_fmt:>5}/{total_fmt:<5} [{elapsed}]'

    ALL_LOCI_NAMES = list(PRIMERS_DF.iloc[:, 0].unique())
    FULL_GENOME_FASTA_PATHS = [f'{PATH_TO_FULL_GENOMES}/{i}' for i in os.listdir(PATH_TO_FULL_GENOMES) if i.endswith(('.fasta','.fna'))]
    PATH_TO_LOCI_FASTA = f'{PROJECT_DIR}/loci'
    PATH_TO_TRF_RES_FOLDER = f'{PROJECT_DIR}/trf_res'
    vntr_prof_output = f'{PROJECT_DIR}/vntr_prof'

    # Zero (preparation) step: create folders
    if not os.path.exists(PATH_TO_LOCI_FASTA):
        os.mkdir(PATH_TO_LOCI_FASTA)

    if not os.path.exists(PATH_TO_TRF_RES_FOLDER):
        os.mkdir(PATH_TO_TRF_RES_FOLDER)

    fasta_file_names = [os.path.splitext(i)[0].split('/')[-1] for i in os.listdir(PATH_TO_FULL_GENOMES) if
                        i.endswith(('.fasta', '.fna'))]

    for folder_name in fasta_file_names:
        if not os.path.exists(f"{PATH_TO_TRF_RES_FOLDER}/{folder_name}"):
            os.mkdir(f"{PATH_TO_TRF_RES_FOLDER}/{folder_name}")

    if not os.path.exists(vntr_prof_output):
        os.mkdir(vntr_prof_output)

    too_large_loci = {'Locus':[],
                      'Strain':[],
                      'Locus length':[]}#[]

    not_found_loci = {'Locus':[],
                      'Strain': []}

    with tqdm(ascii=True, desc=f'Searching loci:'.ljust(30), total=len(fasta_file_names), ncols=100,
              file=sys.stdout, bar_format=bar_format) as progress_searching:
        for fasta_path in FULL_GENOME_FASTA_PATHS:
            strain_name = fasta_path.split("/")[-1][:-6] if fasta_path.endswith('.fasta') else fasta_path.split("/")[-1][:-4]
            loci_to_write = []
            cur_genome_fasta = list(SeqIO.parse(fasta_path, 'fasta'))
            for index, row in PRIMERS_DF.iterrows():
                current_locus = Locus(name=row.iloc[0], primers=[row.iloc[1], row.iloc[2]],
                                      fuzz_search=is_fuzzy, fuzz_threshold=threshold)
                current_locus.find_locus(cur_genome_fasta)
                loci_to_write.append(SeqRecord(seq=current_locus.locus_seq, id=current_locus.name, description=''))

                if len(current_locus.locus_seq) > large_size:
                    too_large_loci['Locus'].append(current_locus.name)
                    too_large_loci['Strain'].append(strain_name)
                    too_large_loci['Locus length'].append(len(current_locus.locus_seq))

                if len(current_locus.locus_seq) == 0:
                    not_found_loci['Locus'].append(current_locus.name)
                    not_found_loci['Strain'].append(strain_name)

            SeqIO.write(loci_to_write, f'{PATH_TO_LOCI_FASTA}/{strain_name}.fasta', 'fasta')
            progress_searching.update(1)

    # Second step: Start TRF analysis
    folders_for_trf_res = sorted(os.listdir(PATH_TO_TRF_RES_FOLDER))
    trf_sample_files = sorted([i for i in os.listdir(PATH_TO_LOCI_FASTA) if i.endswith(('.fasta', ',fna'))])

    for folder, sample in tqdm(zip(folders_for_trf_res, trf_sample_files), ascii=True, desc=f'TRF processing:'.ljust(30),
                               total=len(folders_for_trf_res), ncols=100, file=sys.stdout, bar_format=bar_format):
        if folder == sample[:-6] or folder == sample[:-4]:
            trf_command = ['trf'] + [f'{PATH_TO_LOCI_FASTA}/{sample}'] + TRF_PARAMS.split()
            subprocess.run(trf_command, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL,
                           cwd=f'{PATH_TO_TRF_RES_FOLDER}/{folder}')
        else:
            raise ValueError(
                '\n[TRF STAGE ERROR] It is an error in preparation step. Folder order does not match sample order.')

    # Third step: parsing TRF HTML results into one table

    paths_folders_for_trf_res = [f'{PATH_TO_TRF_RES_FOLDER}/{i}' for i in folders_for_trf_res]
    summary_files = sorted(
        [i for j in [os.listdir(p) for p in paths_folders_for_trf_res] for i in j if i.endswith('.summary.html')])

    if not all([i[0].endswith(i[1]) for i in zip(paths_folders_for_trf_res, folders_for_trf_res)]):
        raise ValueError('\n[PARSING STAGE ERROR]: TRF folders paths do not match TRF folders.')

    if not all([i[0].startswith(i[1]) for i in zip(summary_files, folders_for_trf_res)]):
        raise ValueError('\n[PARSING STAGE ERROR]: Summary files order do not match TRF folders.')


    with tqdm(ascii=True, desc=f'Parsing TRF results:'.ljust(30), total=len(folders_for_trf_res), ncols=100,
              file=sys.stdout, bar_format=bar_format) as progress_parsing:
        trf_results = []
        for num, strain in enumerate(folders_for_trf_res):
            progress_parsing.update(1)
            strain_res = TRFRes(f'{paths_folders_for_trf_res[num]}/{summary_files[num]}', is_round=is_round)
            trf_results.append(strain_res)

    summary_res = SummaryTRFRes(ALL_LOCI_NAMES, *trf_results)
    dump_final_df = summary_res.raw_res

    if save_dump:
        dump_final_df.to_csv(f'{vntr_prof_output}/dump_vntr_profiles.csv')  #
        if excel_needed:
            dump_final_df.to_excel(f'{vntr_prof_output}/dump_vntr_profiles.xlsx')

    # Fourth (final) step: Filtering table and create final VNTR-profile matrix
    final_data = pd.DataFrame()
    for locus_number in tqdm(range(0, dump_final_df.shape[1], 2), ascii=True,
                           desc=f'Filtering data:'.ljust(30),
                           total=round(dump_final_df.shape[1]/2),
                           ncols=100, file=sys.stdout,
                           bar_format=bar_format):

        cur_locus = dump_final_df.iloc[:, locus_number:locus_number + 2]
        clean_locus_df = LocusFilter(cur_locus).clean_locus_df
        if final_data.empty:
            final_data = clean_locus_df
            continue
        final_data = pd.concat([final_data, clean_locus_df], ignore_index=False, axis=1)


    final_data.to_csv(f'{vntr_prof_output}/vntr_profiles.csv')

    if excel_needed:
        final_data.to_excel(f'{vntr_prof_output}/vntr_profiles.xlsx')

    end_time = datetime.now()

    # Final report section
    if is_report:
        report_folder = f'{PROJECT_DIR}/REPORT'
        if not os.path.exists(report_folder):
            os.mkdir(report_folder)

        print(f"\n{'#'*100}\n{'#'*41} ANALYSIS REPORT {'#'*42}\n{'#'*100}\n")
        print(f'Additional info at: {report_folder}\n')

        print(f'Total genomes in analysis: {len(FULL_GENOME_FASTA_PATHS)}')
        print(f'Total loci in analysis: {len(ALL_LOCI_NAMES)}')
        print(f'Total analysis time: {end_time - start_time}\n')

        # too large report

        if too_large_loci:
            too_large_loci_df = pd.DataFrame(too_large_loci)
            print(f'\nFound extra large loci (length > {large_size} bp)')
            print(tabulate(too_large_loci_df, headers='keys', tablefmt='psql', showindex=False,
                           stralign="center", numalign="center"))
        else:
            print(f'All loci size are less then {large_size}')

        if not_found_loci:

            not_found_loci_df = pd.DataFrame(not_found_loci)

            # loci report
            loci_report = not_found_loci_df['Locus'].value_counts().reset_index()
            loci_report.columns = ['Locus', 'Number of strains in which the locus was not found']
            print(f'\nMissing loci:')
            print(tabulate(loci_report, headers='keys', tablefmt='psql', showindex=False,
                           stralign="center", numalign="center"))
            not_found_loci_df.to_csv(f'{report_folder}/missing_loci.csv', index=False)

            # strain report
            not_found_loci_df_report = not_found_loci_df.groupby('Strain')['Locus'].apply(lambda x: ', '.join(map(str, x))).reset_index()
            not_found_loci_df_report.to_csv(f'{report_folder}/strains_with_missing_loci.csv', index=False)

            not_found_loci_report_to_print = not_found_loci_df_report.copy()
            not_found_loci_report_to_print['Locus'] = not_found_loci_report_to_print['Locus'].apply(
                lambda x: len(x.split(', ')))
            not_found_loci_report_to_print = not_found_loci_report_to_print.rename(columns={'Locus':'Number of not found loci'})

            print(f'\nStrains with missing loci:')
            print(tabulate(not_found_loci_report_to_print, headers='keys', tablefmt='psql', showindex=False,
                           stralign="center", numalign="center"))

        else:
            print(f'All loci have been found')

        print(f"\n{'#' * 100}\n{'#' * 42} END OF REPORT {'#' * 43}\n{'#' * 100}\n")

    print(f'\nIf you use this pipeline in your research, please cite:\n{ARTICLE_INFO}')
    return 0
