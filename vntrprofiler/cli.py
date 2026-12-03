import os
import shutil
import argparse
from .src.modules.dependencies import DependenciesSolver
from pathlib import Path
from .src.vntrprofiler import run_pipeline

def main():
    """
    Enter point into pipeline. Contains cli.
    :return: 
    """
    VERSION = '0.8.9'
    ARTICLE_INFO = ('' # Authors
                    '' # Title
                    '') # Journal Info


    parser = argparse.ArgumentParser(prog=f'vntrprofiler {VERSION}',
                        description='Full MLVA process: find loci, analyze it and return table with VNTR-profiles',
                        epilog=f'NO WARRANTY.\nCITE:\n{ARTICLE_INFO}',
                        formatter_class=argparse.RawDescriptionHelpFormatter)



    subparser = parser.add_subparsers(dest='command', required=True)

    # check deps
    check_parser = subparser.add_parser('check', help=' Check required python packages and external tools.',
                                        description='Check required python packages and their versions and external tools in'
                                                    ' PATH. If you have required tools but they are not in PATH please add '
                                                    'them or use virtual environment ')

    check_parser.add_argument('-b', '--base', action='store_true',
                              help='Check packages to minor version (X.X). Recommended. [DEFAULT]')
    check_parser.add_argument('-e', '--exact', action='store_true',
                              help='Check packages to patch version (X.X.X). Use it if base check pass but it still not work.')
    check_parser.add_argument('-l', '--list', action='store_true',
                              help='Just printing dependencies without checking them.')


    # run ppl
    run_parser = subparser.add_parser('run', help='Do multiple loci VNTR analysis')

    run_parser.add_argument('-p', '--primers', type=Path,
                            help='Path to table (.csv or .xlsx) with primers. DEFAULT=./primers.csv')
    run_parser.add_argument('-g', '--genomes', type=Path,
                            help='Path to folder with genomes in fasta format (.fasta or .fna) ')
    run_parser.add_argument('-o', '--output-dir', type=Path, help='Directory for analysis outputs')
    run_parser.add_argument('-trf', '--trf_params',
                            help='Params for TandemRepeatFinder. Should be in quotes (\'\') DEFAULT="2 3 5 80 10 50 500"')
    run_parser.add_argument('-d', '--save_dump', action='store_true',
                            help='Specify if you need dump file with repeat size and all copy number variation')
    run_parser.add_argument('-e', '--excel_needed', action='store_true',
                            help='Specify if you need additional .xlsx file. Could be use with --save-dump')
    run_parser.add_argument('-l', '--large_size', default=10000, type=int,
                            help='Sets the size of a locus that will be considered too large. Needed for report generation. DEFAULT=10000')
    run_parser.add_argument('-fs', '--fuzzy_search', action='store_true',
                            help='Turn on fuzzy search')
    run_parser.add_argument('-t', '--threshold', default=99, type=float,
                            help='Threshold for fuzzy search')

    run_parser.add_argument('-r', '--round_down_off', action='store_false',
                            help='round down copy number (7.1 => 7; 7.9 => 7). DEFAULT=True')

    # run_parser.add_argument('--debug', action='store_true',
    #                         help='More console output')

    run_parser.add_argument('--report', action='store_true',
                            help='Print analysis report')



    # clean ppl
    clean_parser = subparser.add_parser('clean', help='Delete all generated data (result table included)',
                                        description='Return directory into original state: delete any generated files, '
                                                    'keep only "fasta" or "genome" folder.')

    clean_parser.add_argument('-w', '--work-dir', help='Path to working directory with project. DEFAULT=./')

    params = parser.parse_args()

    if params.command == 'check':
        dependencies = DependenciesSolver()

        if params.base:
            dependencies.check_all('base')
        elif params.exact:
            dependencies.check_all('exact')
        elif params.list:
            dependencies.get_dependencies()
        else:
            dependencies.check_all('base')
        exit_code = 0

    elif params.command == 'clean':
        PROJECT_DIR = Path(params.work_dir if params.work_dir else '.').resolve()
        is_cleaned = False

        paths_to_clean = {'folder with found loci':f'{PROJECT_DIR}/loci',
                          'folder with TRF results': f'{PROJECT_DIR}/trf_res',
                          'folder with VNTR-profiles': f'{PROJECT_DIR}/vntr_prof',
                          'folder with reports': f'{PROJECT_DIR}/REPORT',
                        }

        for path in paths_to_clean:
            if os.path.exists(paths_to_clean[path]):
                is_cleaned = True
                print(f'The {path} has been removed')
                shutil.rmtree(paths_to_clean[path])

        if is_cleaned:
            print(f'The directory {PROJECT_DIR} has been cleaned up.')
        else:
            print(f'Nothing to clean up in {PROJECT_DIR}')

        exit_code = 0

    elif params.command == 'run':
        try:
            PATH_TO_FULL_GENOMES = Path(params.genomes).resolve()
            PRIMERS_TABLE_PATH = Path(params.primers if params.primers else './primers.csv').resolve()
            TRF_PARAMS = params.trf_params if params.trf_params else '2 3 5 80 10 50 500'

            PROJECT_DIR = params.output_dir.resolve() if params.output_dir else PATH_TO_FULL_GENOMES.parent
            

            large_size = params.large_size
            save_dump = params.save_dump
            excel_needed = params.excel_needed
            is_fuzzy = params.fuzzy_search
            threshold =  params.threshold
            is_round = params.round_down_off
            # debug = params.debug
            is_report = params.report


            exit_code = run_pipeline(PATH_TO_FULL_GENOMES, PRIMERS_TABLE_PATH, TRF_PARAMS,
                                     PROJECT_DIR, large_size, save_dump, excel_needed, is_fuzzy, threshold,
                                     is_round, is_report, ARTICLE_INFO)
        except TypeError as e:
            print(e)
            print('Please, specify at list path to folder with genomes (-g)')
            exit_code = 1
        except FileNotFoundError as err:
            print(f'{err}')
            exit_code = 1

    return exit_code

if __name__ == '__main__':
    main()
