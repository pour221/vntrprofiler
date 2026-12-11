![Python]([https://img.shields.io/badge/Python-3.10-3776AB?logo=python&logoColor=white](https://img.shields.io/badge/Python-3.10?logo=python&logoColor=white))
![Version]([https://img.shields.io/badge/version-0.9.0-blue](https://img.shields.io/badge/version-0.8.9-blue))
![Platform]([https://img.shields.io/badge/platform-Linux-blue?logo=linux](https://img.shields.io/badge/platform-Linux-blue?logo=linux))
![TRF]([https://img.shields.io/badge/TRF-4.09-blue](https://img.shields.io/badge/TRF-4.09-blue))

# Synopsis
vntrprofiler is an automated pipeline designed to perform multilocus variable number tandem repeat analysis (MLVA) using whole-genome sequencing data. The pipeline performs primer-based VNTR locus identification, tandem repeat detection, repeat copy number determination, and VNTR profile generation. 
___
# Requirement
#### Python packages:
- numpy>=2.2
- pandas>=2.2
- tqdm>=4.67
- beautifulsoup4>=4.13
- openpyxl>=3.1
- lxml>=6.0
- RapidFuzz>=3.0
- biopython>=1.85
#### External tool:
[Tandem Repeats Finder v4.09](https://github.com/Benson-Genomics-Lab/TRF)
#### Input files
1. Genomes in [fasta format](https://en.wikipedia.org/wiki/FASTA_format])
2. Primers table in csv or xlsx format, like this:

| locus_name | forward_primer | reverse_primer |
|------------|----------------|----------------|
| locus_1    | ACGCAGCAGC     | CGCAGCGAC      |
| locus_2    | CCGACGACGA     | GGCTATACGTAA   |



# Quick start
1. Check dependencies:
```
$ vntrprofiler check 
```
2. Start analysis:
```
$ vntrprofiler run -g /path/to/genomes/folder -p /path/to/primers/table.xlsx
```
3. Remove all results from working directory:
```
$ vntrprofiler clean -w /path/to/working/dir
```
You also can use `--help`:
```
$ vntrprofiler -h
$ vntrprofiler check -h
$ vntrprofiler run -h
$ vntrprofiler clean -h
```

---
# Installation (recommended)
To install the pipeline you need unzip archive and install it with pip. We strongly recommend to use virtual environments (venv, conda, etc.)
0. Create virtual environments
``` venv
$ mkdir vntrprofiler
$ cd vntrprofiler
$ python -m venv env
$ . env/bin/activate

```
or
``` conda
$ conda create -n vntrprofiler
$ conda activate vntrprofiler
```
1. Install. You need to open pipeline folder (with `setup.py` file) and run pip to install:
```
(env) $ tar -xvzf vntrprofiler_vX.X.X.tar.gz # change X with current version
(env) $ cd vntrprofiler
(env) $ ls
setup.py vntrprofiler README.md
(env) $ pip install -e .
```
Before `pip install -e .`  make sure you see `setup.py` and `vntrprofiler` folder

# Without installation
You can use pipeline without installation:
```
$ python ./vntrprofiler/cli.py -h
```
Note: it make cause some troubles with dependecies.  
---
## Output files
vntrprofiler generates the following output directories:

| Directory    | Description                                                       |
| ------------ | ----------------------------------------------------------------- |
| `loci/`      | Extracted VNTR locus sequences in FASTA format.                   |
| `trf_res/`   | Tandem Repeats Finder output files.                               |
| `vntr_prof/` | Generated VNTR profiles and associated results.                   |
| `REPORT/`    | Analysis reports generated when the `--report` option is enabled. |
`vntr_prof/vntr_profiles.csv` - primary result of pipeline workflow, consists with VNTR-profiles, which represented by repeat copy numbers at individual loci. 
Example of `vntr_profiles.csv`:

| Genome     | locus_1 | locus_2 | locus_3 | locus_4 |
| ---------- | ------: | ------: | ------: | ------: |
| Genome_001 |       4 |       7 |      12 |       3 |
| Genome_002 |       5 |       7 |      10 |       3 |
| Genome_003 |       4 |       9 |      12 |       2 |
| Genome_004 |       6 |       7 |      11 |       4 |
Additional output files can be generated using the `--save_dump` (add raw data to output, *defore* canonical repeat-unit size selection step), `--excel_needed` (add output in `*.xsls` format), and `--report` (add some analysis information) options.

---
# Usage
Pipeline has three main command and several subcommands. 
## Check
The first command is `check`. This command is intended to check dependencies. And has three subcommands:
	`-b, --base` - base check. It checks packages to minor version (X.X). It is recommended and using by default.
	`-e, --exact` - exact check. It checks packages to patch version (X.X.X). Use it if base check pass but it still not work.
	`-l, --list` - does nothing just printing a list with dependencies.
If you run just `vntrprofiler check` it is equal `-b`
### Examples
Base check:
```
$ vntrprofiler check 
or
$ vntrprofiler check -b
```
Exact check:
```
$ vntrprofiler check -e
```
Just printing dependencies:
```
$ vntrprofiler check -l
```

## Run
The second and the main command is `run`. This command is intended to run main pipeline algorithm. 

`-p, --primers` - path to table with primers. Both .csv and .xlsx are allowed. By default, it is `./primers.csv`, so if you start pipeline from your project directory you can pass this parameter. A table example was given above.

`-g, --genomes` - path to folder with genomes in fasta format (.fasta or .fna file extensions). It is required parameter. 

`-o, --output-dir` - path to output directory. The directory must not contain files from a previous analysis.

`-d, --save_dump` -  Specify if you need dump file which include all detected repeat sizes and all copy number variation

`-e, --excel_needed` - Specify if you need .xlsx file. If using with `-d` dump file will be also presented as .xlsx

`-l, -large_size` - defines what is considered a large contig. By default, large contigs are more than 10000 bp. Using in `--report`.

`-fs, --fuzzy_search` - Turn on fuzzy search. Specify if you expect some difference in primers. Pay attention: it uses a sliding window, so it increases **work time hundred times**.

`-t, --threshold` - Percentage of similarity threshold for `--fuzzy_search`. 

`-r, --round_down_off` - by default copy number round down (7.1 => 7; 7.9 => 7). Specify if you want turn off.

`-trf, --trf_params` - Params for TandemRepeatFinder. Should be in quotes (''). DEFAULT="2 3 5 80 10 50 500". For more information: https://github.com/Benson-Genomics-Lab/TRF

`--report` - print report into console. Create REPORT folder and store report tables there.

```
$ vntrprofiler run -h
usage: vntrprofiler 0.8.8 run [-h] [-p PRIMERS] [-g GENOMES] [-trf TRF_PARAMS] [-d] [-e] [-l LARGE_SIZE] [-fs] [-t THRESHOLD] [-r] [--report]

options:
  -h, --help            show this help message and exit
  -p PRIMERS, --primers PRIMERS
                        Path to table (.csv or .xlsx) with primers. DEFAULT=./primers.csv
  -g GENOMES, --genomes GENOMES
                        Path to folder with genomes in fasta format (.fasta or .fna)
  -o OUTPUT_DIR, --output-dir OUTPUT_DIR
						Directory for analysis outputs
  -trf TRF_PARAMS, --trf_params TRF_PARAMS
                        Params for TandemRepeatFinder. Should be in '' DEFAULT="2 3 5 80 10 50 500"
  -d, --save_dump       Specify if you need dump file with repeat size and all copy number variation
  -l LARGE_SIZE, --large_size LARGE_SIZE
  		       Sets the size of a locus that will be considered too large. 
  		       Needed for report generation. DEFAULT=10000
  -e, --excel_needed    Specify if you need additional .xlsx file. Could be use with --save-dump
  -fs, --fuzzy_search   Turn on fuzzy search
  -t THRESHOLD, --threshold THRESHOLD
                        Threshold for fuzzy search
  -r, --round_down_off  round down copy number (7.1 => 7; 7.9 => 7). DEFAULT=True
  --report                print report into console. Create REPORT folder and store reports table there
```
### Examples
Basic usage:
```
$ vntrprofiler run -g /path/to/folder/with/genomes -p /path/to/primers/table.xlsx
```
If you need to save results in excel format (.xlsx):
```
$ vntrprofiler run -g /path/to/folder/with/genomes -p /path/to/primers/table.xlsx -e
```
If you need to save dump results too:
```
$ vntrprofiler run -g /path/to/folder/with/genomes -p /path/to/primers/table.xlsx -e -d
```
If you expect differences in primers with 80% of similarity or more, do not want to round down copy number, want to specify another trf params and want analysis report:
```
$ vntrprofiler run -g /path/to/folder/with/genomes -p /path/to/primers/table.xlsx -fs -t 80 -r -trf '2 5 7 80 10 50 2000' --report
```

## Clean
The third command. This command is intended to remove all output files which generated by this pipeline. By default search and remove `loci`, `trf_res`, `vntr_prof` and `REPORT` folders from current directory (`./`). It could be specify `-w` to change directory to clean.
	
`-w, --work_dir` - `/path/to/project/directory`

### Examples
Clean current directory:
```
$ vntrprofiler clean
```
Clean another directory:
```
$ vntrprofiler clean -w /path/to/project/directory
```
___
## Citation
>Full citation details will be added upon publication.

If you use vntrprofiler in your research, please cite the following publication:
> Systematic evaluation of VNTR loci as predictive features for *Yersinia pestis* strains in machine learning approaches.

vntrprofiler relies on Tandem Repeats Finder. Please also cite the original TRF publication:
> Benson, G. Tandem repeats finder: a program to analyze DNA sequences. *Nucleic Acids Research*  1999, 27(2), 573–580.
### Software registration
vntrprofiler is officially registered as a computer software. 
Registration number: **2026698571**
