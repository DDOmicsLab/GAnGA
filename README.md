<img width="1247" height="477" alt="image" src="https://github.com/user-attachments/assets/f4cf242c-3919-4bf3-9eb7-5d50ec350f48" />


**GAnGA** (Genome Assembly and Genome Analysis) is an automated, open-source command-line pipeline built with [Snakemake](https://snakemake.github.io/) for assembling and annotating bacterial whole-genome sequencing (WGS) data. It needs little manual work, installs with a few commands, and analyses many genomes in one run.

The pipeline performs:
- Preprocessing of raw reads
- _De novo_ assembly and polishing
- Quality analysis of draft genomes
- Gene prediction
- Taxonomic and functional annotation (resistance, virulence, mobile elements, prophages, secretion systems, biosynthetic gene clusters)

GAnGA supports:
- Paired-end short reads, single-end long reads, and hybrid data
- Illumina, Oxford Nanopore and PacBio platforms
- Any number of genomes in one run

Each run ends with a report for every genome and a cohort report for the whole run, both as an interactive HTML site and as a PDF (see [The GAnGA report](#the-ganga-report)).

## Contents
- [What changed in v2.1](#what-changed-in-v21)
- [System requirements](#system-requirements)
- [Installation on Linux](#installation-on-linux)
- [Installation on Apple Silicon Macs](#installation-on-apple-silicon-macs)
- [Usage](#usage)
- [The GAnGA report](#the-ganga-report)
- [Troubleshooting](#troubleshooting)
- [List of tools used in GAnGA](#list-of-tools-used-in-ganga)

## What changed in v2.1

The previous release is kept as tag `v2.0.0`. Version 2.1 fixes problems found while installing and testing GAnGA on two Linux servers and on an Apple Silicon Mac. All three workflows (short, long, hybrid) were run to the end on the [Unicycler sample data](https://github.com/rrwick/Unicycler/tree/main/sample_data) after these fixes.

Fixes in the pipeline (all systems):
- Hybrid mode stopped with a `KeyError` because a comma was missing in the hybrid `qc` targets of the `Snakefile`.
- `scripts/check_quality.py` refused `--tool pocp` and `--tool ezaai`, although it has parsers for both, so the POCP and EzAAI quality checks failed.
- The HTML report opened without styles and its chapter links were dead, because only `_site/index.html` was copied out of the Quarto site. The whole site is now moved into the report folder.
- The file manifest in the report showed raw `<a href=...>` text instead of links.
- CheckM2 refused to write into an existing output folder when a run was repeated. `config.yaml` now passes `--force`.
- `config.yaml` had personal paths and seven modules switched off. It now has placeholder paths and all modules on.

Fixes in the setup (all systems):
- POCP setup used the database folder instead of the tools folder and pointed to the wrong conda folder.
- CheckM2 setup stopped at a bare `sha256sum` line when the database was missing, and CheckM2's own downloader gives Zenodo only 15 seconds. Setup now falls back to `curl` with resume and checksum checks, and moves an incomplete download aside.
- The VFDB server often refuses scripted downloads. You can now download the file in a browser and give its path as `vfdb_download_path`. The current VFDB file also contains one non-UTF-8 byte that crashed PanViTa; setup converts it.
- The BacMet server refuses scripted downloads (HTTP 403). PanViTa setup used to finish without BacMet, and PanViTa then tried the download again at the start of every run. Setup now stops with a message; download the two BacMet files in a browser, put them in one folder and give its path as `bacmet_download_dir`.
- Three tool environments worked only because of packages in `~/.local`, so they broke with `PYTHONNOUSERSITE=1` or on a clean account: RGI (`envs/probiopred.yaml`) lacked `python-dateutil`, `tzdata` and `seaborn`; Phigaro (`envs/phigaro.yaml`) lacked `pyyaml` (conda) and `numpy<2`, `pandas`, `biopython` and `six` (pip; as conda packages they pull the environment back to Python 3.6); antiSMASH (`envs/antismash.yaml`) lacked `moods`. They are now listed.
- PanViTa installs `basemap` with `pip install --user` when it is missing, which put numpy 2 into `~/.local` and broke other Python 3.10 tools. `basemap` is now in `envs/panvita.yaml`.
- The LaTeX (TinyTeX and texlive) installation is gone. Reports use Typst, which comes with Quarto in the report environment.
- `envs_snakefile` now also builds the report environment, so the first run does not stop to build it.

Apple Silicon support is new in v2.1. See [Installation on Apple Silicon Macs](#installation-on-apple-silicon-macs) and [macos/apple_silicon/README.md](macos/apple_silicon/README.md) for the Mac-only fixes.

## System requirements

GAnGA sets the threads and memory of every tool to fit the computer at the start of each run (see [Computing resources](#computing-resources)), so it no longer needs a large fixed number of cores.

| | Minimum | Recommended |
|---|---|---|
| CPU | 4 cores | 8 cores or more |
| Memory | 16 GB (a capped test run peaked at 8.6 GB) | 32 GB |
| Free disk | 150 GB | 200 GB or more |
| Internet | needed for setup only | a fast, stable connection (the databases are about 85 GB) |

Disk space measured on a finished installation:

| Item | Size |
|---|---|
| Databases (Bakta full 72 GB, antiSMASH 9.4 GB, CheckM2 3.1 GB, Phigaro 1.6 GB, PanViTa) | about 86 GB |
| Tools (RGI and CARD 12 GB, POCP 4.6 GB, mobileOG-db 1.6 GB, MacSyFinder models) | about 18 GB |
| Conda environments (main environment and one per tool) | about 30 GB |
| Results | about 100 to 200 MB per genome |

Measured run times are in [Benchmarks](#benchmarks).

Operating systems:
- Linux x86_64 (tested on a 128-core server and a 96-core workstation)
- macOS on Apple Silicon (M1 to M4), tested on macOS 27 with an M4
- macOS on Intel: instructions are being prepared and will be added in a later release

## Installation on Linux

Approximate times are for a server with a good connection. The database step depends almost entirely on download speed.

| Step | Time |
|---|---|
| 1. Prerequisites | 5 to 15 min |
| 2. Clone GAnGA | under 1 min |
| 3. Main environment | 3 to 10 min |
| 4. Tool environments | 10 to 20 min |
| 5. Tools | 10 to 15 min |
| 6. Databases | 2 to 6 h |

### 1. Prerequisites

**Miniconda.** Skip this if `conda --version` already works.
```bash
mkdir -p ~/miniconda3
wget https://repo.anaconda.com/miniconda/Miniconda3-latest-Linux-x86_64.sh -O ~/miniconda3/miniconda.sh
bash ~/miniconda3/miniconda.sh -b -u -p ~/miniconda3
~/miniconda3/bin/conda init bash
# close and reopen the terminal
conda update -n base -c conda-forge conda -y
```

**Channels.** Add them in this order, so that `conda-forge` ends up first, and accept the Terms of Service of the Anaconda channels (several tool environments list `defaults`):
```bash
conda config --add channels https://repo.anaconda.com/pkgs/r
conda config --add channels https://repo.anaconda.com/pkgs/main
conda config --add channels defaults
conda config --add channels bioconda
conda config --add channels conda-forge
conda tos accept --override-channels --channel https://repo.anaconda.com/pkgs/main
conda tos accept --override-channels --channel https://repo.anaconda.com/pkgs/r
conda config --set channel_priority flexible
conda config --show channels      # conda-forge, bioconda, defaults, .../pkgs/main, .../pkgs/r
```
Strict channel priority breaks the POCP setup, so keep it flexible.

**The libmamba solver.** Recent conda versions use it already. On older versions it cuts environment solving from more than 30 minutes to about 2:
```bash
conda config --set solver libmamba
```

**System packages** (Ubuntu or Debian; needs `sudo`). They let R and Python packages build where no binary is available:
```bash
sudo apt-get update
sudo apt-get install -y git wget curl unzip build-essential cmake gfortran pkg-config \
  libbz2-dev liblzma-dev libpcre2-dev libcurl4-openssl-dev libcairo2-dev libtiff5-dev \
  libreadline-dev libxml2-dev libharfbuzz-dev libfribidi-dev libglpk-dev libgsl-dev \
  libgmp-dev libmpc-dev libudunits2-dev libgdal-dev libmagick++-dev libfreetype6-dev \
  libpng-dev libjpeg-dev
```
LaTeX, pandoc and a system-wide Quarto are no longer needed.

**Two files you download by hand:**
- mobileOG-db (required): on the [mobileOG-db download page](https://mobileogdb.flsi.cloud.vt.edu/entries/database_download), open the `Beatrix 1.6 v1 Current Version` tab and click `Download All Data`. Keep the zip file (`beatrix-1-6_v1_all.zip`).
- VFDB (only if the setup reports that the VFDB download was refused): open http://www.mgc.ac.cn/VFs/Down/VFDB_setA_pro.fas.gz in a web browser and save the file.

### 2. Clone GAnGA

Choose a location with enough free space.
```bash
git clone https://github.com/DDOmicsLab/GAnGA.git
cd GAnGA
```
To install the earlier release instead, add `--branch v2.0.0` to the clone command.

### 3. Main environment
```bash
export PYTHONNOUSERSITE=1          # ignore packages in ~/.local; add this line to ~/.bashrc
conda env create -f environment.yaml -n ganga
conda activate ganga
```

### 4. Tool environments
```bash
cp snakefiles/envs_snakefile ./
snakemake -s envs_snakefile --use-conda --cores 8
rm envs_snakefile
```

### 5. Tools

Edit `configfiles/setup_config.yaml`:
```yaml
parameters:
  path_to_db_dir: "/path/to/GAnGA_resources"      # databases, about 86 GB
  path_to_tools_dir: "/path/to/GAnGA_resources"   # tools, about 18 GB
  mobileog_db_download_path: "/path/to/beatrix-1-6_v1_all.zip"
  vfdb_download_path: ""                          # optional: path to VFDB_setA_pro.fas.gz from a browser
  bacmet_download_dir: ""                         # optional: folder with the two BacMet files from a browser
```
Then:
```bash
cp configfiles/setup_config.yaml snakefiles/tools_snakefile ./
snakemake -s tools_snakefile --configfile setup_config.yaml --use-conda --cores 8
```

### 6. Databases
```bash
cp snakefiles/db_snakefile ./
snakemake -s db_snakefile --configfile setup_config.yaml --use-conda --cores 8 --restart-times 1
mv setup_config.yaml configfiles/
rm tools_snakefile db_snakefile
```
If a download stops, run the same command again. Snakemake resumes from where it stopped. For long downloads over SSH, use `screen` or `tmux` so that a dropped connection does not stop the setup.

## Installation on Apple Silicon Macs

GAnGA runs on Apple Silicon (M1 to M4) through Rosetta 2. Several tools GAnGA needs (tbl2asn for Prokka, mafft, circos) have no native Apple Silicon conda builds, so GAnGA uses the Intel (osx-64) builds, which Rosetta 2 runs. A script in `macos/apple_silicon/` does every step and applies the Mac fixes. Your global conda settings (`~/.condarc`) are not changed.

Times were measured on an Apple M4 iMac (10 cores, 32 GB):

| Step | Command | Time |
|---|---|---|
| 1. Prerequisites | see below | 10 to 20 min |
| 2. Clone and check | `install.sh check` | 1 min |
| 3. Main environment | `install.sh main` | 3 min |
| 4. Tool environments | `install.sh envs` | 12 min |
| 5. Tools | `install.sh tools` | 12 min |
| 6. Databases | `install.sh databases` | 1.5 h at 7 MB/s, about 6 h at 2 MB/s |

### 1. Prerequisites

**Rosetta 2:**
```bash
softwareupdate --install-rosetta --agree-to-license
```

**Apple command line tools** (they provide git):
```bash
xcode-select --install
```

**Miniconda for Apple Silicon** (the arm64 installer). Skip this if `conda --version` already works.
```bash
mkdir -p ~/miniconda3
curl -L https://repo.anaconda.com/miniconda/Miniconda3-latest-MacOSX-arm64.sh -o ~/miniconda3/miniconda.sh
bash ~/miniconda3/miniconda.sh -b -u -p ~/miniconda3
~/miniconda3/bin/conda init zsh
# close and reopen the terminal
```
Channels and solver settings are not needed here. The script sets them for itself.

GAnGA was tested on the Mac with conda 25.7.0. Conda 26.1 failed to install the antiSMASH environment there (the antiSMASH post-link script stopped at a compiler check). If `conda --version` shows 26 or later and the `envs` step fails on antiSMASH, go back to 25.7.0:
```bash
conda install -n base -c conda-forge conda=25.7.0
```

**Two files you download by hand** into `~/Downloads`:
- mobileOG-db (required): on the [mobileOG-db download page](https://mobileogdb.flsi.cloud.vt.edu/entries/database_download), open the `Beatrix 1.6 v1 Current Version` tab and click `Download All Data` (`beatrix-1-6_v1_all.zip`).
- VFDB (recommended on a Mac): open http://www.mgc.ac.cn/VFs/Down/VFDB_setA_pro.fas.gz in a web browser.

### 2. to 6. Install
```bash
git clone https://github.com/DDOmicsLab/GAnGA.git
cd GAnGA
bash macos/apple_silicon/install.sh check
bash macos/apple_silicon/install.sh main
bash macos/apple_silicon/install.sh envs
bash macos/apple_silicon/install.sh tools
bash macos/apple_silicon/install.sh databases
```
Tools and databases go to `~/GAnGA_resources`. To use another place (an external disk, for example), put `RES_DIR=/Volumes/Data/GAnGA_resources` in front of the `tools` and `databases` commands. If the downloaded files are not in `~/Downloads`, set `MOBILEOG_ZIP=...` and `VFDB_GZ=...` the same way. Each step can be run again; it resumes where it stopped. Logs are kept in `logs/macos_install/`. The scripts keep the Mac awake while they run.

The script copies the macOS environment files into `envs/`, so `git status` shows them as changed. `git checkout envs/` restores the Linux files.

## Usage

You need two things for each genome: the raw reads and a complete reference genome in FASTA format (`.fasta`). If you do not know the reference genome, see [Finding the reference genome](#finding-the-reference-genome).

### 1. Edit config.yaml

All three workflows use the same `Snakefile` and `config.yaml`. Set the output folder, the resource folders from the setup, the genomes and the workflow type:
```yaml
outdir: "/path/to/results"
path_to_db_dir: "/path/to/GAnGA_resources"
path_to_tools_dir: "/path/to/GAnGA_resources"

samples:
  Genome_1:
    R1: "/path/to/Genome_1_R1.fastq.gz"     # short and hybrid
    R2: "/path/to/Genome_1_R2.fastq.gz"     # short and hybrid
    L1: "/path/to/Genome_1_long.fastq.gz"   # long and hybrid
    genus: "Escherichia"
    species: "coli"
    reference_fasta: "/path/to/Genome_1_reference.fasta"

workflow: "hybrid"     # "short", "long" or "hybrid"
```
For long and hybrid data, also check `sequencing_type` under `Flye` (`--nano-raw`, `--nano-corr`, `--pacbio-raw`, ...) and `ax` under `Minimap2` (`map-ont` or `map-pb`).

`preset` selects groups of modules (default `full`), and `disabled_modules` switches single modules off. The `quality_thresholds` block sets the limits at which a genome is stopped after assembly (N50, completeness, contamination, ANI and others).

### 2. Run

Linux:
```bash
conda activate ganga
export PYTHONNOUSERSITE=1
snakemake --use-conda --cores all -n     # dry run: lists the jobs
snakemake --use-conda --cores all
```

Apple Silicon Mac:
```bash
bash macos/apple_silicon/run.sh -n       # dry run
bash macos/apple_silicon/run.sh
```

### Computing resources

At the start of each run GAnGA detects the CPU threads and free memory, including limits set by Docker, cgroups or a job scheduler (SLURM, PBS, SGE or LSF). It keeps 2 threads and 2 GB of memory free for the system and sets the threads and memory of every tool to fit. It also lowers Snakemake's `--cores` if needed, so `--cores all` is safe. To see what GAnGA will use:
```bash
python scripts/ganga_resources.py --config config.yaml
```
The `resources` block of `config.yaml` changes this. Raise `reserve_threads` or `reserve_memory_gb` to keep more of the computer free, or set `max_threads` or `max_memory_gb` to cap GAnGA on a shared computer. A number in place of any `threads: auto` is used as an upper limit for that tool.

### Benchmarks

Wall-clock time with all modules on, measured on an Apple M4 iMac (10 cores, 32 GB; GAnGA used 8 threads and 30 GB):

| Data | Short | Long | Hybrid |
|---|---|---|---|
| 1 genome: Unicycler synthetic _Shigella_ | 5 min | 5 min | 5 min |
| 3 genomes together: Unicycler _H. pylori_, _N. gonorrhoeae_, _S. pyogenes_ | 99 min | 78 min | 77 min |

In the 3-genome runs the jobs added up to 90 to 120 minutes of run time, about 30 to 40 minutes per genome. Unicycler (short reads), antiSMASH, Bakta and the report rendering took the most time.

To check the minimum requirements, the same computer ran hybrid mode on all four sample genomes with GAnGA capped at 4 threads and 14 GB (`max_threads: 4`, `max_memory_gb: 14`). The run took about 100 minutes. All GAnGA processes together never used more than 8.6 GB of memory; the largest single programs were Flye (8.5 GB) and DIAMOND (8.4 GB, inside Bakta and CheckM2). Larger genomes than these (1.7 to 4.8 Mb) need more memory for assembly.

To measure a run on your own computer, start it through `scripts/monitor_resources.py`. It writes the wall time, the peak memory and the CPU use of every program:
```bash
python scripts/monitor_resources.py --out bench/my_run -- snakemake --use-conda --cores all
```

### Finding the reference genome

<details>
  <summary>Extract the 16S rRNA gene and search it with BLAST</summary>

1. Copy the 16S snakefile and its config:
```bash
cp snakefiles/16S_snakefile configfiles/16S_config.yaml ./
```
2. Set the output folder and the reads in `16S_config.yaml`:
```yaml
outdir: "/path/to/output"
samples:
  Genome_1:
    R1: "/path/to/R1.fastq.gz"
    R2: "/path/to/R2.fastq.gz"
```
3. Run it:
```bash
snakemake -s 16S_snakefile --configfile 16S_config.yaml --use-conda --cores 8
```
For long reads, use `16S_longsnakefile` and `16S_longconfig.yaml`. The 16S sequence is in `11_barrnap/{genome}_rrna.fa` in the output folder.

4. Search it with blastn at [NCBI BLAST](https://blast.ncbi.nlm.nih.gov/Blast.cgi?PROGRAM=blastn&PAGE_TYPE=BlastSearch&LINK_LOC=blasthome) or [NCBI Microbial Genomes](https://blast.ncbi.nlm.nih.gov/Blast.cgi?PAGE_TYPE=BlastSearch&BLAST_SPEC=MicrobialGenomes), then download a complete genome of the best hit in FASTA format.
</details>

For a step-by-step example, see the [GAnGA tutorial](tutorial/tutorial.md).

## The GAnGA report

Every run writes one report per genome (`{outdir}/{genome}/19_report/`) and a cohort report for all genomes (`{outdir}/GAnGA_report/`). Each is an HTML site with interactive tables and figures, plus a PDF of the same content.

Chapters of the genome report:
1. Reads and input quality: read counts, lengths and quality before and after trimming
2. Assembly and polishing: QUAST, CheckM2 and polishing statistics
3. Taxonomy and genomic relatedness: FastANI, POCP and EzAAI against the reference, MLST, rRNA genes (Barrnap)
4. Gene prediction and functional annotation: Bakta genes and functional (COG) classes
5. Resistome and virulome: RGI (CARD) and PanViTa (VFDB, BacMet)
6. Mobilome and defence: mobileOG-db, Phigaro prophages, CRISPR-Cas
7. Secretion systems and appendages: MacSyFinder
8. Biosynthetic gene clusters: antiSMASH
9. Integrated genome view: an interactive track of all findings along each contig
10. to 13. Cohort comparison, figure gallery, file manifest (a link to every result file), and methods with tool versions

Pages from the PDF report of _H. pylori_ (Unicycler sample data, hybrid mode, run with the other three sample genomes). The whole report is in [docs/example_report/H_pylori_hybrid_report.pdf](docs/example_report/H_pylori_hybrid_report.pdf).

<table>
<tr>
<td><img src="docs/example_report/page_01_overview.png" width="400" alt="Overview: genome identity card and NCBI quality verdict"></td>
<td><img src="docs/example_report/page_02_resistome.png" width="400" alt="Resistome: resistance determinants by drug class and mechanism"></td>
</tr>
<tr>
<td align="center">Overview: genome identity card and quality verdict</td>
<td align="center">Resistome: resistance genes by drug class and mechanism</td>
</tr>
<tr>
<td><img src="docs/example_report/page_03_genome_view.png" width="400" alt="Integrated genome view: contig atlas and features per contig"></td>
<td><img src="docs/example_report/page_04_cohort.png" width="400" alt="Cohort comparison: assembly and completeness statistics of four genomes"></td>
</tr>
<tr>
<td align="center">Integrated genome view: what each contig carries</td>
<td align="center">Cohort comparison of the four genomes in the run</td>
</tr>
</table>

Open `index.html` (or `{genome}_report.html`) in a web browser. The interactive genome view in chapter 9 needs a local web server, because browsers block its scripts on `file://` pages:
```bash
cd /path/to/results && python3 -m http.server 8765
# then open http://localhost:8765 in the browser
```
The PDF (`{genome}_report.pdf`) needs nothing extra.

## Troubleshooting

| Problem | Fix |
|---|---|
| A download stops (Bakta, CheckM2, antiSMASH, CARD) | Run the same setup command again; it resumes. |
| VFDB download refused (HTTP 403 or an HTML page) | Download VFDB_setA_pro.fas.gz in a browser, set `vfdb_download_path`, run the database step again. |
| The mobileOG-db website is down (HTTP 503) | Get `beatrix-1-6_v1_all.zip` from a colleague's earlier download; the file is the same. |
| BacMet download refused (HTTP 403) | Download `BacMet2_EXP_database.fasta` and `BacMet2_EXP.753.mapping.txt` from http://bacmet.biomedicine.gu.se/download/ in a browser, put both in one folder, set `bacmet_download_dir`, run the database step again. |
| CARD or BacMet servers return errors (HTTP 500) | These servers have outages; try again later. |
| Conda takes more than 30 min to solve an environment | `conda config --set solver libmamba` |
| conda reports a broken repodata or JSON file | `conda clean --index-cache -y`, then repeat the command. |
| Behind an institutional proxy | Set `http_proxy` and `https_proxy` in `~/.bashrc` (also read by non-interactive shells) and point conda to the institution's CA certificate (`conda config --set ssl_verify /path/to/ca.pem`). |
| `numpy` errors, or CheckM2 or antiSMASH fail on import | Packages in `~/.local` are leaking in: `export PYTHONNOUSERSITE=1`. |
| CheckM2 says the output folder must be empty | Keep `--force` in `checkm: options` in `config.yaml`. |
| Mac: "xcrun: error: unable to load libxcrun ... need 'x86_64'" | Harmless; nothing in a run compiles code. `ganga_macos.sh` sets `SDKROOT` to stop it. |
| Mac: antiSMASH environment fails with "This cross-compiler package contains no program" | Seen with conda 26.1. Use conda 25.7.0 (see Apple Silicon prerequisites). |

Known limits in v2.1:
- The tool versions in the report captions show "(version not recorded)"; the methods chapter lists the environments instead.
- The biosynthetic gene cluster figure tab is empty, without a message, when antiSMASH finds no cluster.
- The cohort report shows the first genome's chapters plus the cohort comparison. Every genome report already contains the same cohort comparison chapter, so for now read the genome reports and use the cohort report for the comparison only.

## List of tools used in GAnGA
* [FastQC](https://github.com/s-andrews/FastQC)
* [Trimmomatic](https://github.com/timflutre/trimmomatic)
* [Unicycler](https://github.com/rrwick/Unicycler)
* [CheckM2](https://github.com/chklovski/CheckM2)
* [QUAST](https://github.com/ablab/quast)
* [FastANI](https://github.com/ParBLiSS/FastANI)
* [pocp](https://github.com/hoelzer/pocp)
* [EzAAI](https://github.com/endixk/ezaai)
* [RagTag](https://github.com/malonge/RagTag)
* [BWA](https://github.com/lh3/bwa)
* [Pilon](https://github.com/broadinstitute/pilon)
* [Barrnap](https://github.com/tseemann/barrnap)
* [Prodigal](https://github.com/hyattpd/Prodigal)
* [Bakta](https://github.com/oschwengers/bakta)
* [RGI](https://github.com/arpcard/rgi)
* [Phigaro](https://github.com/bobeobibo/phigaro)
* [mlst](https://github.com/tseemann/mlst)
* [mobileOG](https://github.com/clb21565/mobileOG-db)
* [CRISPRcasIdentifier](https://github.com/BackofenLab/CRISPRcasIdentifier)
* [PanViTa](https://github.com/dlnrodrigues/panvita)
* [antiSMASH](https://docs.antismash.secondarymetabolites.org/)
* [GenoVi](https://github.com/robotoD/GenoVi)
* [chopper](https://github.com/wdecoster/chopper)
* [Flye](https://github.com/mikolmogorov/Flye)
* [Minimap2](https://github.com/lh3/minimap2)
* [Racon](https://github.com/isovic/racon)
* [Quarto](https://quarto.org/)
