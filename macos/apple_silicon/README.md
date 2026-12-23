# GAnGA on Apple Silicon Macs

The installation steps are in the main [README](../../README.md#installation-on-apple-silicon-macs). This page explains what the files here do and why the Mac needs them.

## Files

| File | Purpose |
|---|---|
| `install.sh` | Installs GAnGA step by step: `check`, `main`, `envs`, `tools`, `databases`, `fixes`, or `all`. |
| `run.sh` | Runs GAnGA with `config.yaml`; extra arguments go to Snakemake (`-n` for a dry run). |
| `ganga_macos.sh` | `source` it to get the GAnGA settings and the `ganga` environment in the current terminal, for example to run Snakemake by hand. |
| `environment.yaml` | The main `ganga` environment for macOS. |
| `envs/` | The macOS version of every tool environment in `../../envs/`. |

## How it works

All tools are Intel (osx-64) conda builds that Rosetta 2 runs. Native Apple Silicon (osx-arm64) builds were checked first, but tbl2asn (needed by Prokka), mafft, circos and r-fastqcr have none. The scripts set `CONDA_SUBDIR=osx-64` and the channels for themselves only, and the `ganga` environment is pinned to osx-64 so that later installs into it stay Intel builds. `~/.condarc` is not changed.

## macOS problems and their fixes

| Problem on the Mac | Fix |
|---|---|
| Apple's command line tools cannot compile x86_64 code under Rosetta, so pip packages with C code fail to build. | Those packages come from conda; `PIP_PREFER_BINARY=1` for the rest. |
| Apple's `/usr/bin/git` fails when started from an Intel process. | conda `git` in the environments that call git. |
| macOS `/bin/bash` is version 3.2 and does not know `&>>`; Snakemake uses the first `bash` on the PATH. | conda `bash` in the `ganga` environment. |
| The BSD `sha256sum` rejects `--status`, so the setup thought the Bakta database was damaged and downloaded all 39 GB again. | GNU `coreutils` in the setup environments. |
| conda-forge OpenJDK on macOS has no `bin/java`, so `java` started Apple's stub. | The Trimmomatic rules call `$JAVA_HOME/bin/java`. |
| macOS starts Python subprocesses with `spawn`; CheckM2 needs `fork`. | `install.sh fixes` makes `fork` the default in the CheckM2 environment. |
| PanViTa downloads a Linux DIAMOND binary. | Its `Dependences/diamond` points to the DIAMOND in the PanViTa environment. |
| GenoVi needs Cairo to write its PNG map. | `cairo` in `envs/genovi.yaml`. |
| Bakta 1.9.4 breaks with newer pyhmmer and pyrodigal. | `pyhmmer=0.10.14` and `pyrodigal=3.5.1` pinned, as on Linux. |
| Packages that PanViTa installs with `pip --user` land in `~/.local` and break other Python 3.10 tools. | `PYTHONNOUSERSITE=1`; `basemap` is in the PanViTa environment so it no longer installs anything. |

`run.sh` calls `install.sh fixes` before every run, because Snakemake builds a fresh environment whenever an environment file changes.

## Tested on

Apple M4 iMac (10 cores, 32 GB RAM), macOS 27.3, Miniconda 25.7 (arm64). Short, long and hybrid runs of the Unicycler sample data (synthetic _Shigella_, _H. pylori_, _N. gonorrhoeae_, _S. pyogenes_) finished without errors. Three genomes together took 77 to 99 minutes per mode.
