#!/bin/bash
# GAnGA installer for Apple Silicon Macs (M1, M2, M3, M4).
#
# Run it from the GAnGA folder, one step at a time:
#   bash macos/apple_silicon/install.sh check       # read-only checks of this Mac
#   bash macos/apple_silicon/install.sh main        # main 'ganga' conda environment
#   bash macos/apple_silicon/install.sh envs        # one conda environment per tool
#   bash macos/apple_silicon/install.sh tools       # RGI + CARD, mobileOG-db, MacSyFinder models, POCP, R packages
#   bash macos/apple_silicon/install.sh databases   # CheckM2, Bakta, Phigaro, PanViTa, antiSMASH (about 85 GB)
#   bash macos/apple_silicon/install.sh fixes       # macOS fixes inside the tool environments (also run by envs and run.sh)
# or all of them in order:
#   bash macos/apple_silicon/install.sh all
#
# Every step can be run again. Snakemake resumes downloads and skips finished work.
#
# Settings (environment variables, all optional):
#   RES_DIR       where tools and databases go       (default: ~/GAnGA_resources)
#   MOBILEOG_ZIP  the mobileOG-db zip you downloaded (default: ~/Downloads/beatrix-1-6_v1_all.zip)
#   VFDB_GZ       VFDB_setA_pro.fas.gz from a browser (default: ~/Downloads/VFDB_setA_pro.fas.gz, used if present)
#   CORES         cores for the setup steps          (default: all cores minus 2)
#
# Nothing here changes ~/.condarc. Conda settings are set for this script only.

set -o pipefail   # no 'set -u': conda activation hooks (gfortran) read unset variables
HERE="$(cd "$(dirname "$0")" && pwd)"
GANGA_DIR="$(cd "$HERE/../.." && pwd)"
RES_DIR="${RES_DIR:-$HOME/GAnGA_resources}"
MOBILEOG_ZIP="${MOBILEOG_ZIP:-$HOME/Downloads/beatrix-1-6_v1_all.zip}"
VFDB_GZ="${VFDB_GZ:-$HOME/Downloads/VFDB_setA_pro.fas.gz}"
NCPU="$(sysctl -n hw.ncpu 2>/dev/null || echo 4)"
CORES="${CORES:-$(( NCPU > 3 ? NCPU - 2 : 1 ))}"
LOG_DIR="$GANGA_DIR/logs/macos_install"; mkdir -p "$LOG_DIR"

step() { printf '\n=== [%s] %s\n' "$(date '+%H:%M:%S')" "$1"; }
fail() { echo "STOPPED: $1"; exit 1; }
minutes() { echo "$(( ($(date +%s) - $1) / 60 )) min"; }

conda_on() {
  . "$HERE/ganga_macos.sh" >/dev/null
  command -v conda >/dev/null 2>&1 || fail "conda not found. Install Miniconda first (macos/apple_silicon/README.md)."
}
ganga_on() {
  conda_on
  conda activate ganga 2>/dev/null || fail "conda environment 'ganga' not found. Run: bash macos/apple_silicon/install.sh main"
}
# The folder of the rule environment built from envs/<name>.yaml
# (Snakemake keeps an exact copy of the env file as .snakemake/conda/<hash>.yaml).
env_for() {
  local f
  for f in "$GANGA_DIR"/.snakemake/conda/*.yaml; do
    if [ -f "$f" ] && cmp -s "$f" "$GANGA_DIR/envs/$1.yaml" && [ -d "${f%.yaml}/conda-meta" ]; then
      echo "${f%.yaml}"; return
    fi
  done
}
use_macos_envs() {
  # envs/ gets the macOS env files. The Linux files stay in git: 'git checkout envs/' restores them.
  cp "$HERE"/envs/*.yaml "$GANGA_DIR/envs/"
}

do_check() {
  step "This Mac"
  sw_vers; echo "Architecture: $(uname -m)"
  sysctl -n machdep.cpu.brand_string
  echo "CPU cores: $NCPU   RAM: $(( $(sysctl -n hw.memsize) / 1073741824 )) GB"
  df -h "$HOME" | tail -1
  [ -d "$RES_DIR" ] && df -h "$RES_DIR" | tail -1
  step "Rosetta 2"
  if /usr/bin/arch -x86_64 /usr/bin/true 2>/dev/null; then echo "OK: installed"
  else echo "MISSING: run  softwareupdate --install-rosetta --agree-to-license"; fi
  step "Apple command line tools (git)"
  xcode-select -p 2>&1 || echo "MISSING: run  xcode-select --install"
  step "Conda"
  conda_on
  conda --version; echo "base: $(conda info --base)"
  file -b "$(conda info --base)/bin/python" | head -1
  conda env list | awk '{print $1}' | grep -x ganga >/dev/null && echo "'ganga' environment: present" || echo "'ganga' environment: not yet created"
  step "Downloads you need to make by hand"
  [ -f "$MOBILEOG_ZIP" ] && echo "OK: mobileOG-db zip at $MOBILEOG_ZIP" || echo "MISSING: mobileOG-db zip (expected at $MOBILEOG_ZIP; set MOBILEOG_ZIP=...)"
  [ -f "$VFDB_GZ" ] && echo "OK: VFDB file at $VFDB_GZ" || echo "Optional: VFDB_setA_pro.fas.gz not at $VFDB_GZ (needed only if the scripted VFDB download is refused)"
  step "Python user site-packages (~/.local)"
  ls -d "$HOME"/.local/lib/python*/site-packages 2>/dev/null && echo "Note: GAnGA ignores these (PYTHONNOUSERSITE=1), so they cannot break its tools." || echo "none"
  step "Network"
  for u in https://github.com https://conda.anaconda.org/bioconda/noarch/repodata.json https://zenodo.org; do
    printf '%s -> ' "$u"; curl -s -o /dev/null -I -m 20 -w '%{http_code}\n' "$u"
  done
}

do_main() {
  /usr/bin/arch -x86_64 /usr/bin/true 2>/dev/null || fail "Rosetta 2 is not installed: softwareupdate --install-rosetta --agree-to-license"
  conda_on
  if conda env list | awk '{print $1}' | grep -x ganga >/dev/null; then
    step "The 'ganga' environment already exists; keeping it (remove it with 'conda env remove -n ganga' to rebuild)"
  else
    step "Create the 'ganga' environment (Intel builds, about 3 to 10 min)"
    local t; t=$(date +%s)
    conda env create -n ganga -f "$HERE/environment.yaml" || fail "conda env create failed (see the solver message above)"
    echo "took $(minutes $t)"
  fi
  step "Pin the environment to Intel builds, so later installs into it stay osx-64"
  conda activate ganga || fail "conda activate ganga failed"
  conda config --env --set subdir osx-64
  conda config --env --set channel_priority flexible
  conda config --env --remove-key channels 2>/dev/null
  conda config --env --add channels bioconda
  conda config --env --add channels conda-forge
  step "Smoke tests"
  local ok=0 bad=0 name
  t() { name="$1"; shift
    if out="$("$@" 2>&1 | head -2 | tr '\n' ' ')"; then echo "OK    $name: $out"; ok=$((ok+1))
    else echo "FAIL  $name: $out"; bad=$((bad+1)); fi; }
  t snakemake snakemake --version
  t spades    spades.py --version
  t unicycler unicycler --version
  t quast     quast.py --version
  t prokka    prokka --version
  t samtools  samtools --version
  t pilon     pilon --version
  t blastn    blastn -version
  t diamond   diamond version
  t bash      bash -c 'echo bash $BASH_VERSION'
  t R         Rscript -e 'suppressMessages({library(tidyverse);library(ComplexHeatmap)}); cat(R.version.string, "\n")'
  t python    python -c 'import numpy, pandas, scipy, skbio; print("numpy", numpy.__version__)'
  echo "Smoke tests: $ok passed, $bad failed"
  [ "$bad" = 0 ] || fail "some smoke tests failed"
}

do_fixes() {
  ganga_on
  step "macOS fixes inside the tool environments"
  local ck pv sp
  ck="$(env_for checkm2)"
  if [ -n "$ck" ]; then
    # macOS starts Python subprocesses with 'spawn'; CheckM2 needs 'fork' (the Linux default).
    sp=$(ls -d "$ck"/lib/python3*/site-packages | head -1)
    cat > "$sp/sitecustomize.py" <<'SITE'
# GAnGA macOS: make 'fork' the default multiprocessing start method in this env (Linux behaviour).
# Only the default changes, so a tool that calls set_start_method() itself still can.
import sys
if sys.platform == "darwin":
    import multiprocessing as _mp
    _mp.context._default_context._default_context = _mp.context._concrete_contexts["fork"]
SITE
    mkdir -p "$ck/etc/conda/activate.d"
    echo 'export OBJC_DISABLE_INITIALIZE_FORK_SAFETY=YES' > "$ck/etc/conda/activate.d/zz_ganga_macos_fork.sh"
    echo "CheckM2: start method is now $(conda run -p "$ck" python -c 'import multiprocessing as m; print(m.get_start_method())')"
  else
    echo "CheckM2 environment not built yet; skipped."
  fi
  pv="$(env_for panvita)"
  if [ -n "$pv" ] && [ -d "$RES_DIR/ganga_databases/panvita/Dependences" ]; then
    # PanViTa ships a Linux DIAMOND; use the macOS build from its conda environment.
    ln -sf "$pv/bin/diamond" "$RES_DIR/ganga_databases/panvita/Dependences/diamond"
    echo "PanViTa: Dependences/diamond -> $pv/bin/diamond"
  fi
}

do_envs() {
  ganga_on
  cd "$GANGA_DIR" || fail "no $GANGA_DIR"
  step "Use the macOS env files"
  use_macos_envs
  step "Create the tool environments (about 10 to 20 min)"
  local t; t=$(date +%s)
  cp snakefiles/envs_snakefile ./envs_snakefile
  caffeinate -i snakemake -s envs_snakefile --use-conda --conda-create-envs-only \
    --conda-frontend conda --cores "$CORES" --keep-going
  local rc=$?
  rm -f envs_snakefile
  echo "exit code $rc, took $(minutes $t)"
  [ "$rc" = 0 ] || fail "some tool environments failed (run the step again; conda often succeeds on a second try)"
  do_fixes
}

write_setup_config() {
  mkdir -p "$RES_DIR"
  local vf=""
  [ -f "$VFDB_GZ" ] && vf="$VFDB_GZ"
  cat > "$GANGA_DIR/setup_config.yaml" <<YAML
# setup_config.yaml (written by macos/apple_silicon/install.sh)
parameters:
  path_to_db_dir: "$RES_DIR"
  path_to_tools_dir: "$RES_DIR"
  mobileog_db_download_path: "$MOBILEOG_ZIP"
  vfdb_download_path: "$vf"
YAML
  cat "$GANGA_DIR/setup_config.yaml"
}

do_tools() {
  ganga_on
  cd "$GANGA_DIR" || fail "no $GANGA_DIR"
  [ -d .snakemake/conda ] || fail "no tool environments yet. Run: bash macos/apple_silicon/install.sh envs"
  [ -f "$MOBILEOG_ZIP" ] || fail "mobileOG-db zip not found at $MOBILEOG_ZIP (download it as the README says, or set MOBILEOG_ZIP=...)"
  use_macos_envs
  step "setup_config.yaml"
  write_setup_config
  step "tools_snakefile (about 10 to 15 min; keeps the Mac awake)"
  local t; t=$(date +%s)
  cp snakefiles/tools_snakefile ./tools_snakefile
  caffeinate -is snakemake -s tools_snakefile --configfile setup_config.yaml --use-conda \
    --conda-frontend conda --cores "$CORES" --keep-going --printshellcmds
  local rc=$?
  rm -f tools_snakefile
  echo "exit code $rc, took $(minutes $t)"
  ls flags/ 2>/dev/null
  [ "$rc" = 0 ] || fail "tools setup did not finish; run the step again to resume"
}

do_databases() {
  ganga_on
  cd "$GANGA_DIR" || fail "no $GANGA_DIR"
  [ -f setup_config.yaml ] || fail "setup_config.yaml missing. Run: bash macos/apple_silicon/install.sh tools"
  use_macos_envs
  step "setup_config.yaml"
  write_setup_config
  df -h "$RES_DIR" | tail -1
  step "db_snakefile (about 85 GB; 2 to 6 h depending on the connection; keeps the Mac awake)"
  local t; t=$(date +%s)
  cp snakefiles/db_snakefile ./db_snakefile
  caffeinate -is snakemake -s db_snakefile --configfile setup_config.yaml --use-conda \
    --conda-frontend conda --cores "$CORES" --keep-going --printshellcmds --restart-times 1
  local rc=$?
  rm -f db_snakefile
  echo "exit code $rc, took $(minutes $t)"
  ls flags/ 2>/dev/null
  du -sh "$RES_DIR"/ganga_databases/* "$RES_DIR"/ganga_tools/* 2>/dev/null
  do_fixes
  [ "$rc" = 0 ] || fail "database setup did not finish; run the step again to resume"
}

STEP="${1:-}"
case "$STEP" in
  check|main|envs|tools|databases|fixes) ;;
  all) ;;
  *) sed -n '2,23p' "$0"; exit 1 ;;
esac
LOG="$LOG_DIR/${STEP}_$(date +%Y%m%d_%H%M%S).log"
exec > >(tee "$LOG") 2>&1
echo "GAnGA folder: $GANGA_DIR | tools and databases: $RES_DIR | cores: $CORES | log: $LOG"
case "$STEP" in
  check) do_check ;;
  main) do_main ;;
  envs) do_envs ;;
  tools) do_tools ;;
  databases) do_databases ;;
  fixes) do_fixes ;;
  all) do_check; do_main; do_envs; do_tools; do_databases ;;
esac
step "Done: $STEP"
