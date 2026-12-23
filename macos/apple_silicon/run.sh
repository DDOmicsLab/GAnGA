#!/bin/bash
# Run GAnGA on an Apple Silicon Mac with the settings in config.yaml.
#
#   bash macos/apple_silicon/run.sh              # full run
#   bash macos/apple_silicon/run.sh -n           # dry run: list the jobs only
#   bash macos/apple_silicon/run.sh --configfile my_config.yaml
#
# Any extra arguments are passed to Snakemake. The Mac is kept awake while it runs.

set -o pipefail
HERE="$(cd "$(dirname "$0")" && pwd)"
GANGA_DIR="$(cd "$HERE/../.." && pwd)"
. "$HERE/ganga_macos.sh" >/dev/null
conda activate ganga 2>/dev/null || { echo "Run 'bash macos/apple_silicon/install.sh main' first."; exit 1; }
cd "$GANGA_DIR" || exit 1

# Keep the macOS env files in envs/ (a 'git pull' may have restored the Linux ones).
cp "$HERE"/envs/*.yaml envs/

# Build any environment that is new or changed, then re-apply the macOS fixes to it.
snakemake --use-conda --conda-frontend conda --conda-create-envs-only --cores 1 "$@" || exit 1
bash "$HERE/install.sh" fixes >/dev/null || exit 1

START=$(date +%s)
caffeinate -is snakemake --use-conda --conda-frontend conda --cores all --keep-going --printshellcmds "$@"
RC=$?
echo "GAnGA finished with exit code $RC after $(( ($(date +%s) - START) / 60 )) min"
exit $RC
