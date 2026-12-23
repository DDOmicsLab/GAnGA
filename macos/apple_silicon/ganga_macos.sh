# shellcheck shell=bash
# GAnGA on Apple Silicon Macs: shell settings for this terminal window.
#
# Use it with "source" (not "bash") before any GAnGA command:
#   source macos/apple_silicon/ganga_macos.sh
#
# It changes nothing on disk and does not touch ~/.condarc. The settings last
# until the terminal window is closed. It works in zsh (the macOS default) and bash.

# GAnGA's tools are Intel (osx-64) conda builds that run through Rosetta 2.
export CONDA_SUBDIR=osx-64
export CONDA_CHANNELS=conda-forge,bioconda
# POCP's own environment files list bioconda first, which fails under strict priority.
export CONDA_CHANNEL_PRIORITY=flexible
# Apple's command line tools cannot compile x86_64 code under Rosetta, so pip must use wheels.
export PIP_PREFER_BINARY=1
# Ignore packages in ~/.local (pip --user). PanViTa once put numpy 2 there and broke other tools.
export PYTHONNOUSERSITE=1

# The compiler packages in the 'ganga' environment ask Apple's xcrun for the SDK path when
# SDKROOT is empty. xcrun is arm64-only, so inside Rosetta processes it prints a long
# "unable to load libxcrun" error. Set SDKROOT once, using the native xcrun.
if [ -z "${SDKROOT:-}" ] && [ -x /usr/bin/xcrun ]; then
  SDKROOT="$(/usr/bin/arch -arm64 /usr/bin/xcrun --show-sdk-path 2>/dev/null)" && export SDKROOT
fi

# Load conda's shell functions. 'conda activate' needs them, and a script started with
# 'bash' does not get them from ~/.zshrc even when the conda program is on the PATH.
_ganga_base=""
if [ -n "${CONDA_EXE:-}" ] && [ -x "$CONDA_EXE" ]; then
  _ganga_base="$(dirname "$(dirname "$CONDA_EXE")")"
elif command -v conda >/dev/null 2>&1; then
  _ganga_base="$(conda info --base 2>/dev/null)"
fi
for _ganga_try in "$_ganga_base" "$HOME/miniconda3" "$HOME/miniforge3" "$HOME/anaconda3" "$HOME/mambaforge" /opt/miniconda3 /opt/homebrew/Caskroom/miniforge/base; do
  if [ -n "$_ganga_try" ] && [ -f "$_ganga_try/etc/profile.d/conda.sh" ]; then
    . "$_ganga_try/etc/profile.d/conda.sh"
    break
  fi
done
unset _ganga_base _ganga_try

if ! command -v conda >/dev/null 2>&1; then
  echo "GAnGA: conda was not found. Install Miniconda first (see macos/apple_silicon/README.md)."
elif conda env list | awk '{print $1}' | grep -x ganga >/dev/null; then
  conda activate ganga && echo "GAnGA: 'ganga' environment active (Intel builds via Rosetta 2)."
else
  echo "GAnGA: settings applied. The 'ganga' environment does not exist yet; run: bash macos/apple_silicon/install.sh main"
fi
