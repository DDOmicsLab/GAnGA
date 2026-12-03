## rules/resources.smk
## Adjusts config.yaml to the computer that runs GAnGA.
## Included by the main Snakefile BEFORE the workflow-specific rules, because
## those rules read their thread and memory values when they are parsed.
##
## What it does:
##   1. Detects the CPU threads and free memory (respecting containers and
##      SLURM/PBS/SGE/LSF allocations) with scripts/ganga_resources.py.
##   2. Keeps at least 2 threads and `reserve_memory_gb` of memory free.
##   3. Replaces every "auto" in config["parameters"] with a fitting value and
##      lowers any number that is larger than what the computer can give.
##   4. Lowers Snakemake's --cores and mem_mb limits, so that all jobs running
##      in parallel together still leave the reserved threads and memory free.
## Run `python scripts/ganga_resources.py --config config.yaml` to preview it.

import os
import sys

sys.path.insert(0, os.path.join(workflow.basedir, "scripts"))
import ganga_resources

GANGA_RESOURCES = ganga_resources.apply_to_config(config)
_ganga_resource_messages = ganga_resources.limit_snakemake(workflow, GANGA_RESOURCES)

try:
    from snakemake.logging import logger as _ganga_logger
    _ganga_log = _ganga_logger.info
except ImportError:
    _ganga_log = lambda text: print(text, file=sys.stderr)

_ganga_log(ganga_resources.format_summary(GANGA_RESOURCES))
for _message in _ganga_resource_messages:
    _ganga_log("  NOTE: " + _message)
