#!/bin/bash
#SBATCH -J publish
#SBATCH -c 16
#SBATCH -t 8:00:00
# publish.sbatch SAMPLE ARM: whole-sample h5ad of the arm through the lab's stitcher and count matrix (segbench publish;
# ClusterMap arms of the mirror restore their read suffixes in parallel on the job's CPUs).
set -euo pipefail
source "$SEGBENCH_REPO/slurm/lib.sh"
export PYTHONUNBUFFERED=1
seg scanpy publish "$1" "$2"
