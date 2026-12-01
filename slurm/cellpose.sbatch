#!/bin/bash
#SBATCH -J cellpose
#SBATCH -c 7
#SBATCH --gres=gpu:1
#SBATCH -t 6:00:00
# cellpose.sbatch SAMPLE ARM "POS1 POS2 ...": the Cellpose arm (study config arms.<ARM>.cellpose) on these FOVs, each FOV
# in the model's environment; FOVs with an assign.parquet are skipped. GPU by default; the TissueNet model runs on CPU
# with one torch thread (segment_sample.sh: -p <cpu partition> -c 2 --gres=none).
set -euo pipefail
source "$SEGBENCH_REPO/slurm/lib.sh"; sample_vars "$1"
export PYTHONUNBUFFERED=1 OMP_NUM_THREADS=${SLURM_CPUS_PER_TASK:-7} MKL_NUM_THREADS=${SLURM_CPUS_PER_TASK:-7}
echo "sample=$S arm=$2 node=$(hostname) gpu=$(nvidia-smi --query-gpu=name --format=csv,noheader 2>/dev/null | head -1 || echo none)"
seg scanpy cellpose "$S" "$2" $3
