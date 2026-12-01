# Shared shell functions of the drivers and job scripts (bash + jq only: the drivers run on a login node).
#
#   SEGBENCH_REPO   this repository (set by the drivers; export it before submitting a job script by hand)
#   SEGBENCH_SITE   the site config (required)
#   SEGBENCH_STUDY  the study config (default: $SEGBENCH_REPO/configs/gbm.json)
#   DRY_RUN=1       print the sbatch commands instead of submitting them (fake job ids)
#   JQ              jq executable (default: jq on PATH, else ~/anaconda3/bin/jq)

: "${SEGBENCH_REPO:?set SEGBENCH_REPO to the repository root}"
: "${SEGBENCH_SITE:?set SEGBENCH_SITE to the site config (see configs/site.example.json)}"
export SEGBENCH_REPO SEGBENCH_SITE
export SEGBENCH_STUDY=${SEGBENCH_STUDY:-$SEGBENCH_REPO/configs/gbm.json}
JQ=${JQ:-$(command -v jq || echo "$HOME/anaconda3/bin/jq")}

study() { "$JQ" -r "$1" "$SEGBENCH_STUDY"; }
site() { "$JQ" -r "$1" "$SEGBENCH_SITE"; }
env_of() { site ".envs[\"$1\"]"; }

WORK=$(site .paths.work_dir)
LOG_DIR=$(site .slurm.log_dir)
P_CPU=$(site .slurm.cpu)
P_BIGMEM=$(site .slurm.bigmem)
P_GPU=$(site .slurm.gpu)
mkdir -p "$LOG_DIR"

# segbench in one of the Python environments: seg ENV ARGS...
seg() { local py; py=$(env_of "$1"); shift
        PYTHONPATH=$SEGBENCH_REPO/src${PYTHONPATH:+:$PYTHONPATH} "$py" -m segbench "$@"; }

# the settings and paths of one sample (as segbench.config.Sample): sample_vars S
sample_vars() {
  S=$1
  local q=".samples[\"$S\"]"
  [[ $(study "$q") != null ]] || { echo "unknown sample $S" >&2; return 1; }
  SPOT=$(study "$q.spot"); MATCH=goodPoints_max3d_${SPOT}_tri
  TILE=$(study "$q.tiles")
  MIRROR=$(study "if $q.mirror then 1 else 0 end"); NORMAL=$(study "if $q.normal then 1 else 0 end")
  AK=$(study "$q.atlas_k"); ARES=$(study "$q.atlas_res")
  LAB_REG=$(study "$q.lab_registration // \"02_registration001_$S\"")
  if (( MIRROR )); then ROOT=$(site .paths.mirror_root)/$S/02_registration001_$S
  else ROOT=$(site .paths.raw_root)/$S/02_registration001_$S; fi
  W=$WORK/$S
}

arm_field() { study ".arms[\"$1\"].$2 // empty"; }   # arm_field ARM KEY

say() { echo "$(date '+%F %T') $*"; }

# sbatch with retries (the account's job limit), printing the job id; DRY_RUN=1 prints the command instead
sub() {
  if [[ -n ${DRY_RUN:-} ]]; then echo "sbatch $*" >&2; echo "dry$RANDOM"; return 0; fi
  local j k
  for k in $(seq 1 60); do j=$(sbatch --parsable "$@" 2>/dev/null) && { echo "${j%%;*}"; return 0; }; sleep 60; done
  echo "sbatch failed 60 times: $*" >&2; return 1
}

# common sbatch options: output in the log directory, the environment passed on
SB=(--export=ALL)
log_opt() { echo "-o $LOG_DIR/%x_%j.out"; }
log_arr() { echo "-o $LOG_DIR/%x_%A_%a.out"; }
