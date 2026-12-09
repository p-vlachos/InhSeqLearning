#!/bin/bash
#SBATCH --job-name=inhseq_stage1
#SBATCH --array=1-20%20                 # One task per line of CONFIGS (%N: max tasks running at once)
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G                        # Peak ~1.3 GB per run
#SBATCH --time=16:00:00                 # ~7.5 h per run on a desktop core
#SBATCH --output=sweep/logs/%x_%A_%a.out
#SBATCH --error=sweep/logs/%x_%A_%a.err

#################################################################
###   I-to-I sweep, stage 1: line SLURM_ARRAY_TASK_ID of      ###
###   CONFIGS (key=value pairs) becomes the environment       ###
###   variables read by sweep/run_config.jl                   ###
#################################################################
# Submit from the project root, after a one-time setup on the login node:
#   mkdir -p sweep/logs
#   julia --project=. -e 'using Pkg; Pkg.instantiate(); Pkg.precompile()'
#   sbatch sweep/stage1.sh
# Another config file / output folder:  CONFIGS=sweep/stage2_configs.txt DESCR=stage2 sbatch --array=1-15 sweep/stage1.sh

# module load julia                     # Adjust to the cluster (or put julia on PATH)
export JULIA_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1

CONFIGS=${CONFIGS:-sweep/stage1_configs.txt}
export DESCR=${DESCR:-stage1}
line=$(grep -v '^\s*$' "$CONFIGS" | sed -n "${SLURM_ARRAY_TASK_ID}p")
[ -z "$line" ] && { echo "No line $SLURM_ARRAY_TASK_ID in $CONFIGS" >&2; exit 1; }

# key=value → KEY=value (id=s1_01 seed=1 jii12=23.6 → ID=s1_01 SEED=1 JII12=23.6)
for kv in $line; do
    key=${kv%%=*}
    export "${key^^}=${kv#*=}"
done

# Skip runs that already finished (resubmitting the array only reruns the missing ones)
if [ -f "sweep/results/$DESCR/$ID.txt" ]; then
    echo "Skipping $ID (done)"
    exit 0
fi

echo "$(date '+%F %T') task $SLURM_ARRAY_TASK_ID on $(hostname): $line"
julia --project=. sweep/run_config.jl
status=$?
echo "$(date '+%F %T') finished $ID (exit $status)"
exit $status
