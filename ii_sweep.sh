#!/bin/bash
#SBATCH --job-name=ii_sweep
#SBATCH --partition=general1,general2
#SBATCH --nodes=1
#SBATCH --cpus-per-task=1    # The simulation is single-threaded
#SBATCH --mem=4G             # Peak ~1.3 GB
#SBATCH --time=3-00:00:00    # ~7.5 h expected (T = 1500 s training + 2 × 50 s evaluation)
#SBATCH --array=0-19         # One task per I→I configuration below
#SBATCH --output=%x_%A_%a.out

# I→I sweep: each task trains one network (5 sequences of 4 assemblies), then evaluates it (Q, evoked replay).
#   sbatch ii_sweep.sh                  → all 20 configurations
#   sbatch --array=3 ii_sweep.sh        → only configuration 3
# Configurations 0, 1: current defaults (seeds 1, 2)
# Configurations 2-19: Latin hypercube over I1→I2 12-45, I2→I2 10-50, I2→I1 4-32, I1→I1 8-30 pF (seed 1)

cd ~/projects/InhSeqLearning

#            index:  0    1    2    3    4    5    6    7    8    9    10   11   12   13   14   15   16   17   18   19
jii12_all=(          24.3 24.3 23.6 32.8 40.9 35.4 26.1 22.9 43.0 15.4 44.3 36.5 12.5 26.8 18.9 30.5 37.9 16.1 29.4 20.5)
jii2_all=(           30.0 30.0 10.6 16.2 19.8 14.0 30.7 33.9 29.7 49.0 45.6 44.1 37.6 26.4 16.8 41.5 35.8 24.2 22.8 40.1)
ji2i1_all=(          16.2 16.2 16.1  5.1  6.1 23.2 14.4  9.4 19.0 19.8 11.9 28.6 11.4 22.4 17.5  8.4 29.3 31.6 26.5 24.5)
jii_all=(            16.2 16.2 27.6 12.0 25.1 20.2 16.8  8.5 14.4 26.9 10.9 10.2 17.8 24.2 19.9 22.7 22.3 29.9 13.2 15.4)
seed_all=(              1    2    1    1    1    1    1    1    1    1    1    1    1    1    1    1    1    1    1    1)
i=${SLURM_ARRAY_TASK_ID:-0}

# Read Parameters
export JII12=${JII12:-${jii12_all[$i]}}     # I1→I2 (pF)
export JII2=${JII2:-${jii2_all[$i]}}        # I2→I2 (pF)
export JI2I1=${JI2I1:-${ji2i1_all[$i]}}     # I2→I1 (pF)
export JII=${JII:-${jii_all[$i]}}           # I1→I1 (pF)
export SEED=${SEED:-${seed_all[$i]}}        # Random seed
export T=${T:-1500000}                      # Training: stimulation + spontaneous activity (ms)
export TEVAL=${TEVAL:-50000}                # Each evaluation run (ms)
export DESCR=${DESCR:-ii_sweep}             # Output folder (data/sims/<DESCR>)

echo "Running I→I sweep, configuration $i:"
echo "I1→I2 / I2→I2  : $JII12 / $JII2 pF"
echo "I2→I1 / I1→I1  : $JI2I1 / $JII pF"
echo "Seed           : $SEED"
echo "Training       : $T ms, evaluation 2 × $TEVAL ms"
echo "Description    : $DESCR"
echo "Started at     : $(date)"
echo

julia --project=. -t ${SLURM_CPUS_PER_TASK:-1} ./run_network.jl

echo "Simulation finished at $(date)"
