#!/bin/bash
#SBATCH --job-name=ii_sweep2
#SBATCH --partition=general1,general2
#SBATCH --nodes=1
#SBATCH --cpus-per-task=1    # The simulation is single-threaded
#SBATCH --mem=4G             # Peak ~1.3 GB
#SBATCH --time=3-00:00:00    # ~8 h expected (T = 1500 s training + 2 × 50 s evaluation)
#SBATCH --array=0-15         # One task per I→I configuration below
#SBATCH --output=%x_%A_%a.out

# I→I sweep, stage 2 (refinement around the best stage-1 region: weak I1→I2, strong I2→I2).
#   sbatch ii_sweep2.sh                 → all 16 configurations
#   sbatch --array=3 ii_sweep2.sh       → only configuration 3
# Configurations 0-11: grid I1→I2 {6, 10, 14, 18} × I2→I2 {40, 50, 60}; I1→I1 = 18, I2→I1 = 16.2 (seed 1)
# Configurations 12-15: the two best stage-1 networks with seeds 2 and 3 (seed 1 is in data/sims/ii_sweep)

cd ~/projects/InhSeqLearning

#            index:  0    1    2    3    4    5    6    7    8    9    10   11   12   13   14   15
jii12_all=(           6.0  6.0  6.0 10.0 10.0 10.0 14.0 14.0 14.0 18.0 18.0 18.0 12.5 12.5 20.5 20.5)
jii2_all=(           40.0 50.0 60.0 40.0 50.0 60.0 40.0 50.0 60.0 40.0 50.0 60.0 37.6 37.6 40.1 40.1)
ji2i1_all=(          16.2 16.2 16.2 16.2 16.2 16.2 16.2 16.2 16.2 16.2 16.2 16.2 11.4 11.4 24.5 24.5)
jii_all=(            18.0 18.0 18.0 18.0 18.0 18.0 18.0 18.0 18.0 18.0 18.0 18.0 17.8 17.8 15.4 15.4)
seed_all=(              1    1    1    1    1    1    1    1    1    1    1    1    2    3    2    3)
i=${SLURM_ARRAY_TASK_ID:-0}

# Read Parameters
export JII12=${JII12:-${jii12_all[$i]}}     # I1→I2 (pF)
export JII2=${JII2:-${jii2_all[$i]}}        # I2→I2 (pF)
export JI2I1=${JI2I1:-${ji2i1_all[$i]}}     # I2→I1 (pF)
export JII=${JII:-${jii_all[$i]}}           # I1→I1 (pF)
export SEED=${SEED:-${seed_all[$i]}}        # Random seed
export T=${T:-1500000}                      # Training: stimulation + spontaneous activity (ms)
export TEVAL=${TEVAL:-50000}                # Each evaluation run (ms)
export DESCR=${DESCR:-ii_sweep2}            # Output folder (data/sims/<DESCR>)

echo "Running I→I sweep (stage 2), configuration $i:"
echo "I1→I2 / I2→I2  : $JII12 / $JII2 pF"
echo "I2→I1 / I1→I1  : $JI2I1 / $JII pF"
echo "Seed           : $SEED"
echo "Training       : $T ms, evaluation 2 × $TEVAL ms"
echo "Description    : $DESCR"
echo "Started at     : $(date)"
echo

julia --project=. -t ${SLURM_CPUS_PER_TASK:-1} ./run_network.jl

echo "Simulation finished at $(date)"
