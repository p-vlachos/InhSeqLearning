#!/bin/bash
#SBATCH --job-name=masking
#SBATCH --partition=general1,general2
#SBATCH --nodes=1
#SBATCH --cpus-per-task=1    # The simulation is single-threaded
#SBATCH --mem=4G
#SBATCH --time=1-00:00:00    # 3 runs × 50 s of network time, no training
#SBATCH --array=0-21         # One task per input condition below
#SBATCH --output=%x_%A_%a.out

# Masking / unmasking of the learned sequences (trained network, all plasticity frozen).
# Each task scales the external input of E, I1 and/or I2 and runs (1) spontaneous activity: are the sequences masked?
# (2) brief stimulation of the first assembly of each sequence: unmasked by a cue? (3) input waves: unmasked by the background?
#   sbatch exp_masking.sh                 → all 22 conditions
#   NETWORK=<file> sbatch exp_masking.sh  → another trained network
# Conditions: 0 baseline; 1-6 E; 7-11 I1; 12-17 I2; 18-21 I1 and I2 together

cd ~/projects/InhSeqLearning

#          index:  0    1    2    3    4    5    6    7    8    9    10   11   12   13   14   15   16   17   18   19   20   21
ext_e_all=(        1.0  0.7  0.8  0.9  1.1  1.2  1.3  1.0  1.0  1.0  1.0  1.0  1.0  1.0  1.0  1.0  1.0  1.0  1.0  1.0  1.0  1.0)
ext_i1_all=(       1.0  1.0  1.0  1.0  1.0  1.0  1.0  0.5  0.75 1.25 1.5  2.0  1.0  1.0  1.0  1.0  1.0  1.0  0.5  0.75 1.25 1.5)
ext_i2_all=(       1.0  1.0  1.0  1.0  1.0  1.0  1.0  1.0  1.0  1.0  1.0  1.0  0.0  0.5  0.75 1.25 1.5  2.0  0.5  0.75 1.25 1.5)
i=${SLURM_ARRAY_TASK_ID:-0}

# Read Parameters
export NETWORK=${NETWORK:-data/sims/ii_sweep2/T=1500000_Teval=50000_ji2i1=16.2_jii=18.0_jii12=14.0_jii2=50.0_random_seed=1.h5}
export EXT_E=${EXT_E:-${ext_e_all[$i]}}         # Factor on the external rate to E (base 4.5 kHz)
export EXT_I1=${EXT_I1:-${ext_i1_all[$i]}}      # Factor on the external rate to I1 (base 2.25 kHz)
export EXT_I2=${EXT_I2:-${ext_i2_all[$i]}}      # Factor on the external rate to I2 (base 2.25 kHz)
export RUNS=${RUNS:-spont,evoked,wave}
export WAVE_AMP=${WAVE_AMP:-4}                   # Wave: extra external rate to E at the peak (kHz)
export WAVE_SIGMA=${WAVE_SIGMA:-10}              # Wave: pulse width in each cell (ms)
export WAVE_SWEEP=${WAVE_SWEEP:-50}              # Wave: time to sweep over all E cells (ms)
export WAVE_TARGET=${WAVE_TARGET:-E}
export SEED=${SEED:-1}
export TEVAL=${TEVAL:-50000}                     # Length of each run (ms)
export DESCR=${DESCR:-masking}                   # Output folder (data/sims/<DESCR>)

echo "Running masking, condition $i:"
echo "Network        : $NETWORK"
echo "External input : E ×$EXT_E, I1 ×$EXT_I1, I2 ×$EXT_I2"
echo "Runs           : $RUNS ($TEVAL ms each)"
echo "Waves          : +$WAVE_AMP kHz to $WAVE_TARGET, σ $WAVE_SIGMA ms, sweep $WAVE_SWEEP ms"
echo "Description    : $DESCR"
echo "Started at     : $(date)"
echo

julia --project=. -t ${SLURM_CPUS_PER_TASK:-1} ./run_masking.jl

echo "Simulation finished at $(date)"
