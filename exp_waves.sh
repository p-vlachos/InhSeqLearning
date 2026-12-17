#!/bin/bash
#SBATCH --job-name=waves
#SBATCH --partition=general1,general2
#SBATCH --nodes=1
#SBATCH --cpus-per-task=1    # The simulation is single-threaded
#SBATCH --mem=4G
#SBATCH --time=1-00:00:00    # One 50 s run, no training
#SBATCH --array=0-11         # One task per wave setting below
#SBATCH --output=%x_%A_%a.out

# Unmasking by input waves (SWR-like): a transient extra external input to all E cells, one wave per second,
# either synchronous (sweep 0) or sweeping over the cells (in index order, unrelated to the assemblies).
# Measures whether an in-order sequence follows each wave, compared to control times between waves.
#   sbatch exp_waves.sh                                → baseline input
#   EXT_E=0.8 EXT_I2=0.5 sbatch exp_waves.sh           → in a masked condition (pick it from the exp_masking results)

cd ~/projects/InhSeqLearning

#          index:  0    1    2    3    4    5    6    7    8    9    10   11
amp_all=(          1    2    4    8    1    2    4    8    1    2    4    8)
sweep_all=(        0    0    0    0    50   50   50   50   200  200  200  200)
i=${SLURM_ARRAY_TASK_ID:-0}

# Read Parameters
export NETWORK=${NETWORK:-data/sims/ii_sweep2/T=1500000_Teval=50000_ji2i1=16.2_jii=18.0_jii12=14.0_jii2=50.0_random_seed=1.h5}
export EXT_E=${EXT_E:-1}                         # External input factors (masked condition)
export EXT_I1=${EXT_I1:-1}
export EXT_I2=${EXT_I2:-1}
export RUNS=wave
export WAVE_AMP=${WAVE_AMP:-${amp_all[$i]}}     # Extra external rate at the peak (kHz; base E rate 4.5 kHz)
export WAVE_SWEEP=${WAVE_SWEEP:-${sweep_all[$i]}}   # Time to sweep over all E cells (ms; 0: synchronous)
export WAVE_SIGMA=${WAVE_SIGMA:-10}              # Pulse width in each cell (ms)
export WAVE_TARGET=${WAVE_TARGET:-E}
export SEED=${SEED:-1}
export TEVAL=${TEVAL:-50000}
export DESCR=${DESCR:-waves_ext_${EXT_E}_${EXT_I1}_${EXT_I2}}   # Output folder: external factors E_I1_I2

echo "Running waves, setting $i:"
echo "Network        : $NETWORK"
echo "External input : E ×$EXT_E, I1 ×$EXT_I1, I2 ×$EXT_I2"
echo "Waves          : +$WAVE_AMP kHz to $WAVE_TARGET, σ $WAVE_SIGMA ms, sweep $WAVE_SWEEP ms"
echo "Description    : $DESCR"
echo "Started at     : $(date)"
echo

julia --project=. -t ${SLURM_CPUS_PER_TASK:-1} ./run_masking.jl

echo "Simulation finished at $(date)"
