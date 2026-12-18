#!/bin/bash
#SBATCH --job-name=ii_stdp_train
#SBATCH --partition=general1,general2
#SBATCH --nodes=1
#SBATCH --cpus-per-task=1    # The simulation is single-threaded
#SBATCH --mem=4G
#SBATCH --time=3-00:00:00    # ~8 h expected (training + evaluation)
#SBATCH --array=0-5          # One task per condition below
#SBATCH --output=%x_%A_%a.out

# I→I plasticity during training (best I→I setting), evaluation with all plasticity frozen.
# Windows: always (from 10 s on) / after (only after the last stimulus, i.e. once the sequences are learned)
# Conditions: 0 I1→I2 always, target I2 1 Hz;  1 I1→I2 always, target 2 Hz;  2 I1→I2 only after training, 1 Hz;
#             3 I2→I2 always, symmetric;      4 I2→I2 always, asymmetric;  5 I1→I2 after training (1 Hz) + I2→I2 symmetric
# Learning rates: set from exp_ii_stdp_spont.sh results if needed (ETA_I12=… ETA_I22=… sbatch exp_ii_stdp_train.sh)
#   sbatch exp_ii_stdp_train.sh

cd ~/projects/InhSeqLearning

#           condition: 0       1       2       3       4       5
istdp12_all=(          always  always  after   never   never   after)
istdp22_all=(          never   never   never   always  always  always)
r0_all=(               1       2       1       1       1       1)
asym_all=(             false   false   false   false   true    false)
i=${SLURM_ARRAY_TASK_ID:-0}

# Read Parameters
export ISTDP12=${ISTDP12:-${istdp12_all[$i]}}   # I1→I2 (iSTDP₁₂) window
export ISTDP22=${ISTDP22:-${istdp22_all[$i]}}   # I2→I2 (iSTDP₂₂) window
export ETA_I12=${ETA_I12:-0.1}                  # iSTDP₁₂ learning rate (pA)
export R0_I2=${R0_I2:-${r0_all[$i]}}            # iSTDP₁₂ target I2 rate (Hz)
export ETA_I22=${ETA_I22:-0.03}                 # iSTDP₂₂ learning rate (pA)
export ASYM_I22=${ASYM_I22:-${asym_all[$i]}}    # iSTDP₂₂ asymmetric (true) or symmetric (false)
export JII12=${JII12:-14}                       # Best I→I setting (stage 2)
export JII2=${JII2:-50}
export JI2I1=${JI2I1:-16.2}
export JII=${JII:-18}
export SEED=${SEED:-1}
export EVAL_FROZEN=${EVAL_FROZEN:-true}         # All plasticity off during evaluation
export T=${T:-1500000}
export TEVAL=${TEVAL:-50000}
export DESCR=${DESCR:-ii_stdp_train}

echo "Running I→I plasticity during training, condition $i, seed $SEED:"
echo "I1→I2 (iSTDP12): $ISTDP12, eta $ETA_I12 pA, target I2 rate $R0_I2 Hz"
echo "I2→I2 (iSTDP22): $ISTDP22, eta $ETA_I22 pA, asymmetric $ASYM_I22"
echo "I→I (pF)       : I1→I2 $JII12, I2→I2 $JII2, I2→I1 $JI2I1, I1→I1 $JII"
echo "Description    : $DESCR"
echo "Started at     : $(date)"
echo

julia --project=. -t ${SLURM_CPUS_PER_TASK:-1} ./run_network.jl

echo "Simulation finished at $(date)"
