#!/bin/bash
#SBATCH --job-name=ii_stdp_spont
#SBATCH --partition=general1,general2
#SBATCH --nodes=1
#SBATCH --cpus-per-task=1    # The simulation is single-threaded
#SBATCH --mem=4G
#SBATCH --time=2-00:00:00    # 600 s with plasticity + 7 evaluations of 2 × 50 s (~6 h)
#SBATCH --array=0-16         # One task per setting below
#SBATCH --output=%x_%A_%a.out

# Parameter search for the I→I plasticity rules, on the trained network (stage-2 best):
# 600 s of spontaneous activity with the rule on, evaluated every 100 s with all plasticity frozen.
#   iSTDP₁₂ (I1→I2): symmetric Hebbian with target I2 rate R0_I2 (Hz); I2 fires ~3.2 Hz spontaneously in this network
#   iSTDP₂₂ (I2→I2): anti-Hebbian, symmetric or asymmetric (ASYM_I22), summed I2 input per I2 cell kept constant
# Tasks:  0-8  I1→I2: ETA_I12 {0.03, 0.1, 0.3} × R0_I2 {0.5, 1, 2} Hz
#         9-14 I2→I2: ETA_I22 {0.01, 0.03, 0.1} × symmetric / asymmetric
#         15-16 both: ETA_I12 0.1, R0_I2 1 Hz, ETA_I22 0.03, symmetric / asymmetric
#   sbatch exp_ii_stdp_spont.sh

cd ~/projects/InhSeqLearning

#        index:  0        1        2        3        4        5        6        7        8
rule_all=(       istdp12  istdp12  istdp12  istdp12  istdp12  istdp12  istdp12  istdp12  istdp12
#               9        10       11       12       13       14       15               16
                 istdp22  istdp22  istdp22  istdp22  istdp22  istdp22  istdp12,istdp22  istdp12,istdp22)
eta12_all=(      0.03     0.03     0.03     0.1      0.1      0.1      0.3      0.3      0.3
                 0.1      0.1      0.1      0.1      0.1      0.1      0.1              0.1)
r0_all=(         0.5      1        2        0.5      1        2        0.5      1        2
                 1        1        1        1        1        1        1                1)
eta22_all=(      0.03     0.03     0.03     0.03     0.03     0.03     0.03     0.03     0.03
                 0.01     0.01     0.03     0.03     0.1      0.1      0.03             0.03)
asym_all=(       false    false    false    false    false    false    false    false    false
                 false    true     false    true     false    true     false            true)
i=${SLURM_ARRAY_TASK_ID:-0}

# Read Parameters
export NETWORK=${NETWORK:-data/sims/ii_sweep2/T=1500000_Teval=50000_ji2i1=16.2_jii=18.0_jii12=14.0_jii2=50.0_random_seed=1.h5}
export RULE=${RULE:-${rule_all[$i]}}             # istdp12 (I1→I2), istdp22 (I2→I2) or both
export ETA_I12=${ETA_I12:-${eta12_all[$i]}}      # iSTDP₁₂ learning rate (pA)
export R0_I2=${R0_I2:-${r0_all[$i]}}             # iSTDP₁₂ target I2 rate (Hz)
export ETA_I22=${ETA_I22:-${eta22_all[$i]}}      # iSTDP₂₂ learning rate (pA)
export ASYM_I22=${ASYM_I22:-${asym_all[$i]}}     # iSTDP₂₂ asymmetric (true) or symmetric (false)
export TSPONT=${TSPONT:-600000}                  # Spontaneous activity with plasticity (ms)
export TBLOCK=${TBLOCK:-100000}                  # Evaluate after every block (ms)
export TEVAL=${TEVAL:-50000}
export SEED=${SEED:-1}
export DESCR=${DESCR:-ii_stdp_spont}

echo "Running I→I plasticity on the trained network, rule $RULE:"
echo "Network        : $NETWORK"
echo "I1→I2          : eta $ETA_I12 pA, target I2 rate $R0_I2 Hz"
echo "I2→I2          : eta $ETA_I22 pA, asymmetric $ASYM_I22"
echo "Spontaneous    : $TSPONT ms, evaluated every $TBLOCK ms"
echo "Description    : $DESCR"
echo "Started at     : $(date)"
echo

julia --project=. -t ${SLURM_CPUS_PER_TASK:-1} ./run_spont_stdp.jl

echo "Simulation finished at $(date)"
