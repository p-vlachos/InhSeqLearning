#!/bin/bash
#SBATCH --job-name=spont_stdp
#SBATCH --partition=general1,general2
#SBATCH --nodes=1
#SBATCH --cpus-per-task=1    # The simulation is single-threaded
#SBATCH --mem=4G
#SBATCH --time=2-00:00:00    # 600 s with plasticity + 7 evaluations of 2 × 50 s
#SBATCH --array=0-5          # One task per rule below
#SBATCH --output=%x_%A_%a.out

# Spontaneous activity with plasticity left on: the trained network runs without stimulation with one rule active
# (or all / none); every 100 s it is evaluated with all plasticity frozen (Q, evoked replay, structure).
#   sbatch exp_spont_stdp.sh

cd ~/projects/InhSeqLearning

#        index:  0     1      2       3       4       5
rule_all=(       none  vstdp  istdp1  istdp2  eistdp  all)
i=${SLURM_ARRAY_TASK_ID:-0}

# Read Parameters
export NETWORK=${NETWORK:-data/sims/ii_sweep2/T=1500000_Teval=50000_ji2i1=16.2_jii=18.0_jii12=14.0_jii2=50.0_random_seed=1.h5}
export RULE=${RULE:-${rule_all[$i]}}            # none, vstdp (E→E), istdp1 (I1→E), istdp2 (I2→E), eistdp (E→I2), all
export TSPONT=${TSPONT:-600000}                  # Spontaneous activity with plasticity (ms)
export TBLOCK=${TBLOCK:-100000}                  # Evaluate after every block (ms)
export TEVAL=${TEVAL:-50000}
export SEED=${SEED:-1}
export DESCR=${DESCR:-spont_stdp}

echo "Running spontaneous plasticity, rule $RULE:"
echo "Network        : $NETWORK"
echo "Spontaneous    : $TSPONT ms, evaluated every $TBLOCK ms"
echo "Description    : $DESCR"
echo "Started at     : $(date)"
echo

julia --project=. -t ${SLURM_CPUS_PER_TASK:-1} ./run_spont_stdp.jl

echo "Simulation finished at $(date)"
