#!/bin/bash
#SBATCH --job-name=windows
#SBATCH --partition=general1,general2
#SBATCH --nodes=1
#SBATCH --cpus-per-task=1    # The simulation is single-threaded
#SBATCH --mem=4G
#SBATCH --time=3-00:00:00    # ~8 h expected (training + evaluation)
#SBATCH --array=0-13         # 7 plasticity-window conditions × 2 seeds
#SBATCH --output=%x_%A_%a.out

# Plasticity windows: training (best I→I setting) with each rule active only in some periods, evaluation fully frozen.
# Windows: always / never / training (until the last stimulus ends) / after / stim (while a stimulus is on) /
#          rest (between stimuli, before the last one ends). Stimulus: 4 × 1 s per sequence, 3 s gaps, ~700 s in total.
# Conditions: 0 standard model; 1 all rules only during stimuli; 2 all rules only between stimuli;
#             3 I2 rules only during stimuli; 4 I2 rules only between stimuli;
#             5 no plasticity after training; 6 all rules also during the spontaneous phase after training
#   sbatch exp_windows.sh

cd ~/projects/InhSeqLearning

#           condition: 0         1     2     3         4         5         6
vstdp_all=(            always    stim  rest  always    always    training  always)
istdp1_all=(           always    stim  rest  always    always    training  always)
istdp2_all=(           training  stim  rest  stim      rest      training  always)
eistdp_all=(           training  stim  rest  stim      rest      training  always)
i=${SLURM_ARRAY_TASK_ID:-0}
c=$((i % 7))
s=$((i / 7 + 1))

# Read Parameters
export VSTDP=${VSTDP:-${vstdp_all[$c]}}       # E→E (vSTDP)
export ISTDP1=${ISTDP1:-${istdp1_all[$c]}}    # I1→E (iSTDP₁)
export ISTDP2=${ISTDP2:-${istdp2_all[$c]}}    # I2→E (iSTDP₂)
export EISTDP=${EISTDP:-${eistdp_all[$c]}}    # E→I2 (eiSTDP)
export JII12=${JII12:-14}                     # Best I→I setting (stage 2)
export JII2=${JII2:-50}
export JI2I1=${JI2I1:-16.2}
export JII=${JII:-18}
export SEED=${SEED:-$s}
export EVAL_FROZEN=${EVAL_FROZEN:-true}        # All plasticity off during evaluation
export T=${T:-1500000}
export TEVAL=${TEVAL:-50000}
export DESCR=${DESCR:-windows}

echo "Running plasticity windows, condition $c, seed $SEED:"
echo "vSTDP / iSTDP1 : $VSTDP / $ISTDP1"
echo "iSTDP2 / eiSTDP: $ISTDP2 / $EISTDP"
echo "I→I (pF)       : I1→I2 $JII12, I2→I2 $JII2, I2→I1 $JI2I1, I1→I1 $JII"
echo "Description    : $DESCR"
echo "Started at     : $(date)"
echo

julia --project=. -t ${SLURM_CPUS_PER_TASK:-1} ./run_network.jl

echo "Simulation finished at $(date)"
