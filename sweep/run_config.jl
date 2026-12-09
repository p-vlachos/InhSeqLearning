using InhSequences
using Dates
using HDF5
using Random
using Statistics

include(joinpath(@__DIR__, "evaluate.jl"))

#################################################################
###   I-to-I sweep: train one network with a given I→I        ###
###   configuration, then evaluate it (spontaneous + evoked,  ###
###   I2 plasticity frozen) and save network and metrics      ###
#################################################################
# Settings come from environment variables (set them in the .sh file), e.g.
#   ID=s1_01 SEED=1 JII12=23.6 JII2=10.6 JI2I1=16.1 JII=27.6 julia --project=. sweep/run_config.jl
# Unset I→I strengths keep the defaults of InitializationParameters()
parse_float(key, default) = parse(Float64, get(ENV, key, string(default)))
parse_int(key, default) = parse(Int, get(ENV, key, string(default)))

defaults = InitializationParameters()
env_params = Dict(
        "id"    => get(ENV, "ID", "test"),              # Run name (file names)
        "seed"  => parse_int("SEED", 1),                # Seed for weights, assemblies, stimulation and noise
        "T"     => parse_int("T", 1_500_000),           # Training length (ms): stimulation + spontaneous rest
        "Teval" => parse_int("TEVAL", 50_000),          # Length of each evaluation run (ms)
        "jii"   => parse_float("JII", defaults.jii),    # I1→I1 (pF)
        "jii12" => parse_float("JII12", defaults.jii12),# I1→I2 (pF)
        "jii2"  => parse_float("JII2", defaults.jii2),  # I2→I2 (pF)
        "ji2i1" => parse_float("JI2I1", defaults.ji2i1),# I2→I1 (pF)
)
descr = get(ENV, "DESCR", "stage1")
save_folder = get(ENV, "OUTDIR", joinpath(@__DIR__, "results", descr))
id, seed, T, Teval = env_params["id"], env_params["seed"], env_params["T"], env_params["Teval"]

init = InitializationParameters(jii=env_params["jii"], jii12=env_params["jii12"], jii2=env_params["jii2"], ji2i1=env_params["ji2i1"])
Ne, Ni2 = init.Ne, init.Ni2
@info "I-to-I sweep '$descr'" id seed T Teval init.jii init.jii12 init.jii2 init.ji2i1

# --- Training: stimulation of 5 sequences, then spontaneous rest (I2 plasticity off after the last stimulation) ---
Random.seed!(seed)
stim = makeStimSeq(5, 20, seq_len=4)
t_start = time()
# Spike times are not stored during training (Nspikes=1): keeps memory at ~1.3 GB per run
_, weights, popmembers, weightsEE, weightsIE, weightsEI = simnew(stim, T; init=init, simp=SimulationParameters(Nspikes=1), progress=false)
GC.gc()
t_train = (time() - t_start) / 3600
@info "Training finished in $(round(t_train, digits=2)) h"

# --- Evaluation: spontaneous and evoked activity, iSTDP₂ and eiSTDP frozen ---
simp_eval = SimulationParameters(Nspikes=ceil(Int, Teval / 1000 * 100))     # Up to 100 Hz per neuron
Random.seed!(seed + 10_000)
times_sp, _ = sim(zeros(4, 20), copy(weights), popmembers, Teval; init=init, simp=simp_eval, plastic_i2=false, progress=false)
GC.gc()
Random.seed!(seed + 20_000)
stim_ev = makeStimSeq_brief(Teval)          # Brief stimulation of the 1st assembly of each sequence
times_ev, _ = sim(stim_ev, copy(weights), popmembers, Teval; init=init, simp=simp_eval, plastic_i2=false, progress=false)
GC.gc()

# --- Metrics ---
Npop = size(popmembers, 2)
egroups = [members(popmembers, ii) for ii = 1:Npop]
i2groups = find_i2_groups(weights, popmembers; Ni2=Ni2)
rates_sp = group_rates(times_sp, egroups, Teval)
rates_ev = group_rates(times_ev, egroups, Teval)

metrics = Dict{String, Any}()
for (tag, lowlim) in (("", 0.), ("_thr3", 3.))      # Thesis Q (any dominant assembly) and Q with a 3 Hz floor
    Q, pseq, DD, Nact = calculateQ(dominant(rates_sp; lowlim=lowlim))
    metrics["Q$tag"] = Q
    metrics["pseq$tag"] = pseq
    metrics["DD$tag"] = DD
    metrics["Nact_total$tag"] = sum(Nact)
    metrics["Nact_silent$tag"] = count(==(0), Nact)
end
metrics["evoked_progress"], metrics["evoked_full"] = evoked_replay(dominant(rates_ev; lowlim=3.), stim_ev)
for (k, v) in pairs(structure_metrics(weights, popmembers, i2groups; Ne=Ne, Ni2=Ni2))
    metrics[string(k)] = v
end
for (k, v) in pairs(population_rates(times_sp, popmembers, Teval; Ne=Ne, Ni2=Ni2))
    metrics["spont_" * string(k)] = v
end
metrics["hours"] = (time() - t_start) / 3600
@info "Q = $(round(metrics["Q"], digits=3)), Q_thr3 = $(round(metrics["Q_thr3"], digits=3)), evoked progress = $(round(metrics["evoked_progress"], digits=3))"

# --- Save ---
# network/weights: w[pre, post] (final); popmembers[:, k]: E cells of assembly k (zero-padded); i2groups[k]: I2 cells of group k
# trackers: weightsEE / weightsIE / weightsEI as returned by sim
# activity: spike times (Ncells × max spikes, zero-padded) of the spontaneous and evoked evaluation runs
mkpath(save_folder)
# Compressed (weights and spike matrices are mostly zeros); chunks ≤ ~200 MB (HDF5 limit 4 GB per chunk)
chunkfor(x) = (size(x)[1:end-1]..., clamp(div(200_000_000, sizeof(eltype(x)) * prod(size(x)[1:end-1])), 1, size(x)[end]))
writec(g, name, x) = (g[name, chunk=chunkfor(x), deflate=3] = x)

h5open(joinpath(save_folder, "$id.h5"), "w") do fid
    net = create_group(fid, "network")
    writec(net, "weights", Float32.(weights))
    net["popmembers"] = popmembers
    net["i2groups"] = i2groups
    trk = create_group(fid, "trackers")
    writec(trk, "weightsEE", Float32.(weightsEE))
    writec(trk, "weightsIE", Float32.(weightsIE))
    writec(trk, "weightsEI", Float32.(weightsEI))
    act = create_group(fid, "activity")
    writec(act, "times_spont", Float32.(times_sp))     # Float32 is enough for t ≤ Teval (~0.004 ms resolution)
    writec(act, "times_evoked", Float32.(times_ev))
    act["stim_evoked"] = stim_ev                        # rows: assembly, start (ms), end (ms), rate (kHz)
    met = create_group(fid, "metrics")
    for (k, v) in metrics
        met[k] = v
    end
    prm = create_group(fid, "params")
    for (k, v) in env_params
        prm[k] = v
    end
end
# Metrics also as key=value text (quick aggregation over the sweep; its existence marks the run as done)
open(joinpath(save_folder, "$id.txt"), "w") do io
    for (k, v) in sort(collect(merge(env_params, metrics)), by=first)
        println(io, k, "=", v)
    end
end
@info "Saved to $(joinpath(save_folder, "$id.h5"))"
