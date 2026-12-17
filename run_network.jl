using InhSequences
using Dates
using HDF5
using Random

#################################################################
###   Inhibition-controlled sequences: train one network on   ###
###   5 sequences of 4 assemblies, then evaluate it (Q,       ###
###   evoked replay, structure) with I2 plasticity frozen     ###
#################################################################
# Settings come from environment variables (set them in the .sh file), e.g.
#   JII12=30 JII2=20 JI2I1=10 JII=16.2 SEED=1 julia --project=. run_network.jl
# I→I strengths not given keep the defaults of InitializationParameters()
# Optional: plasticity windows per rule during training (always / never / training / after / stim / rest; see `sim`),
#   VSTDP (E→E), ISTDP1 (I1→E), ISTDP2 (I2→E), EISTDP (E→I2); EVAL_FROZEN=true freezes all plasticity during evaluation.
#   They appear in the parameters (and the file name) only when set.
parse_float(key, default) = parse(Float64, get(ENV, key, string(default)))
parse_int(key, default) = parse(Int, get(ENV, key, string(default)))

defaults = InitializationParameters()
env_params = Dict{String, Any}(
        "jii"         => parse_float("JII", defaults.jii),         # I1→I1 (pF)
        "jii12"       => parse_float("JII12", defaults.jii12),     # I1→I2 (pF)
        "jii2"        => parse_float("JII2", defaults.jii2),       # I2→I2 (pF)
        "ji2i1"       => parse_float("JI2I1", defaults.ji2i1),     # I2→I1 (pF)
        "random_seed" => parse_int("SEED", 1),                     # Seed for weights, assemblies, stim order and noise
        "T"           => parse_int("T", 1_500_000),                # Training: stimulation, then spontaneous activity (ms)
        "Teval"       => parse_int("TEVAL", 50_000),               # Each evaluation run (spontaneous / evoked; ms)
)
window_keys = ("VSTDP" => :vstdp, "ISTDP1" => :istdp1, "ISTDP2" => :istdp2, "EISTDP" => :eistdp)
windows = NamedTuple(rule => Symbol(ENV[key]) for (key, rule) in window_keys if haskey(ENV, key))
for (key, rule) in window_keys
    haskey(ENV, key) && (env_params[lowercase(key)] = ENV[key])
end
eval_frozen = lowercase(get(ENV, "EVAL_FROZEN", "false")) in ("true", "1", "yes")
haskey(ENV, "EVAL_FROZEN") && (env_params["eval_frozen"] = eval_frozen)
descr = get(ENV, "DESCR", "ii_sweep")
random_seed, T, Teval = env_params["random_seed"], env_params["T"], env_params["Teval"]
init = InitializationParameters(jii=env_params["jii"], jii12=env_params["jii12"], jii2=env_params["jii2"], ji2i1=env_params["ji2i1"])

@info "InhSeq simulation '$descr'" random_seed T Teval init.jii init.jii12 init.jii2 init.ji2i1 windows eval_frozen

# --- Training ---
t_start = time()
Random.seed!(random_seed)
stim = makeStimSeq(5, 20, seq_len=4)
# Spike times are not stored during training (Nspikes=1): ~1.3 GB per run instead of several GB
_, weights, popmembers, weightsEE, weightsIE, weightsEI = simnew(stim, T; init=init, simp=SimulationParameters(Nspikes=1), windows=windows, progress=false)
@info "Training finished in $(round((time() - t_start) / 60, digits=1)) min"

# --- Evaluation (spontaneous + evoked; iSTDP₂/eiSTDP frozen, or all plasticity with EVAL_FROZEN=true) ---
metrics, times_sp, times_ev, stim_ev = evaluateNetwork(weights, popmembers; init=init, Teval=Teval, seed=random_seed, frozen=eval_frozen)
@info "Q = $(round(metrics["Q"], digits=3)), Q (3 Hz) = $(round(metrics["Q_thr3"], digits=3)), evoked replay = $(round(metrics["evoked_progress"], digits=3))"

# --- Save ---
# network: weights w[pre, post] (final), popmembers[:, k]: E cells of assembly k (zero-padded)
# activity: spike times (Ncells × max spikes, zero-padded) of the spontaneous and evoked evaluation runs
save_folder = joinpath(@__DIR__, "data", "sims", descr)
mkpath(save_folder)
save_name = join(("$(k)=$(env_params[k])" for k in sort(collect(keys(env_params)))), "_")
# Compressed (weights and spike matrices are mostly zeros); chunks ≤ ~200 MB (HDF5 limit 4 GB per chunk)
chunkfor(x) = (size(x)[1:end-1]..., clamp(div(200_000_000, sizeof(eltype(x)) * prod(size(x)[1:end-1])), 1, size(x)[end]))
writec(g, name, x) = (g[name, chunk=chunkfor(x), deflate=3] = x)

h5open(joinpath(save_folder, save_name * ".h5"), "w") do fid
    net = create_group(fid, "network")
    writec(net, "weights", Float32.(weights))
    net["popmembers"] = popmembers
    trk = create_group(fid, "trackers")
    writec(trk, "weightsEE", Float32.(weightsEE))
    writec(trk, "weightsIE", Float32.(weightsIE))
    writec(trk, "weightsEI", Float32.(weightsEI))
    act = create_group(fid, "activity")
    writec(act, "times_spont", Float32.(times_sp))     # Float32 is enough for t ≤ Teval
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
# Parameters + metrics also as a small text file (easy to copy back and compare)
open(joinpath(save_folder, save_name * ".txt"), "w") do io
    for (k, v) in sort(collect(merge(env_params, metrics)), by=first)
        println(io, k, " = ", v)
    end
end
@info "Saved to $(joinpath(save_folder, save_name)).h5 ($(round((time() - t_start) / 3600, digits=2)) h)"
