using InhSequences
using Dates
using HDF5
using Random

#################################################################
###   Masking / unmasking of learned sequences in a trained   ###
###   network (all plasticity frozen):                        ###
###   - spontaneous activity with scaled external input to    ###
###     E, I1 and I2 (are the sequences masked?)              ###
###   - brief stimulation of the first assembly (unmasked by  ###
###     a cue?)                                               ###
###   - transient input waves, SWR-like (unmasked by a change ###
###     of the background?)                                   ###
#################################################################
# Settings come from environment variables (set them in the .sh file), e.g.
#   NETWORK=data/sims/ii_sweep2/<file>.h5 EXT_E=0.9 EXT_I1=1.2 EXT_I2=1 julia --project=. run_masking.jl
parse_float(key, default) = parse(Float64, get(ENV, key, string(default)))
parse_int(key, default) = parse(Int, get(ENV, key, string(default)))

network_file = ENV["NETWORK"]                               # Trained network (.h5 written by run_network.jl)
env_params = Dict{String, Any}(
        "ext_e"      => parse_float("EXT_E", 1.),           # Factor on the external rate to E (base 4.5 kHz)
        "ext_i1"     => parse_float("EXT_I1", 1.),          # Factor on the external rate to I1 (base 2.25 kHz)
        "ext_i2"     => parse_float("EXT_I2", 1.),          # Factor on the external rate to I2 (base 2.25 kHz)
        "runs"       => get(ENV, "RUNS", "spont,evoked,wave"),  # Which runs (comma-separated: spont, evoked, wave)
        "wave_amp"   => parse_float("WAVE_AMP", 4.),        # Wave: extra external rate at the peak (kHz)
        "wave_sigma" => parse_float("WAVE_SIGMA", 10.),     # Wave: width of the pulse in each cell (ms)
        "wave_sweep" => parse_float("WAVE_SWEEP", 50.),     # Wave: time to sweep over all target cells (ms; 0: synchronous)
        "wave_target"=> get(ENV, "WAVE_TARGET", "E"),       # Wave: E, I1, I2, I or all
        "wave_interval" => parse_float("WAVE_INTERVAL", 1_000.),   # Wave: one every ... ms
        "random_seed"=> parse_int("SEED", 1),               # Seed for the noise of the evaluation runs
        "Teval"      => parse_int("TEVAL", 50_000),         # Length of each run (ms)
)
descr = get(ENV, "DESCR", "masking")
runs = Tuple(Symbol.(strip.(split(env_params["runs"], ","))))
all(r -> r in (:spont, :evoked, :wave), runs) || error("RUNS must contain only spont, evoked, wave")
ext_scale = (E=env_params["ext_e"], I1=env_params["ext_i1"], I2=env_params["ext_i2"])
waves = (:wave in runs) ? (amp=env_params["wave_amp"], sigma=env_params["wave_sigma"], sweep=env_params["wave_sweep"],
                           target=Symbol(env_params["wave_target"]), interval=env_params["wave_interval"]) : nothing

# --- Trained network and its parameters ---
fid = h5open(network_file, "r")
weights = Float64.(read(fid["network"]["weights"]))
popmembers = read(fid["network"]["popmembers"])
net_params = Dict(k => read(fid["params"][k]) for k in keys(fid["params"]))
close(fid)
init = InitializationParameters(jii=net_params["jii"], jii12=net_params["jii12"], jii2=net_params["jii2"], ji2i1=net_params["ji2i1"])
env_params["network"] = basename(network_file)
@info "Masking '$descr'" network_file ext_scale runs waves

# --- Runs (all plasticity frozen) ---
t_start = time()
out = evaluateNetwork(weights, popmembers; init=init, Teval=env_params["Teval"], seed=env_params["random_seed"],
                      frozen=true, ext_scale=ext_scale, waves=waves, runs=filter(!=(:wave), runs))
metrics, times_sp, times_ev, stim_ev = out[1:4]
times_wv, wv = isnothing(waves) ? (nothing, nothing) : out[5:6]
for k in ("Q", "evoked_progress", "wave_chain_mean", "control_chain_mean")
    haskey(metrics, k) && @info "$k = $(round(metrics[k], digits=3))"
end

# --- Save ---
save_folder = joinpath(@__DIR__, "data", "sims", descr)
mkpath(save_folder)
name_keys = ("ext_e", "ext_i1", "ext_i2", "random_seed")
(:wave in runs) && (name_keys = (name_keys..., "wave_amp", "wave_sweep", "wave_sigma", "wave_target"))
save_name = join(("$(k)=$(env_params[k])" for k in name_keys), "_")
chunkfor(x) = (size(x)[1:end-1]..., clamp(div(200_000_000, sizeof(eltype(x)) * prod(size(x)[1:end-1])), 1, size(x)[end]))
writec(g, name, x) = (g[name, chunk=chunkfor(x), deflate=3] = x)

h5open(joinpath(save_folder, save_name * ".h5"), "w") do fid
    act = create_group(fid, "activity")
    act["popmembers"] = popmembers
    isnothing(times_sp) || writec(act, "times_spont", Float32.(times_sp))
    isnothing(times_ev) || (writec(act, "times_evoked", Float32.(times_ev)); act["stim_evoked"] = stim_ev)
    if !isnothing(times_wv)
        writec(act, "times_wave", Float32.(times_wv))
        act["wave_t0"] = [w.t0 for w in wv]
    end
    met = create_group(fid, "metrics")
    for (k, v) in metrics
        met[k] = v
    end
    prm = create_group(fid, "params")
    for (k, v) in env_params
        prm[k] = v
    end
end
open(joinpath(save_folder, save_name * ".txt"), "w") do io
    for (k, v) in sort(collect(merge(env_params, metrics)), by=first)
        println(io, k, " = ", v)
    end
end
@info "Saved to $(joinpath(save_folder, save_name)).h5 ($(round((time() - t_start) / 3600, digits=2)) h)"
