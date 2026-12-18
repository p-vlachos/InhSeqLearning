using InhSequences
using Dates
using HDF5
using Random

#################################################################
###   Spontaneous activity with plasticity left on: a trained ###
###   network runs without stimulation with one rule (or all, ###
###   or none) active; after every block the network is       ###
###   evaluated with all plasticity frozen                    ###
#################################################################
# Settings come from environment variables (set them in the .sh file), e.g.
#   NETWORK=data/sims/ii_sweep2/<file>.h5 RULE=vstdp julia --project=. run_spont_stdp.jl
# RULE: none, vstdp (E→E), istdp1 (I1→E), istdp2 (I2→E), eistdp (E→I2), istdp12 (I1→I2), istdp22 (I2→I2),
#       all (the 4 standard rules), or a comma-separated list, e.g. RULE=istdp12,istdp22
# Parameters of the I→I rules (only used, and only in the file name, when set):
#   ETA_I12 (pA), R0_I2 (target I2 rate, Hz), ETA_I22 (pA), ASYM_I22 (true: asymmetric, false: symmetric)
parse_int(key, default) = parse(Int, get(ENV, key, string(default)))

network_file = ENV["NETWORK"]                       # Trained network (.h5 written by run_network.jl)
env_params = Dict{String, Any}(
        "rule"        => get(ENV, "RULE", "none"),
        "Tspont"      => parse_int("TSPONT", 600_000),  # Total spontaneous activity with plasticity (ms)
        "Tblock"      => parse_int("TBLOCK", 100_000),  # Evaluation after every block (ms)
        "Teval"       => parse_int("TEVAL", 50_000),    # Each evaluation run (spontaneous / evoked; ms)
        "random_seed" => parse_int("SEED", 1),
)
descr = get(ENV, "DESCR", "spont_stdp")
rule, Tspont, Tblock, Teval, seed = env_params["rule"], env_params["Tspont"], env_params["Tblock"], env_params["Teval"], env_params["random_seed"]
rules = (:vstdp, :istdp1, :istdp2, :eistdp, :istdp12, :istdp22)
active = (rule == "all") ? rules[1:4] : (rule == "none") ? () : Tuple(Symbol.(strip.(split(rule, ","))))
all(in(rules), active) || error("RULE must be none, all, or (a comma-separated list of) $(join(rules, ", "))")
windows = merge(FROZEN, NamedTuple(r => :always for r in active))
# I→I rule parameters (PlasticityParameters defaults unless set)
plast_keys = ("ETA_I12" => "eta_i12", "R0_I2" => "r0_i2", "ETA_I22" => "eta_i22", "ASYM_I22" => "asym_i22")
for (key, name) in plast_keys
    haskey(ENV, key) && (env_params[name] = (name == "asym_i22") ? parse(Bool, ENV[key]) : parse(Float64, ENV[key]))
end
pd = PlasticityParameters()
plast = PlasticityParameters(eta_i12=get(env_params, "eta_i12", pd.eta_i12), r0_i2=get(env_params, "r0_i2", pd.r0_i2 * 1000) / 1000,
                             eta_i22=get(env_params, "eta_i22", pd.eta_i22), asym_i22=get(env_params, "asym_i22", pd.asym_i22))
mod(Tspont, Tblock) == 0 || error("TSPONT must be a multiple of TBLOCK")

fid = h5open(network_file, "r")
weights = Float64.(read(fid["network"]["weights"]))
popmembers = read(fid["network"]["popmembers"])
net_params = Dict(k => read(fid["params"][k]) for k in keys(fid["params"]))
close(fid)
init = InitializationParameters(jii=net_params["jii"], jii12=net_params["jii12"], jii2=net_params["jii2"], ji2i1=net_params["ji2i1"])
env_params["network"] = basename(network_file)
@info "Spontaneous plasticity '$descr'" network_file rule windows Tspont Tblock plast.eta_i12 plast.r0_i2 plast.eta_i22 plast.asym_i22

# Plasticity starts 1 s into each block (stdpdelay): the initial transient of each new block is not learned from
simp_plastic = SimulationParameters(Nspikes=1, stdpdelay=1_000)
Nblocks = div(Tspont, Tblock)
history = Dict{String, Vector{Float64}}()
record!(d) = for (k, v) in d; push!(get!(history, k, Float64[]), Float64(v)); end
t_start = time()
for block = 0:Nblocks
    if block > 0       # Spontaneous activity with the chosen rule(s) active
        Random.seed!(seed + block)
        _, w, _ = sim(zeros(4, size(popmembers, 2)), weights, popmembers, Tblock; init=init, simp=simp_plastic,
                      windows=windows, plast=plast, progress=false)
        global weights = w
    end
    # Evaluation, all plasticity frozen (same noise seed every time: differences come from the weights)
    metrics, _ = evaluateNetwork(weights, popmembers; init=init, Teval=Teval, seed=seed, frozen=true)
    record!(metrics)
    record!(structure_summary(weights, popmembers; Ne=init.Ne, Ni2=init.Ni2))
    history_t = get!(history, "t_spont_s", Float64[]); push!(history_t, block * Tblock / 1000)
    @info "Block $block / $Nblocks: Q = $(round(metrics["Q"], digits=3)), evoked = $(round(metrics["evoked_progress"], digits=3)) ($(round((time() - t_start) / 3600, digits=2)) h)"
end

# --- Save: metrics and structure after every block (vectors over blocks), final weights ---
save_folder = joinpath(@__DIR__, "data", "sims", descr)
mkpath(save_folder)
extra = join(("_$(name)=$(env_params[name])" for (_, name) in plast_keys if haskey(env_params, name)))
save_name = "rule=$(replace(rule, "," => "+"))_Tspont=$(Tspont)$(extra)_random_seed=$(seed)"
h5open(joinpath(save_folder, save_name * ".h5"), "w") do fid
    net = create_group(fid, "network")
    net["weights", chunk=(size(weights, 1), 200), deflate=3] = Float32.(weights)
    net["popmembers"] = popmembers
    his = create_group(fid, "history")
    for (k, v) in history
        his[k] = v
    end
    prm = create_group(fid, "params")
    for (k, v) in env_params
        prm[k] = v
    end
end
open(joinpath(save_folder, save_name * ".txt"), "w") do io
    for (k, v) in sort(collect(env_params), by=first)
        println(io, k, " = ", v)
    end
    for (k, v) in sort(collect(history), by=first)
        println(io, k, " = ", join(round.(v, sigdigits=4), ", "))
    end
end
@info "Saved to $(joinpath(save_folder, save_name)).h5 ($(round((time() - t_start) / 3600, digits=2)) h)"
