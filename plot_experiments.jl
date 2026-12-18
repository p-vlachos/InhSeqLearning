using CairoMakie
using Statistics

#################################################################
###   Plots of the masking, wave, plasticity-window and       ###
###   spontaneous-plasticity experiments                      ###
#################################################################
# Reads the .txt files copied from the cluster (data/cluster/sims/<experiment>) and saves PNGs to figures/experiments.
# Each experiment is plotted only if its folder exists.
data_folder = get(ENV, "DATA", joinpath(@__DIR__, "data", "cluster", "sims"))
fig_folder = get(ENV, "FIGS", joinpath(@__DIR__, "figures", "experiments"))
mkpath(fig_folder)

c1, c2, c3, c4 = "#257de0", "#f47230", "#00b894", "#f2a600"      # Validated categorical slots 1-4 (all labeled directly)
c_text, c_grid = "#191919", "#e5e5e5"
set_theme!(Theme(fontsize=14, Axis=(xgridcolor=c_grid, ygridcolor=c_grid, topspinevisible=false, rightspinevisible=false)))

function readTxt(file)
    res = Dict{String, Any}()
    for line in eachline(file)
        k, v = split(line, " = ", limit=2)
        vals = tryparse.(Float64, split(v, ", "))
        res[k] = any(isnothing, vals) ? v : (length(vals) == 1 ? vals[1] : vals)
    end
    return res
end
loadFolder(name) = isdir(joinpath(data_folder, name)) ?
    [readTxt(f) for f in readdir(joinpath(data_folder, name), join=true) if endswith(f, ".txt")] : Dict{String, Any}[]

# --- Masking: one row of panels per measure, x = input factor, one line per manipulated population ---
runs = loadFolder("masking")
if !isempty(runs)
    is(r, e, i1, i2) = (r["ext_e"], r["ext_i1"], r["ext_i2"]) == (e, i1, i2)
    base = filter(r -> is(r, 1., 1., 1.), runs)
    scans = [("E", c1, r -> r["ext_e"], r -> r["ext_i1"] == 1 && r["ext_i2"] == 1),
             ("I₁", c2, r -> r["ext_i1"], r -> r["ext_e"] == 1 && r["ext_i2"] == 1),
             ("I₂", c3, r -> r["ext_i2"], r -> r["ext_e"] == 1 && r["ext_i1"] == 1),
             ("I₁ and I₂", c4, r -> r["ext_i1"], r -> r["ext_e"] == 1 && r["ext_i1"] == r["ext_i2"])]
    measures = [("Q", "Q (spontaneous)"), ("evoked_progress", "Evoked replay (cue)"), ("wave_chain3", "Chains ≥ 3 after a wave"),
                ("rate_Emem", "E rate, assemblies (Hz)"), ("rate_I1", "I₁ rate (Hz)"), ("rate_I2", "I₂ rate (Hz)")]
    fig = Figure(size=(1300, 720))
    for (n, (key, label)) in enumerate(measures)
        ax = Axis(fig[cld(n, 3), mod1(n, 3)], title=label, xlabel=(n > 3) ? "Factor on the external input" : "")
        for (name, c, xf, sel) in scans
            rs = sort(filter(r -> sel(r) && haskey(r, key), runs), by=xf)
            isempty(rs) && continue
            lines!(ax, xf.(rs), [r[key] for r in rs], color=c, linewidth=2)
            scatter!(ax, xf.(rs), [r[key] for r in rs], color=c, markersize=9, strokecolor=:white, strokewidth=2, label=name)
        end
        (key == "Q") && hlines!(ax, [1/19], color=:gray60, linestyle=:dash, linewidth=1.5)
        (key == "wave_chain3") && !isempty(base) && haskey(base[1], "control_chain3") &&
            hlines!(ax, [base[1]["control_chain3"]], color=:gray60, linestyle=:dash, linewidth=1.5)
        (n == 1) && axislegend(ax, "Input scaled", position=:rt, framevisible=false, labelsize=12, titlesize=12)
    end
    Label(fig[0, :], "Masking: external input scaled per population (dashed: chance / no-wave control)", fontsize=15, color=c_text)
    save(joinpath(fig_folder, "masking.png"), fig, px_per_unit=2)
    @info "masking.png ($(length(runs)) runs)"
end

# --- Waves: chain length after waves vs amplitude, one line per sweep time, for each masked condition folder ---
for folder in filter(startswith("waves_"), isdir(data_folder) ? readdir(data_folder) : String[])
    local runs = loadFolder(folder)
    isempty(runs) && continue
    local fig = Figure(size=(1100, 400))
    for (n, (key, ctrl, label)) in enumerate((("wave_chain3", "control_chain3", "Fraction of waves followed by a chain ≥ 3"),
                                               ("wave_chain_mean", "control_chain_mean", "Mean chain length after a wave")))
        ax = Axis(fig[1, n], title=label, xlabel="Wave amplitude (kHz extra to E)", xscale=log2)
        for (sweep, c) in zip(sort(unique([r["wave_sweep"] for r in runs])), (c1, c2, c3, c4))
            rs = sort(filter(r -> r["wave_sweep"] == sweep, runs), by=r -> r["wave_amp"])
            lines!(ax, [r["wave_amp"] for r in rs], [r[key] for r in rs], color=c, linewidth=2)
            scatter!(ax, [r["wave_amp"] for r in rs], [r[key] for r in rs], color=c, markersize=9, strokecolor=:white, strokewidth=2,
                     label=(sweep == 0) ? "synchronous" : "sweep $(Int(sweep)) ms")
        end
        hlines!(ax, [mean(r[ctrl] for r in runs)], color=:gray60, linestyle=:dash, linewidth=1.5)
        (n == 1) && axislegend(ax, position=:lt, framevisible=false, labelsize=12)
    end
    Label(fig[0, :], "Unmasking by input waves ($folder; dashed: control times between waves)", fontsize=15, color=c_text)
    save(joinpath(fig_folder, "$folder.png"), fig, px_per_unit=2)
    @info "$folder.png ($(length(runs)) runs)"
end

# --- Plasticity windows: Q / evoked replay per condition (dots = seeds) ---
runs = loadFolder("windows")
if !isempty(runs)
    conds = [("standard", ("always", "always", "training", "training")), ("all: stim", ("stim", "stim", "stim", "stim")),
             ("all: rest", ("rest", "rest", "rest", "rest")), ("I₂ rules: stim", ("always", "always", "stim", "stim")),
             ("I₂ rules: rest", ("always", "always", "rest", "rest")), ("off after training", ("training", "training", "training", "training")),
             ("on after training", ("always", "always", "always", "always"))]
    key4(r) = (r["vstdp"], r["istdp1"], r["istdp2"], r["eistdp"])
    fig = Figure(size=(1300, 420))
    for (n, (key, label)) in enumerate((("Q", "Q (spontaneous)"), ("evoked_progress", "Evoked replay"), ("ff_hit", "I₂ groups sparing the next assembly")))
        ax = Axis(fig[1, n], title=label, xticks=(1:length(conds), first.(conds)), xticklabelrotation=π/4)
        for (k, (_, w)) in enumerate(conds)
            vals = [r[key] for r in runs if key4(r) == w]
            isempty(vals) && continue
            scatter!(ax, fill(k, length(vals)), vals, color=c1, markersize=10, strokecolor=:white, strokewidth=2)
            lines!(ax, [k - 0.25, k + 0.25], fill(mean(vals), 2), color=c_text, linewidth=2)
        end
        (key == "Q") && hlines!(ax, [1/19], color=:gray60, linestyle=:dash, linewidth=1.5)
    end
    Label(fig[0, :], "Plasticity windows during training (dots: seeds, bar: mean; evaluation fully frozen)", fontsize=15, color=c_text)
    save(joinpath(fig_folder, "windows.png"), fig, px_per_unit=2)
    @info "windows.png ($(length(runs)) runs)"
end

# --- Spontaneous plasticity: measures over time, one line per rule ---
runs = loadFolder("spont_stdp")
if !isempty(runs)
    rules = [("none", :gray50), ("vstdp", c1), ("istdp1", c2), ("istdp2", c3), ("eistdp", c4), ("all", c_text)]
    names = Dict("none" => "none (control)", "vstdp" => "E→E (vSTDP)", "istdp1" => "I₁→E (iSTDP₁)", "istdp2" => "I₂→E (iSTDP₂)",
                 "eistdp" => "E→I₂ (eiSTDP)", "all" => "all rules")
    measures = [("Q", "Q (spontaneous)"), ("evoked_progress", "Evoked replay"), ("EE_own", "E→E within assembly (pF)"),
                ("I2E_own", "I₂ group → own assembly (pF)"), ("I2E_next", "I₂ group → next assembly (pF)"), ("EI2_own", "Assembly → own I₂ group (pF)")]
    fig = Figure(size=(1300, 720))
    for (n, (key, label)) in enumerate(measures)
        ax = Axis(fig[cld(n, 3), mod1(n, 3)], title=label, xlabel=(n > 3) ? "Spontaneous activity with plasticity (s)" : "")
        for (rule, c) in rules
            r = findfirst(r -> r["rule"] == rule, runs)
            isnothing(r) && continue
            lines!(ax, runs[r]["t_spont_s"], runs[r][key], color=c, linewidth=2, label=names[rule])
        end
        (n == 1) && axislegend(ax, position=:lb, framevisible=false, labelsize=11)
    end
    Label(fig[0, :], "Spontaneous activity with one plasticity rule left on (evaluated with all plasticity frozen)", fontsize=15, color=c_text)
    save(joinpath(fig_folder, "spont_stdp.png"), fig, px_per_unit=2)
    @info "spont_stdp.png ($(length(runs)) runs)"
end

# --- I→I plasticity on the trained network: measures over time; color = one parameter, line style = another ---
runs = loadFolder("ii_stdp_spont")
ii_measures = [("Q", "Q (spontaneous)"), ("evoked_progress", "Evoked replay"), ("rate_I2", "I₂ rate, spontaneous (Hz)"),
               ("I1I2_mean", "I₁→I₂ mean (pF)"), ("I2I2_own", "I₂→I₂ within an I₂ group (pF)"), ("I2I2_other", "I₂→I₂ between sequences (pF)")]
styles = [:solid, :dash, :dot]
for (name, sel, colkey, collabel, stykey, stylabel, title) in (
        ("ii_stdp_spont_i1i2", r -> r["rule"] == "istdp12", "r0_i2", v -> "target $(v) Hz", "eta_i12", v -> "η $(v)",
         "I₁→I₂ plasticity (Hebbian, target I₂ rate) on the trained network"),
        ("ii_stdp_spont_i2i2", r -> occursin("istdp22", r["rule"]), "eta_i22", v -> "η $(v)", "asym_i22",
         v -> (v == "true") ? "asymmetric" : "symmetric", "I₂→I₂ plasticity (anti-Hebbian) on the trained network; gray: with I₁→I₂ (η 0.1, 1 Hz)"))
    local rs = filter(sel, runs)
    isempty(rs) && continue
    colvals = sort(unique(r[colkey] for r in rs if !occursin(",", r["rule"]) && !occursin("+", r["rule"])))
    stylevals = sort(unique(string(r[stykey]) for r in rs))
    local fig = Figure(size=(1300, 720))
    for (n, (key, label)) in enumerate(ii_measures)
        ax = Axis(fig[cld(n, 3), mod1(n, 3)], title=label, xlabel=(n > 3) ? "Spontaneous activity with plasticity (s)" : "")
        for r in rs
            haskey(r, key) || continue
            combo = occursin("+", r["rule"]) || occursin(",", r["rule"])
            c = combo ? :gray50 : (c1, c2, c3, c4)[findfirst(==(r[colkey]), colvals)]
            ls = styles[findfirst(==(string(r[stykey])), stylevals)]
            lines!(ax, r["t_spont_s"], r[key], color=c, linestyle=ls, linewidth=2)
        end
        (key == "Q") && hlines!(ax, [1/19], color=:gray60, linestyle=:dash, linewidth=1)
    end
    leg = [LineElement(color=c, linewidth=2) for c in (c1, c2, c3, c4)[1:length(colvals)]]
    append!(leg, [LineElement(color=:gray30, linestyle=s, linewidth=2) for s in styles[1:length(stylevals)]])
    Legend(fig[1:2, 4], leg, vcat(collabel.(colvals), stylabel.(stylevals)), framevisible=false, labelsize=12)
    Label(fig[0, :], title, fontsize=15, color=c_text)
    save(joinpath(fig_folder, "$name.png"), fig, px_per_unit=2)
    @info "$name.png ($(length(rs)) runs)"
end

# --- I→I plasticity during training: one dot per condition ---
runs = loadFolder("ii_stdp_train")
if !isempty(runs)
    cond(r) = join(filter(!isempty, [(r["istdp12"] == "never") ? "" : "I₁→I₂ $(r["istdp12"]), $(r["r0_i2"]) Hz",
                                     (r["istdp22"] == "never") ? "" : "I₂→I₂ $(r["istdp22"]), " * ((r["asym_i22"] == "true") ? "asym" : "sym")]), " + ")
    runs = sort(runs, by=cond)
    labels = unique(cond.(runs))
    fig = Figure(size=(1300, 480))
    for (n, (key, label)) in enumerate((("Q", "Q (spontaneous)"), ("evoked_progress", "Evoked replay"), ("rate_I2", "I₂ rate (Hz)"), ("I1I2_mean", "I₁→I₂ mean (pF)")))
        ax = Axis(fig[1, n], title=label, xticks=(1:length(labels), labels), xticklabelrotation=π/4)
        for r in runs
            haskey(r, key) && scatter!(ax, [findfirst(==(cond(r)), labels)], [r[key]], color=c1, markersize=10, strokecolor=:white, strokewidth=2)
        end
        (key == "Q") && hlines!(ax, [1/19], color=:gray60, linestyle=:dash, linewidth=1)
    end
    Label(fig[0, :], "I→I plasticity during training (evaluation fully frozen; best I→I setting without it: Q ≈ 0.37)", fontsize=15, color=c_text)
    save(joinpath(fig_folder, "ii_stdp_train.png"), fig, px_per_unit=2)
    @info "ii_stdp_train.png ($(length(runs)) runs)"
end
@info "Figures in $fig_folder"
