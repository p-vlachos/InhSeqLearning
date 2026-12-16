using InhSequences
using CairoMakie
using HDF5
using Statistics

#################################################################
###   Plots of the I→I sweep (stage 1 + stage 2)              ###
#################################################################
# Reads the .txt (metrics) and .h5 (spike times) files copied from the cluster and saves PNGs to figures/ii_sweep
data_folder = joinpath(@__DIR__, "data", "cluster", "sims")
fig_folder = joinpath(@__DIR__, "figures", "ii_sweep")
mkpath(fig_folder)

# Colors (validated categorical slots 1-3) and text
c_stage1, c_stage2, c_default = "#257de0", "#f47230", "#00b894"
c_text, c_grid = "#191919", "#e5e5e5"
set_theme!(Theme(fontsize=14, Axis=(xgridcolor=c_grid, ygridcolor=c_grid, topspinevisible=false, rightspinevisible=false)))

# --- Load metrics (only full-length runs, T = 1.5e6 ms) ---
function readRun(file)
    res = Dict{String, Float64}()
    for line in eachline(file)
        k, v = split(line, " = ")
        res[k] = parse(Float64, v)
    end
    return res
end
loadStage(name) = [readRun(f) => replace(f, ".txt" => ".h5")
                   for f in filter(f -> startswith(basename(f), "T=1500000") && endswith(f, ".txt"), readdir(joinpath(data_folder, name), join=true))]
stage1 = loadStage("ii_sweep")
stage2 = loadStage("ii_sweep2")
runs1, runs2 = first.(stage1), first.(stage2)
isdefault(r) = (r["jii12"], r["jii2"], r["ji2i1"], r["jii"]) == (24.3, 30., 16.2, 16.2)
get(runs, k) = [r[k] for r in runs]
@info "Loaded $(length(runs1)) stage-1 and $(length(runs2)) stage-2 runs"

# --- Figure 1: stage-2 grid (I1→I2 × I2→I2), seed 1 ---
grid = filter(r -> r["random_seed"] == 1, runs2)
x_vals, y_vals = sort(unique(get(grid, "jii12"))), sort(unique(get(grid, "jii2")))
fig = Figure(size=(1250, 400))
for (col, (key, label, digits)) in enumerate((("Q", "Q (thesis measure)", 3), ("evoked_progress", "Evoked replay (0–1)", 2), ("rate_I2", "I₂ rate (Hz)", 1)))
    M = fill(NaN, length(x_vals), length(y_vals))
    for r in grid
        M[findfirst(==(r["jii12"]), x_vals), findfirst(==(r["jii2"]), y_vals)] = r[key]
    end
    ax = Axis(fig[1, 2col-1], title=label, xlabel="I₁→I₂ (pF)", ylabel=(col == 1) ? "I₂→I₂ (pF)" : "",
              xticks=(1:length(x_vals), string.(x_vals)), yticks=(1:length(y_vals), string.(y_vals)))
    hm = heatmap!(ax, M, colormap=:Blues)
    for i in axes(M, 1), j in axes(M, 2)
        dark = (M[i, j] - minimum(M)) / (maximum(M) - minimum(M)) > 0.55
        text!(ax, i, j, text=string(round(M[i, j], digits=digits)),
              align=(:center, :center), color=dark ? :white : c_text, fontsize=13)
    end
    Colorbar(fig[1, 2col], hm, width=10)
end
Label(fig[0, :], "Stage 2: I₁→I₁ = 18, I₂→I₁ = 16.2 pF, seed 1", fontsize=15, color=c_text)
save(joinpath(fig_folder, "fig1_stage2_grid.png"), fig, px_per_unit=2)

# --- Figure 2: Q vs I2 rate (all runs) ---
fig = Figure(size=(700, 480))
ax = Axis(fig[1, 1], xlabel="I₂ rate during spontaneous activity (Hz, log scale)", ylabel="Q", xscale=log10,
          title="Q depends on how active I₂ is")
for (runs, c, lab) in ((filter(!isdefault, runs1), c_stage1, "Stage 1"), (filter(!isdefault, runs2), c_stage2, "Stage 2"), (filter(isdefault, runs1), c_default, "Current defaults"))
    scatter!(ax, get(runs, "rate_I2"), get(runs, "Q"), color=c, markersize=12, strokecolor=:white, strokewidth=2, label=lab)
end
hlines!(ax, [1/19], color=:gray60, linestyle=:dash, linewidth=1.5)
text!(ax, 0.012, 1/19, text="chance", align=(:left, :bottom), color=:gray40, fontsize=12)
best = runs2[argmax(get(runs2, "Q"))]
text!(ax, best["rate_I2"], best["Q"], text="best: I₁→I₂ $(best["jii12"]), I₂→I₂ $(best["jii2"])  ", align=(:right, :center), color=c_text, fontsize=12)
axislegend(ax, position=:lt, framevisible=false)
save(joinpath(fig_folder, "fig2_Q_vs_I2rate.png"), fig, px_per_unit=2)

# --- Figure 3: Q vs each I→I strength (all runs) ---
fig = Figure(size=(1200, 360))
for (col, (key, label)) in enumerate((("jii12", "I₁→I₂ (pF)"), ("jii2", "I₂→I₂ (pF)"), ("ji2i1", "I₂→I₁ (pF)"), ("jii", "I₁→I₁ (pF)")))
    local ax = Axis(fig[1, col], xlabel=label, ylabel=(col == 1) ? "Q" : "")
    for (runs, c, lab) in ((filter(!isdefault, runs1), c_stage1, "Stage 1"), (filter(!isdefault, runs2), c_stage2, "Stage 2"), (filter(isdefault, runs1), c_default, "Current defaults"))
        scatter!(ax, get(runs, key), get(runs, "Q"), color=c, markersize=10, strokecolor=:white, strokewidth=2, label=lab)
    end
    (col == 1) && axislegend(ax, position=:rt, framevisible=false, labelsize=12)
    (col > 1) && hideydecorations!(ax, grid=false)
    linkyaxes!(fig.content[1], ax)
end
save(joinpath(fig_folder, "fig3_Q_vs_parameters.png"), fig, px_per_unit=2)

# --- Figure 4: seed variability of the defaults and the two best stage-1 configurations ---
configs = [("Defaults\n24.3 / 30 / 16.2 / 16.2", (24.3, 30., 16.2, 16.2)),
           ("Stage-1 best\n12.5 / 37.6 / 11.4 / 17.8", (12.5, 37.6, 11.4, 17.8)),
           ("Stage-1 2nd\n20.5 / 40.1 / 24.5 / 15.4", (20.5, 40.1, 24.5, 15.4)),
           ("Stage-2 best\n14 / 50 / 16.2 / 18", (14., 50., 16.2, 18.))]
fig = Figure(size=(820, 440))
ax = Axis(fig[1, 1], ylabel="Q", xticks=(1:length(configs), first.(configs)),
          title="Seeds (I₁→I₂ / I₂→I₂ / I₂→I₁ / I₁→I₁, pF)")
for (ii, (_, p)) in enumerate(configs)
    rs = filter(r -> (r["jii12"], r["jii2"], r["ji2i1"], r["jii"]) == p, vcat(runs1, runs2))
    q = get(rs, "Q")
    scatter!(ax, fill(ii, length(q)), q, color=c_stage1, markersize=12, strokecolor=:white, strokewidth=2)
    lines!(ax, [ii - 0.2, ii + 0.2], fill(mean(q), 2), color=c_text, linewidth=2)
    # Seed labels right of the mean line, nudged apart when two values are close
    local ylab = -Inf
    for r in sort(rs, by=r -> r["Q"])
        ylab = max(r["Q"], ylab + 0.006)
        text!(ax, ii + 0.24, ylab, text="seed $(Int(r["random_seed"])): $(round(r["Q"], digits=3))", align=(:left, :center), fontsize=11, color=:gray40)
    end
end
xlims!(ax, 0.5, length(configs) + 0.9)
text!(ax, 0.55, 0.37, text="— mean over seeds", align=(:left, :top), fontsize=12, color=c_text)
save(joinpath(fig_folder, "fig4_seeds.png"), fig, px_per_unit=2)

# --- Figure 5: spontaneous assembly activity, defaults vs stage-2 best (first 5 s) ---
function assemblyRates(h5file)
    fid = h5open(h5file, "r")
    times = read(fid["activity"]["times_spont"])
    popmembers = read(fid["network"]["popmembers"])
    close(fid)
    groups = [InhSequences.members(popmembers, k) for k = 1:size(popmembers, 2)]
    # Rates over the whole evaluation run (later spikes would otherwise pile up in the last bin), first 5 s kept
    return InhSequences.group_rates(times, groups, ceil(Int, maximum(times)))[1:5_000, :]
end
h5_default = last(stage1[findfirst(p -> isdefault(first(p)) && first(p)["random_seed"] == 1, stage1)])
h5_best = last(stage2[argmax(get(runs2, "Q"))])
fig = Figure(size=(1100, 620))
for (row, (h5file, label)) in enumerate(((h5_default, "Current defaults (Q = $(round(first(stage1[findfirst(p -> last(p) == h5_default, stage1)])["Q"], digits=3)))"),
                                         (h5_best, "Stage-2 best (Q = $(round(best["Q"], digits=3)))")))
    R = assemblyRates(h5file)
    local ax = Axis(fig[row, 1], title=label, ylabel="Assembly", xlabel=(row == 2) ? "Time (s)" : "",
              yticks=(2.5:4:18.5, ["seq $s" for s in 'A':'E']), yreversed=true)
    hm = heatmap!(ax, (1:size(R, 1)) ./ 1000, 1:20, R, colormap=:Blues, colorrange=(0, 30))
    hlines!(ax, 4.5:4:16.5, color=:gray60, linewidth=1)
    (row == 1) && hidexdecorations!(ax, grid=false)
    Colorbar(fig[row, 2], hm, label="Rate (Hz)", width=10)
end
save(joinpath(fig_folder, "fig5_spontaneous_activity.png"), fig, px_per_unit=2)
@info "Figures saved to $fig_folder"
