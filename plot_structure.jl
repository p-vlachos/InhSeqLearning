using InhSequences
using CairoMakie
using HDF5
using Random
using Statistics

#################################################################
###   Network structure: current defaults vs best I→I setting ###
###   (final weights + their development during training)     ###
#################################################################
data_folder = joinpath(@__DIR__, "data", "cluster", "sims")
fig_folder = joinpath(@__DIR__, "figures", "ii_sweep")
mkpath(fig_folder)
networks = [("Current defaults", joinpath(data_folder, "ii_sweep", "T=1500000_Teval=50000_ji2i1=16.2_jii=16.2_jii12=24.3_jii2=30.0_random_seed=1.h5")),
            ("Stage-2 best", joinpath(data_folder, "ii_sweep2", "T=1500000_Teval=50000_ji2i1=16.2_jii=18.0_jii12=14.0_jii2=50.0_random_seed=1.h5"))]
Ne, Ni, Ni2, Npop, seq_len = 4000, 1000, 250, 20, 4
T = 1_500_000

# Colors: validated categorical slots 1-3, text, grid
c_own, c_next, c_other = "#257de0", "#f47230", "#00b894"
c_text, c_grid = "#191919", "#e5e5e5"
set_theme!(Theme(fontsize=14, Axis=(xgridcolor=c_grid, ygridcolor=c_grid, topspinevisible=false, rightspinevisible=false)))

# End of the stimulation phase (same seed and stimulation as in run_network.jl)
Random.seed!(1)
stim_end = maximum(makeStimSeq(5, Npop, seq_len=seq_len)[3, :]) / 1000      # s

# --- Load ---
function loadNetwork(file)
    fid = h5open(file, "r")
    weights = Float64.(read(fid["network"]["weights"]))
    popmembers = read(fid["network"]["popmembers"])
    wEE, wIE, wEI = read(fid["trackers"]["weightsEE"]), read(fid["trackers"]["weightsIE"]), read(fid["trackers"]["weightsEI"])
    close(fid)
    assemblies = [InhSequences.members(popmembers, k) for k = 1:Npop]
    i2groups = InhSequences.find_i2_groups(weights, popmembers; Ni2=Ni2)        # 25 I2 cells most targeted by each assembly
    return (weights=weights, assemblies=assemblies, i2groups=[i2groups[:, k] for k = 1:Npop], wEE=wEE, wIE=wIE, wEI=wEI)
end
nets = [(label, loadNetwork(file)) for (label, file) in networks]

# Mean weight of the existing synapses from cells `pre` to cells `post`
meanWeight(W, pre, post) = (w = @view W[pre, post]; mean(w[w .> 0]))
# Relation of assembly/group j to i: own, next in the same sequence, or other
relation(i, j) = (i == j) ? :own : ((j == i + 1) && (i % seq_len != 0)) ? :next : :other

# --- Figure 6: final weight matrices (assembly level) ---
fig = Figure(size=(1300, 840))
mats = [("E → E (pF)", net -> [meanWeight(net.weights, net.assemblies[i], net.assemblies[j]) for i = 1:Npop, j = 1:Npop], "Pre assembly", "Post assembly"),
        ("E assembly → I₂ group (pF)", net -> [meanWeight(net.weights, net.assemblies[i], net.i2groups[j]) for i = 1:Npop, j = 1:Npop], "Pre assembly", "Post I₂ group"),
        ("I₂ group → E assembly (pF)", net -> [meanWeight(net.weights, net.i2groups[i], net.assemblies[j]) for i = 1:Npop, j = 1:Npop], "Pre I₂ group", "Post assembly")]
for (col, (title, f, xlab, ylab)) in enumerate(mats)
    Ms = [f(net) for (_, net) in nets]
    crange = (minimum(minimum.(Ms)), maximum(maximum.(Ms)))      # Same color scale for both networks
    local hm
    for (row, (label, _)) in enumerate(nets)
        ax = Axis(fig[row, col], title=(row == 1) ? title : "", xlabel=(row == 2) ? xlab : "", ylabel=(col == 1) ? "$label\n$ylab" : ylab,
                  aspect=DataAspect(), yreversed=true, xticks=(2.5:4:18.5, string.('A':'E')), yticks=(2.5:4:18.5, string.('A':'E')))
        hm = heatmap!(ax, Ms[row], colormap=:Blues, colorrange=crange)
        vlines!(ax, 4.5:4:16.5, color=:gray60, linewidth=1)
        hlines!(ax, 4.5:4:16.5, color=:gray60, linewidth=1)
    end
    Colorbar(fig[3, col], hm, vertical=false, flipaxis=false, width=Relative(0.8))
end
Label(fig[0, :], "Final weights between assemblies and I₂ groups (letters: sequences of 4 assemblies)", fontsize=15, color=c_text)
save(joinpath(fig_folder, "fig6_structure_matrices.png"), fig, px_per_unit=2)

# --- Figure 7: development of the structure during training (trackers, mean weight per synapse) ---
nsyn(W, pre, post) = count(>(0), @view W[pre, post])
function relationTraces(net)
    Nsnap = size(net.wEE, 3)
    out = Dict(k => Dict(r => zeros(Nsnap) for r in (:own, :next, :other)) for k in (:EE, :I2E, :EI2))
    cnt = Dict(k => Dict(r => 0 for r in (:own, :next, :other)) for k in (:EE, :I2E, :EI2))
    for i = 1:Npop, j = 1:Npop
        r = relation(i, j)
        # E→E: assembly i → assembly j
        out[:EE][r] .+= net.wEE[i, j, :] ./ nsyn(net.weights, net.assemblies[i], net.assemblies[j])
        cnt[:EE][r] += 1
        # I2→E: I2 group i → assembly j (tracker rows are I cells, 1:Ni)
        rows = net.i2groups[i] .- Ne
        out[:I2E][r] .+= vec(sum(net.wIE[rows, j, :], dims=1)) ./ nsyn(net.weights, net.i2groups[i], net.assemblies[j])
        cnt[:I2E][r] += 1
        # E→I2: assembly i → I2 group j (tracker rows are I2 cells, 1:Ni2)
        rows = net.i2groups[j] .- (Ne + Ni - Ni2)
        out[:EI2][r] .+= vec(sum(net.wEI[rows, i, :], dims=1)) ./ nsyn(net.weights, net.assemblies[i], net.i2groups[j])
        cnt[:EI2][r] += 1
    end
    for k in keys(out), r in keys(out[k])
        out[k][r] ./= cnt[k][r]
    end
    return out
end
fig = Figure(size=(1300, 640))
axes7 = Matrix{Axis}(undef, 2, 3)
panels = [(:EE, "E → E", "own: within assembly\nnext: to the next assembly"),
          (:EI2, "E assembly → I₂ group", "own: to its own I₂ group\nnext: to the next assembly's group"),
          (:I2E, "I₂ group → E assembly", "own: back to its assembly\nnext: to the next assembly")]
for (row, (label, net)) in enumerate(nets)
    tr = relationTraces(net)
    tsnap = range(0, T / 1000, length=size(net.wEE, 3))
    for (col, (k, title, note)) in enumerate(panels)
        ax = axes7[row, col] = Axis(fig[row, col], title=(row == 1) ? title : "", xlabel=(row == 2) ? "Training time (s)" : "",
                  ylabel=(col == 1) ? "$label\nmean weight (pF)" : "")
        vspan!(ax, 0, stim_end, color=(:gray, 0.1))
        for (r, c, name) in ((:own, c_own, "own"), (:next, c_next, "next in sequence"), (:other, c_other, "other"))
            lines!(ax, tsnap, tr[k][r], color=c, linewidth=2, label=name)
        end
        (row == 1) && hidexdecorations!(ax, grid=false)
        (row == 1 && col == 1) && axislegend(ax, position=:lt, framevisible=false, labelsize=12)
        (row == 1 && col == 1) && text!(ax, stim_end / 2, 0, text="stimulation", align=(:center, :bottom), space=:data, fontsize=11, color=:gray40)
    end
end
for col = 1:3
    linkyaxes!(axes7[1, col], axes7[2, col])     # Same y scale for both networks
end
Label(fig[0, :], "Development of the structure during training (shaded: stimulation phase)", fontsize=15, color=c_text)
save(joinpath(fig_folder, "fig7_structure_training.png"), fig, px_per_unit=2)

# --- Figure 8: I2 → E profile relative to each I2 group's own assembly (final weights) ---
# Offset 0: own assembly; +1: next assembly in the sequence; -1: previous; "other seq.": assemblies of other sequences
fig = Figure(size=(1000, 420))
for (col, (title, f)) in enumerate((("I₂ group → E assembly", (net, i, j) -> meanWeight(net.weights, net.i2groups[i], net.assemblies[j])),
                                    ("E assembly → E assembly", (net, i, j) -> meanWeight(net.weights, net.assemblies[i], net.assemblies[j]))))
    ax = Axis(fig[1, col], title=title, ylabel=(col == 1) ? "Mean weight (pF)" : "",
              xticks=(1:5, ["prev.", "own", "next", "+2", "other\nseq."]))
    for (k, ((label, net), c)) in enumerate(zip(nets, (c_own, c_next)))
        vals = [Float64[] for _ = 1:5]
        for i = 1:Npop, j = 1:Npop
            si, sj = cld(i, seq_len), cld(j, seq_len)
            idx = (si != sj) ? 5 : (j - i == -1) ? 1 : (j == i) ? 2 : (j - i == 1) ? 3 : (j - i == 2) ? 4 : 0
            (idx > 0) && push!(vals[idx], f(net, i, j))
        end
        barplot!(ax, (1:5) .+ (k - 1.5) * 0.36, mean.(vals), width=0.34, color=c, strokecolor=:white, strokewidth=2, label=label)
    end
    (col == 1) && axislegend(ax, position=:rt, framevisible=false, labelsize=12)
end
Label(fig[0, :], "Final weights by position relative to the presynaptic assembly / group", fontsize=15, color=c_text)
save(joinpath(fig_folder, "fig8_structure_profile.png"), fig, px_per_unit=2)
@info "Figures saved to $fig_folder"
