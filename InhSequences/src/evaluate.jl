# Evaluation metrics for trained networks (Q as in the thesis, evoked replay, structure, rates).
# Conventions: popmembers is Nmaxmembers × Npop; sequences are contiguous blocks of `seq_len` assemblies
# (assemblies 1-4 = sequence A, 5-8 = B, ...), as produced by makeStimSeq.


members(popmembers, ipop) = filter(>(0), popmembers[:, ipop])

"I2 neurons most strongly targeted by each E-assembly (group_size × Npop matrix of neuron indices)."
function find_i2_groups(weights, popmembers; Ni2::Int, group_size::Int=25)
	Ncells = size(weights, 1)
	off = Ncells - Ni2
	Npop = size(popmembers, 2)
	groups = zeros(Int, group_size, Npop)
	for ipop = 1:Npop
		w = vec(sum(@view(weights[members(popmembers, ipop), (off+1):Ncells]), dims=1))
		groups[:, ipop] .= sortperm(w)[(end-group_size+1):end] .+ off
	end
	return groups
end

"Smoothed population rate (Hz) per group at 1 ms resolution: Nbins × Ngroups."
function group_rates(times, groups::Vector{Vector{Int}}, T; sigma=5.)
	nb = ceil(Int, T)
	counts = zeros(nb, length(groups))
	for (g, grp) in enumerate(groups), n in grp, s in @view(times[n, :])
		s > 0 && (counts[clamp(ceil(Int, s), 1, nb), g] += 1)
	end
	counts ./= max.(1, length.(groups))'
	half = ceil(Int, 4sigma)
	kern = exp.(-0.5 .* ((-half:half) ./ sigma) .^ 2)
	kern ./= sum(kern)
	rates = zeros(size(counts))
	for g = 1:size(counts, 2), t = 1:nb, (k, dk) in enumerate(-half:half)
		tt = t + dk
		1 <= tt <= nb && (rates[t, g] += kern[k] * counts[tt, g])
	end
	return rates .* 1000
end

"Most active assembly at each ms (0 if its rate is not above `lowlim`)."
function dominant(rates; lowlim=0.)
	dom = zeros(Int, size(rates, 1))
	for t = 1:size(rates, 1)
		v, i = findmax(@view rates[t, :])
		dom[t] = v > lowlim ? i : 0
	end
	return dom
end

"Thesis performance measure (port of quantification.jl calculateQ): returns (Q, p_seq, DD, activation counts)."
function calculateQ(dom; seq_len=4, Npop=20)
	current = 0; expectation = 0
	Nact = zeros(Npop); Nsucc = zeros(Npop)
	firsts = 1:seq_len:(Npop-seq_len+1)
	for act in dom
		(current == act || act == 0) && continue
		Nact[act] += 1
		if act in firsts
			expectation = act + 1
		else
			expectation != 0 && act == expectation && (Nsucc[act] += 1)
			expectation = (act % seq_len == 0) ? 0 : act + 1
		end
		current = act
	end
	DD = maximum(Nact) > 0 ? var(Nact ./ maximum(Nact)) : NaN
	nonfirst = setdiff(1:Npop, firsts)
	pseq = sum(Nsucc[nonfirst]) / max(1, sum(Nact[nonfirst]))
	return pseq * (1 - DD), pseq, DD, Nact
end

"""Evoked replay: after each brief stimulation of a sequence's first assembly, how far does activity
propagate in order within `window` ms? Returns (mean progress in [0,1], fraction of complete replays)."""
function evoked_replay(dom, stim; seq_len=4, window=200)
	progress = Float64[]
	for ss = 1:size(stim, 2)
		stim[4, ss] > 0 || continue
		a = round(Int, stim[1, ss]); t0 = ceil(Int, stim[2, ss])
		seg = filter(>(0), dom[t0:min(end, t0+window-1)])
		dedup = Int[]
		for x in seg
			(isempty(dedup) || dedup[end] != x) && push!(dedup, x)
		end
		i = findfirst(==(a), dedup)
		k = 0
		if i !== nothing
			while k < seq_len - 1 && i + k + 1 <= length(dedup) && dedup[i+k+1] == a + k + 1
				k += 1
			end
		end
		push!(progress, k / (seq_len - 1))
	end
	return mean(progress), mean(progress .== 1)
end

"Structural metrics of the trained weight matrix."
function structure_metrics(weights, popmembers, i2groups; Ne::Int, Ni2::Int, seq_len=4)
	Ncells = size(weights, 1)
	I1 = (Ne+1):(Ncells-Ni2); I2 = (Ncells-Ni2+1):Ncells
	Npop = size(popmembers, 2)
	ecoup = Float64[]; di = Float64[]
	M = zeros(Npop, Npop)			# mean weight from I2-group g to E-assembly e
	for e = 1:Npop
		m = members(popmembers, e)
		w = @view weights[m, m]; push!(ecoup, mean(w[w .> 0]))
		push!(di, sum(@view weights[I2, m]) / sum(@view weights[I1, m]))
		for g = 1:Npop
			w2 = @view weights[i2groups[:, g], m]; M[g, e] = mean(w2[w2 .> 0])
		end
	end
	# Feedforward structure: each non-last I2-group should inhibit the next assembly least
	ff_hit = Float64[]; ff_contrast = Float64[]
	for g = 1:Npop
		g % seq_len == 0 && continue
		others = [M[g, e] for e = 1:Npop if e != g]
		push!(ff_hit, argmin([e == g ? Inf : M[g, e] for e = 1:Npop]) == g + 1)
		push!(ff_contrast, (mean(others) - M[g, g+1]) / mean(others))
	end
	recI2 = mean(M[g, g] for g = 1:Npop)
	return (E_coupling=mean(ecoup), E_coupling_min=minimum(ecoup), DI=mean(di), ff_hit=mean(ff_hit),
		ff_contrast=mean(ff_contrast), I2E_recurrent=recI2, I2E_mean=mean(M))
end

"Mean firing rates (Hz) of E-assembly members, other E, I1, I2."
function population_rates(times, popmembers, T; Ne::Int, Ni2::Int)
	Ncells = size(times, 1)
	nsp = vec(sum(times .> 0, dims=2)) ./ (T / 1000)
	emem = sort(unique(filter(>(0), popmembers)))
	erest = setdiff(1:Ne, emem)
	return (rate_Emem=mean(nsp[emem]), rate_Erest=mean(nsp[erest]),
		rate_I1=mean(nsp[(Ne+1):(Ncells-Ni2)]), rate_I2=mean(nsp[(Ncells-Ni2+1):Ncells]))
end

# All plasticity rules (and their normalizations) off: the weights stay exactly as they are
const FROZEN = (vstdp=:never, istdp1=:never, istdp2=:never, eistdp=:never, istdp12=:never, istdp22=:never)

"""Q, p_seq, DD (thesis measure; *_thr3: only assemblies above 3 Hz count as active) and population rates
of a spontaneous-activity run."""
function spontaneousMetrics(times, popmembers, T; Ne::Int, Ni2::Int)
	egroups = [members(popmembers, ii) for ii = 1:size(popmembers, 2)]
	rates = group_rates(times, egroups, T)
	metrics = Dict{String, Any}()
	for (tag, lowlim) in (("", 0.), ("_thr3", 3.))
		Q, pseq, DD, Nact = calculateQ(dominant(rates; lowlim=lowlim))
		metrics["Q$tag"] = Q
		metrics["pseq$tag"] = pseq
		metrics["DD$tag"] = DD
		metrics["Nact_silent$tag"] = count(==(0), Nact)		# Assemblies never active
	end
	for (k, v) in pairs(population_rates(times, popmembers, T; Ne=Ne, Ni2=Ni2))
		metrics[string(k)] = v
	end
	return metrics
end

"""Regular input waves (see `sim`): one every `interval` ms from `start` until T - 500 ms."""
makeWaves(T; start=1_000., interval=1_000., amp=4., sigma=10., sweep=50., target=:E) =
	[(t0=t0, sigma=Float64(sigma), amp=Float64(amp), sweep=Float64(sweep), target=target) for t0 in start:interval:(T - 500.)]

"""Longest in-order chain within one sequence (a, a+1, a+2, … of the same sequence) in a list of assemblies.
Returns (length, sequence, starts at the sequence's first assembly)."""
function longestChain(list; seq_len=4)
	best, bseq, bfirst = 0, 0, false
	k = 1
	while k <= length(list)
		len = 1
		while (k + len <= length(list)) && (list[k+len] == list[k+len-1] + 1) && (cld(list[k+len], seq_len) == cld(list[k], seq_len))
			len += 1
		end
		if len > best
			best, bseq, bfirst = len, cld(list[k], seq_len), (mod(list[k], seq_len) == 1)
		end
		k += len
	end
	return best, bseq, bfirst
end

"""Sequential activity after each wave: the longest in-order chain within one sequence among the assemblies that dominate
(above 3 Hz) in [t0, t0 + sweep + window). The same is measured at control times halfway between waves (chance level).
Returns metrics: mean chain length, fraction of chains of ≥3 and of 4 assemblies, and how often each sequence won."""
function wave_replay(dom, waves; window=300., seq_len=4, Nseq=5)
	metrics = Dict{String, Any}()
	interval = (length(waves) > 1) ? waves[2].t0 - waves[1].t0 : 1_000.
	for (tag, offset) in (("wave", 0.), ("control", interval / 2))
		lens, seqs = Int[], Int[]
		for w in waves
			a = ceil(Int, w.t0 + offset)
			b = min(length(dom), floor(Int, w.t0 + offset + w.sweep + window))
			(a < 1 || a > b) && continue
			list = Int[]
			for x in @view dom[a:b]
				(x > 0) && (isempty(list) || list[end] != x) && push!(list, x)
			end
			len, sq, _ = longestChain(list; seq_len=seq_len)
			push!(lens, len); push!(seqs, sq)
		end
		metrics["$(tag)_chain_mean"] = isempty(lens) ? NaN : mean(lens)
		metrics["$(tag)_chain3"] = isempty(lens) ? NaN : mean(lens .>= 3)
		metrics["$(tag)_chain4"] = isempty(lens) ? NaN : mean(lens .>= seq_len)
		for sq = 1:Nseq		# Which sequence produced the chain (chains of ≥ 3 only)
			metrics["$(tag)_seq$(sq)"] = count(i -> (lens[i] >= 3) && (seqs[i] == sq), eachindex(lens))
		end
	end
	return metrics
end

"""Mean weights at the assembly level (existing synapses): E→E within/next/other, E→I₂ group own/next/other,
I₂ group→E previous/own/next/other, I₁→assembly. I₂ groups: the I₂ cells most targeted by each assembly."""
function structure_summary(weights, popmembers; Ne::Int, Ni2::Int, seq_len=4)
	Ncells = size(weights, 1)
	Npop = size(popmembers, 2)
	asm = [members(popmembers, k) for k = 1:Npop]
	grp = find_i2_groups(weights, popmembers; Ni2=Ni2)
	I1 = (Ne+1):(Ncells-Ni2)
	mw(pre, post) = (w = @view weights[pre, post]; mean(w[w .> 0]))
	rel(i, j) = (i == j) ? "own" : ((j == i + 1) && (i % seq_len != 0)) ? "next" : ((j == i - 1) && (j % seq_len != 0)) ? "prev" : "other"
	acc = Dict{String, Vector{Float64}}()
	for i = 1:Npop, j = 1:Npop
		r = rel(i, j)
		push!(get!(acc, "EE_" * (r == "prev" ? "other" : r), Float64[]), mw(asm[i], asm[j]))
		push!(get!(acc, "EI2_" * (r == "prev" ? "other" : r), Float64[]), mw(asm[i], grp[:, j]))
		push!(get!(acc, "I2E_" * r, Float64[]), mw(grp[:, i], asm[j]))
	end
	# I→I: I₁➡I₂ mean; I₂➡I₂ within an I₂ group, between groups of the same sequence, and of different sequences
	for i = 1:Npop, j = 1:Npop
		r = (i == j) ? "own" : (cld(i, seq_len) == cld(j, seq_len)) ? "seq" : "other"
		push!(get!(acc, "I2I2_" * r, Float64[]), mw(grp[:, i], grp[:, j]))
	end
	out = Dict{String, Any}(k => mean(filter(!isnan, v)) for (k, v) in acc)
	out["I1E_mean"] = mean(mw(I1, asm[j]) for j = 1:Npop)
	out["I1I2_mean"] = mw(I1, (Ncells-Ni2+1):Ncells)
	return out
end

"""Evaluates a trained network: Teval ms of spontaneous activity and Teval ms with brief stimulation of the
first assembly of each sequence (and, with `waves`, Teval ms with input waves).
frozen=false: only iSTDP₂/eiSTDP are frozen (as in the I→I sweep); frozen=true: all plasticity off.
ext_scale: external input factors per population (see `sim`). waves: keywords for makeWaves, e.g. (amp=4., sweep=50.).
Returns (metrics, times_spont, times_evoked, stim_evoked) and, with waves, also (times_wave, waves)."""
function evaluateNetwork(weights, popmembers; init::InitializationParameters, Teval::Int=50_000, seed::Int=1,
						 frozen::Bool=false, ext_scale::NamedTuple=(;), waves=nothing, runs=(:spont, :evoked))
	@unpack Ne, Ni2 = init
	simp = SimulationParameters(Nspikes=ceil(Int, Teval / 1000 * 100))		# Up to 100 Hz per neuron
	windows = frozen ? FROZEN : (;)
	metrics = Dict{String, Any}()
	Npop = size(popmembers, 2)
	egroups = [members(popmembers, ii) for ii = 1:Npop]
	times_sp, times_ev, stim_ev, times_wv, wv = nothing, nothing, nothing, nothing, nothing
	if :spont in runs
		Random.seed!(seed + 10_000)
		times_sp, _ = sim(zeros(4, Npop), copy(weights), popmembers, Teval; init=init, simp=simp, plastic_i2=false,
						  windows=windows, ext_scale=ext_scale, progress=false)
		merge!(metrics, spontaneousMetrics(times_sp, popmembers, Teval; Ne=Ne, Ni2=Ni2))
	end
	if :evoked in runs
		Random.seed!(seed + 20_000)
		stim_ev = makeStimSeq_brief(Teval)
		times_ev, _ = sim(stim_ev, copy(weights), popmembers, Teval; init=init, simp=simp, plastic_i2=false,
						  windows=windows, ext_scale=ext_scale, progress=false)
		metrics["evoked_progress"], metrics["evoked_full"] = evoked_replay(dominant(group_rates(times_ev, egroups, Teval); lowlim=3.), stim_ev)
	end
	if !isnothing(waves)
		Random.seed!(seed + 30_000)
		wv = makeWaves(Teval; waves...)
		times_wv, _ = sim(zeros(4, Npop), copy(weights), popmembers, Teval; init=init, simp=simp, plastic_i2=false,
						  windows=windows, ext_scale=ext_scale, waves=wv, progress=false)
		merge!(metrics, wave_replay(dominant(group_rates(times_wv, egroups, Teval); lowlim=3.), wv))
		for (k, v) in pairs(population_rates(times_wv, popmembers, Teval; Ne=Ne, Ni2=Ni2))
			metrics["wave_" * string(k)] = v
		end
	end
	i2groups = find_i2_groups(weights, popmembers; Ni2=Ni2)
	for (k, v) in pairs(structure_metrics(weights, popmembers, i2groups; Ne=Ne, Ni2=Ni2))
		metrics[string(k)] = v
	end
	isnothing(waves) && return metrics, times_sp, times_ev, stim_ev
	return metrics, times_sp, times_ev, stim_ev, times_wv, wv
end
