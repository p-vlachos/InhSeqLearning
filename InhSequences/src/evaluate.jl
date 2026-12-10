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

"""Evaluates a trained network: Teval ms of spontaneous activity and Teval ms with brief stimulation of the
first assembly of each sequence, both with iSTDP₂/eiSTDP frozen. Returns (metrics, times_spont, times_evoked, stim_evoked).
Q, pseq, DD: thesis measure (any dominant assembly); *_thr3: only assemblies above 3 Hz count as active."""
function evaluateNetwork(weights, popmembers; init::InitializationParameters, Teval::Int=50_000, seed::Int=1)
	@unpack Ne, Ni2 = init
	simp = SimulationParameters(Nspikes=ceil(Int, Teval / 1000 * 100))		# Up to 100 Hz per neuron
	Random.seed!(seed + 10_000)
	times_sp, _ = sim(zeros(4, 20), copy(weights), popmembers, Teval; init=init, simp=simp, plastic_i2=false, progress=false)
	Random.seed!(seed + 20_000)
	stim_ev = makeStimSeq_brief(Teval)
	times_ev, _ = sim(stim_ev, copy(weights), popmembers, Teval; init=init, simp=simp, plastic_i2=false, progress=false)

	Npop = size(popmembers, 2)
	egroups = [members(popmembers, ii) for ii = 1:Npop]
	rates_sp = group_rates(times_sp, egroups, Teval)
	metrics = Dict{String, Any}()
	for (tag, lowlim) in (("", 0.), ("_thr3", 3.))
		Q, pseq, DD, Nact = calculateQ(dominant(rates_sp; lowlim=lowlim))
		metrics["Q$tag"] = Q
		metrics["pseq$tag"] = pseq
		metrics["DD$tag"] = DD
		metrics["Nact_silent$tag"] = count(==(0), Nact)		# Assemblies never active
	end
	metrics["evoked_progress"], metrics["evoked_full"] = evoked_replay(dominant(group_rates(times_ev, egroups, Teval); lowlim=3.), stim_ev)
	i2groups = find_i2_groups(weights, popmembers; Ni2=Ni2)
	for (k, v) in pairs(structure_metrics(weights, popmembers, i2groups; Ne=Ne, Ni2=Ni2))
		metrics[string(k)] = v
	end
	for (k, v) in pairs(population_rates(times_sp, popmembers, Teval; Ne=Ne, Ni2=Ni2))
		metrics[string(k)] = v
	end
	return metrics, times_sp, times_ev, stim_ev
end
