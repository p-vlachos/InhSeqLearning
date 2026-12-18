# this file is part of litwin-kumar_doiron_formation_2014
# Copyright (C) 2014 Ashok Litwin-Kumar
# see README for more information

function simnew(stim::Matrix{Float64}, T::Int64; init::InitializationParameters=InitializationParameters(), kwargs...)
	#  Generates new weights and populations with unpotentiated synapses, runs simulation
	#  Parameter structs can be overridden via keywords (init, neur, syn, plast, simp); defaults reproduce the standard model

	@info "Setting up weights"
	@unpack Ne, Ni, Ni2, jee0, jei0, jie, ji2e, jii, jii12, jii2, ji2i1, p, pmembership, Nmaxmembers = init
	Ncells::Int64 = Ne + Ni

	# --- Set up weights ---
	# Weights are set up so that w[i,j] is weight from presynaptic i to postsynaptic j
	weights::Matrix{Float64} = zeros(Ncells, Ncells)
	weights[1:Ne, 1:Ne] .= jee0
	@. weights[1:Ne, (Ne+1):Ncells] = jie

	@. weights[1:Ne, (Ncells-Ni2+1):Ncells] = ji2e

	@. weights[(Ne+1):Ncells, 1:Ne] = jei0

	@. weights[(Ne+1):Ncells, (Ne+1):Ncells] = jii
	@. weights[(Ne+1):(Ncells-Ni2), (Ncells-Ni2+1):Ncells] = jii12
	@. weights[(Ncells-Ni2+1):Ncells, (Ncells-Ni2+1):Ncells] = jii2
	@. weights[(Ncells-Ni2+1):Ncells, (Ne+1):(Ncells-Ni2)] = ji2i1
	weights[rand(Ncells, Ncells) .> p] .= 0.

	weights[diagind(weights)] .= 0.

	# --- Populations ---
	Npop::Int64 = maximum(Int, stim[1, :])	# Number of assemblies
	popmembers::Matrix{Int64} = zeros(Int, Nmaxmembers, Npop)	# Contains indexes of neurons for each population
	for pp = 1:Npop
		members::Vector{Int64} = findall(rand(Ne) .< pmembership)
		popmembers[1:length(members), pp] .= members
	end

	return sim(stim, weights, popmembers, T; init=init, kwargs...)
end


function sim(stim::Matrix{Float64}, weights::Matrix{Float64}, popmembers::Matrix{Int64}, T::Int64;
		init::InitializationParameters=InitializationParameters(), neur::NeuronalParameters=NeuronalParameters(),
		syn::SynapticParameters=SynapticParameters(), plast::PlasticityParameters=PlasticityParameters(),
		simp::SimulationParameters=SimulationParameters(), progress::Bool=true, plastic_i2::Bool=true,
		windows::NamedTuple=(;), ext_scale::NamedTuple=(;), waves::Vector=NamedTuple[])
	#  Runs the simulation given weight matrix and populations
	#  plastic_i2=false freezes the I₂➡E (iSTDP₂) and E➡I₂ (eiSTDP) synapses for the whole run (e.g. for evaluation)
	#  windows: when each plasticity rule is active (always only after stdpdelay), e.g. (vstdp=:stim, istdp2=:never)
	#      :always   whole run                          :never    frozen (its synaptic normalization is off as well)
	#      :training before the end of the last stimulus  :after    after the end of the last stimulus
	#      :stim     while any stimulus is on            :rest     between stimuli (no stimulus on, before the end of the last one)
	#      Defaults: vstdp=:always, istdp1=:always, istdp2=:training, eistdp=:training (the standard model),
	#      istdp12=:never (I₁➡I₂, Hebbian with target I₂ rate), istdp22=:never (I₂➡I₂, anti-Hebbian)
	#  ext_scale: factors on the external Poisson rate of each population, e.g. (E=0.9, I1=1.2, I2=1.)
	#  waves: transient extra external input, a vector of (t0, sigma, amp, sweep, target) named tuples
	#      Each cell of `target` (:E, :I1, :I2, :I or :all) receives amp × exp(-(t - t0 - delay)² / 2σ²) extra rate (kHz),
	#      delay going linearly from 0 to `sweep` (ms) over the cells in index order (unrelated to the assemblies);
	#      sweep = 0: synchronous pulse. Updated every 1 ms.

	@info "Setting up parameters..."
	# Plasticity windows
	modes = (:always, :never, :training, :after, :stim, :rest)
	win = merge((vstdp=:always, istdp1=:always, istdp2=:training, eistdp=:training, istdp12=:never, istdp22=:never), windows)
	plastic_i2 || (win = merge(win, (istdp2=:never, eistdp=:never)))
	for (rule, mode) in pairs(win)
		(rule in (:vstdp, :istdp1, :istdp2, :eistdp, :istdp12, :istdp22)) || throw(ArgumentError("unknown plasticity rule $rule"))
		(mode in modes) || throw(ArgumentError("unknown window $mode for $rule (use one of $modes)"))
	end
	scale = merge((E=1., I1=1., I2=1.), ext_scale)
	all(k -> k in (:E, :I1, :I2), keys(scale)) || throw(ArgumentError("ext_scale keys must be E, I1, I2"))
	# E needs some external input: stimuli are added to it and its next input time is only drawn at the start
	(scale.E > 0) && (scale.I1 >= 0) && (scale.I2 >= 0) || throw(ArgumentError("ext_scale: E must be > 0, I1 and I2 ≥ 0"))
	@unpack Ne, Ni, Ni2, Nmaxmembers = init
	@unpack taue, taui, vleake, vleaki, deltathe, C, erev, irev = neur
	@unpack vth0, ath, tauth, vpeak, vre, taurefrac, aw_adapt, bw_adapt, tauw_adapt = neur
	@unpack tauerise, tauedecay, tauirise, tauidecay, rex, rix, jex, jix = syn
	@unpack jeemin, jeemax, jeimin, jeimax, jiemin , jiemax, jei2min, jei2max, jii12min, jii12max, jii2min, jii2max = syn
	@unpack altd, altp, thetaltd, thetaltp, tauu, tauv, taux = plast
	@unpack tauy, eta, r0, tau_i, mi, alfa, ilamda, tau_ie, eta_ie, Adep_ie, eta_i12, r0_i2, eta_i22, asym_i22 = plast
	@unpack dt, dtnormalize, stdpdelay, Nspikes = simp
	size(popmembers, 1) == Nmaxmembers || throw(ArgumentError("popmembers must be Nmaxmembers × Npop ($Nmaxmembers × Npop), got $(size(popmembers)); files from older versions may need transposing"))

	# _________________________--- Simulation ---______________________________
	Ncells::Int64 = Ne + Ni									# Total number of neurons
	times::Matrix{Float64} = zeros(Ncells, Nspikes)			# Times of neuron spikes
	ns::Vector{Int64} = zeros(Int, Ncells)					# Number of spikes per neuron
	forwardInputsE::Vector{Float64} = zeros(Ncells) 		# Summed weight of incoming E spikes
	forwardInputsI::Vector{Float64} = zeros(Ncells)			# Summed weight of incoming I spikes
	forwardInputsEPrev::Vector{Float64} = zeros(Ncells) 	# As above, for previous timestep
	forwardInputsIPrev::Vector{Float64} = zeros(Ncells)		# As above, for I population
	v::Vector{Float64} = zeros(Ncells) 						# Membrane voltage
	nextx::Vector{Float64} = zeros(Ncells) 					# Time of next external excitatory input
	sumwee0::Vector{Float64} = zeros(Ne) 					# Initial summed E weight, for normalization
	Nee::Vector{Int64} = zeros(Int, Ne) 					# Number of E->E inputs, for normalization

	# E➡I₂ synaptic normalization
	sumwie0::Vector{Float64} = zeros(Ni2) 					# Initial summed I2 weight, for normalization
	Nie::Vector{Int64} = zeros(Int, Ni2) 					# Number of E->I₂ inputs, for normalization
	sumwii20::Vector{Float64} = zeros(Ni2) 					# Initial summed I₂➡I₂ input per I₂ cell (iSTDP₂₂ normalization)

	rx::Vector{Float64} = zeros(Ncells) 							# Rate of external input
	vth::Vector{Float64} = vth0 * ones(Ncells) 						# Adaptive threshold
	wadapt::Vector{Float64} = aw_adapt * (vre - vleake) * ones(Ne) 	# Adaptation current
	lastSpike::Vector{Float64} = -100. * ones(Ncells)				# Last time the neuron spiked
	trace_istdp::Vector{Float64} = zeros(Ncells) 					# Low-pass filtered spike train for iSTDP
	u_vstdp::Vector{Float64} = vre * zeros(Ne)						# Low-pass filtered membrane voltage for LTD
	v_vstdp::Vector{Float64} = vre * zeros(Ne)						# Low-pass filtered membrane voltage for LTP
	x_vstdp::Vector{Float64} = zeros(Ne)							# Low-pass filtered spike train for LTP
	trace_eistdp::Vector{Float64} = zeros(Ncells)					# eiSTDP trace
	trace_expDecay::Vector{Float64} = zeros(Ncells)					# iSTDP₂ trace
	Nsteps::Int64 = round(Int, T/dt)
	inormalize::Int64 = round(Int, dtnormalize/dt)

	# Auxiliary variables 
	xerise::Vector{Float64} = zeros(Ncells)		# for E/I currents (difference of exponentials)
	xedecay::Vector{Float64} = zeros(Ncells)
	xirise::Vector{Float64} = zeros(Ncells)
	xidecay::Vector{Float64} = zeros(Ncells)
	t::Float64 = 0.
	tprev::Float64 = 0.
	ipop::Int64 = 0
	sumwee::Float64 = 0.
	sumwie::Float64 = 0.
	ge::Float64 = 0.
	gi::Float64 = 0.
	spiked::BitVector = falses(Ncells)
	indx::Int64 = 0.
	stim_size::Int64 = size(stim)[2]
	stim_end::Float64 = maximum(stim[3, :])	# End of last stimulation (columns may be in random order)
	nstim_on::Int64 = 0						# Number of stimuli currently on (for the :stim / :rest windows)
	# Plasticity flags, updated every step; normalization of E➡E / E➡I₂ only if vSTDP / eiSTDP is not frozen
	on_vstdp::Bool = false
	on_istdp1::Bool = false
	on_istdp2::Bool = false
	on_eistdp::Bool = false
	on_istdp12::Bool = false
	on_istdp22::Bool = false
	norm_ee::Bool = (win.vstdp != :never)
	norm_ie::Bool = (win.eistdp != :never)
	norm_ii2::Bool = (win.istdp22 != :never)
	windowOn(mode, t, nstim_on) = (t > stdpdelay) && ((mode == :always) || ((mode == :training) && (t < stim_end)) ||
		((mode == :after) && (t >= stim_end)) || ((mode == :stim) && (nstim_on > 0)) || ((mode == :rest) && (nstim_on == 0) && (t < stim_end)))

	# Transient input waves: extra rate per cell (kHz), recomputed every 1 ms while a wave is near
	rwave::Vector{Float64} = zeros(Ncells)
	wave_cells = Dict(:E => 1:Ne, :I1 => (Ne+1):(Ncells-Ni2), :I2 => (Ncells-Ni2+1):Ncells, :I => (Ne+1):Ncells, :all => 1:Ncells)
	for w in waves
		(w.target in keys(wave_cells)) || throw(ArgumentError("wave target must be one of $(keys(wave_cells))"))
		(w.sigma > 0) || throw(ArgumentError("wave sigma must be > 0"))
	end
	wave_on::Bool = false
	iwave::Int64 = round(Int, 1. / dt)		# Update interval of the wave input (steps)

	expdist = Exponential()

	# Single cell initialization
	for cc = 1:Ncells
		v[cc] = vre + (vth0 - vre) * rand()
		if cc <= Ne
			rx[cc] = rex * scale.E
			nextx[cc] = rand(expdist) / rx[cc]
			# Calculate normalization parameters
			@simd for dd = 1:Ne
				sumwee0[cc] += weights[dd, cc]
				(weights[dd, cc] > 0.) && (Nee[cc] += 1)
			end
		else
			rx[cc] = rix * ((cc > Ncells-Ni2) ? scale.I2 : scale.I1)
			nextx[cc] = rand(expdist) / rx[cc]
			if cc > Ncells-Ni2
				indx = round(Int, cc-Ncells+Ni2)
				@simd for dd = 1:Ne
					sumwie0[indx] += weights[dd, cc]
					(weights[dd, cc] > 0.) && (Nie[indx] += 1)
				end
				@simd for dd = (Ncells-Ni2+1):Ncells
					sumwii20[indx] += weights[dd, cc]
				end
			end
		end
	end

	# --- TRACKERS ---
	tracker_indx::Int64 = 1
	Npop::Int64 = size(popmembers, 2)	# Number of assemblies
	tracker =Tracker(T=T, Ni=Ni, Ni2=Ni2, Npop=Npop, tracker_dt=round(Int, T/1_000))
	@unpack tracker_dt , weightsEE, weightsEI, weightsIE = tracker
	tracker_dt /= dt

	@info "Starting simulation"
	# --- Begin main simulation loop ---
	iterSteps = progress ? ProgressBar(1:Nsteps) : (1:Nsteps)
	@inbounds @fastmath for tt in iterSteps
		
		t = dt * tt
		tprev = dt * (tt - 1)

		@. forwardInputsE = 0.
		@. forwardInputsI = 0.

		# Check if we have entered or exited a stimulation period
		if t < (stim_end + 1)
			for ss = 1:stim_size
				if (tprev < stim[2, ss]) && (t >= stim[2, ss])	# Just entered stimulation period
					ipop = round(Int, stim[1, ss])
					@simd for ii = 1:Nmaxmembers
						(popmembers[ii, ipop] != 0) && (rx[popmembers[ii, ipop]] += stim[4, ss])	# Add external drive
					end
					nstim_on += 1
				end
				if (tprev < stim[3, ss]) && (t >= stim[3, ss]) 	# Just exited stimulation period
					ipop = round(Int, stim[1, ss])
					@simd for ii = 1:Nmaxmembers
						(popmembers[ii, ipop] != 0) && (rx[popmembers[ii, ipop]] -= stim[4, ss])	# Subtract external drive
					end
					nstim_on -= 1
				end
			end
		end	# End loop over stimuli

		# Which plasticity rules are active in this step
		on_vstdp = windowOn(win.vstdp, t, nstim_on)
		on_istdp1 = windowOn(win.istdp1, t, nstim_on)
		on_istdp2 = windowOn(win.istdp2, t, nstim_on)
		on_eistdp = windowOn(win.eistdp, t, nstim_on)
		on_istdp12 = windowOn(win.istdp12, t, nstim_on)
		on_istdp22 = windowOn(win.istdp22, t, nstim_on)

		# Transient input waves (every 1 ms while any wave is within 4σ): extra rate per cell
		if !isempty(waves) && (mod(tt - 1, iwave) == 0)
			near = any(w -> (t > w.t0 - 4w.sigma) && (t < w.t0 + w.sweep + 4w.sigma), waves)
			if near || wave_on
				fill!(rwave, 0.)
				for w in waves
					cells = wave_cells[w.target]
					ncell = length(cells)
					for (k, cc) in enumerate(cells)
						delay = (ncell > 1) ? w.sweep * (k - 1) / (ncell - 1) : 0.
						rwave[cc] += w.amp * exp(-(t - w.t0 - delay)^2 / (2 * w.sigma^2))
					end
				end
				# The rate changed: redraw the next external input (exact for a Poisson process, which is memoryless)
				for cc = 1:Ncells
					nextx[cc] = t + rand(expdist) / (rx[cc] + rwave[cc])
				end
				wave_on = near
			end
		end

		# Synaptic normalization
		if mod(tt, inormalize) == 0
			for cc = 1:Ne
				norm_ee || break
				sumwee = 0.
				@simd for dd = 1:Ne
					sumwee += weights[dd, cc]
				end
				@simd for dd = 1:Ne
					if weights[dd, cc] > 0.
						weights[dd, cc] = (weights[dd, cc] / sumwee) * sumwee0[cc]
						if weights[dd, cc] < jeemin
							weights[dd, cc] = jeemin
						elseif weights[dd, cc] > jeemax
							weights[dd, cc] = jeemax
						end
					end
				end
			end
			for cc = (Ncells-Ni2+1):Ncells
				norm_ie || break
				indx = cc - Ncells + Ni2
				sumwie = 0.
				@simd for dd = 1:Ne
					sumwie += weights[dd, cc]
				end
				@simd for dd = 1:Ne
					if weights[dd, cc] > 0.
						weights[dd, cc] = (weights[dd, cc] / sumwie) * sumwie0[indx]
						if weights[dd, cc] < jiemin
							weights[dd, cc] = jiemin
						elseif weights[dd, cc] > jiemax
							weights[dd, cc] = jiemax
						end
					end
				end
			end
			for cc = (Ncells-Ni2+1):Ncells		# I₂➡I₂ (iSTDP₂₂ only redistributes the inhibition each I₂ cell receives)
				norm_ii2 || break
				indx = cc - Ncells + Ni2
				sumwie = 0.
				@simd for dd = (Ncells-Ni2+1):Ncells
					sumwie += weights[dd, cc]
				end
				(sumwie > 0.) || continue
				@simd for dd = (Ncells-Ni2+1):Ncells
					if weights[dd, cc] > 0.
						weights[dd, cc] = clamp((weights[dd, cc] / sumwie) * sumwii20[indx], jii2min, jii2max)
					end
				end
			end
		end  # End normalization

		# --- Update single cells ---
		for cc = 1:Ncells
			trace_istdp[cc] -= dt * trace_istdp[cc] / tauy
			trace_eistdp[cc] -= dt * trace_eistdp[cc] / tau_ie
			trace_expDecay[cc] -= dt * trace_expDecay[cc] / tau_i

			while(t > nextx[cc]) 	# External input
				nextx[cc] += rand(expdist) / (rx[cc] + rwave[cc])
				cc <= Ne ? forwardInputsEPrev[cc] += jex : forwardInputsEPrev[cc] += jix
			end

			xerise[cc] += -dt * xerise[cc] / tauerise + forwardInputsEPrev[cc]
			xedecay[cc] += -dt * xedecay[cc] / tauedecay + forwardInputsEPrev[cc]
			xirise[cc] += -dt * xirise[cc] / tauirise + forwardInputsIPrev[cc]
			xidecay[cc] += -dt * xidecay[cc] / tauidecay + forwardInputsIPrev[cc]

			if cc <= Ne
				vth[cc] += dt * (vth0 - vth[cc]) / tauth
				wadapt[cc] += dt * (aw_adapt * (v[cc] - vleake) - wadapt[cc]) / tauw_adapt
				u_vstdp[cc] += dt * (v[cc] - u_vstdp[cc]) / tauu
				v_vstdp[cc] += dt * (v[cc] - v_vstdp[cc]) / tauv
				x_vstdp[cc] -= dt * x_vstdp[cc] / taux
			end

			if t > (lastSpike[cc] + taurefrac)  # Not in refractory period

				# Update membrane voltage
				ge = (xedecay[cc] - xerise[cc]) / (tauedecay - tauerise)
				gi = (xidecay[cc] - xirise[cc]) / (tauidecay - tauirise)

				if cc <= Ne  # Excitatory neuron, has adaptation
					v[cc] += dt * ((vleake - v[cc] + deltathe * exp((v[cc] - vth[cc]) / deltathe)) / taue + ge * (erev - v[cc]) / C + gi * (irev - v[cc]) / C - wadapt[cc] / C)
					if v[cc] > vpeak
						spiked[cc] = true
						wadapt[cc] += bw_adapt
					end
				else
					v[cc] += dt * ((vleaki - v[cc]) / taui + ge * (erev - v[cc]) / C + gi * (irev - v[cc]) / C)
					if v[cc] > vth0
						spiked[cc] = true
					end
				end

				if spiked[cc]	# Spike occurred
					v[cc] = vre
					lastSpike[cc] = t
					trace_istdp[cc] += 1.
					trace_eistdp[cc] += 1.
					trace_expDecay[cc] += 1.

					if ns[cc] < Nspikes
						ns[cc] += 1
						times[cc, ns[cc]] = t
					end

					if cc <= Ne
						x_vstdp[cc] += 1. / taux
						vth[cc] = vth0 + ath
					end

					# Loop over synaptic projections
					@simd for dd = 1:Ncells
						if cc <= Ne
							forwardInputsE[dd] += weights[cc, dd]
						else
							forwardInputsI[dd] += weights[cc, dd]
						end
					end
				end  # End if(spiked)
			end  # End, if(not refractory)

			# ________________________ Plasticity Rules ________________________
			# _____ iSTDP₁ _____
			if spiked[cc] && on_istdp1
				if cc <= Ne
					# Excitatory neuron fired, modify inputs from 1st i-population
					for dd = (Ne+1):(Ncells-Ni2)
						(weights[dd, cc] == 0.) && (continue)
						weights[dd, cc] += eta * trace_istdp[dd]
						(weights[dd, cc] > jeimax) && (weights[dd, cc] = jeimax)
					end
				elseif cc <= (Ncells - Ni2)
					# 1st i-population neuron fired, modify outputs to excitatory neurons
					for dd = 1:Ne
						(weights[cc, dd] == 0.) && (continue)
						weights[cc, dd] += eta * (trace_istdp[dd] - 2. * r0 * tauy)
						if weights[cc, dd] > jeimax
							weights[cc, dd] = jeimax
						elseif weights[cc, dd] < jeimin
							weights[cc, dd] = jeimin
						end
					end
				end
			end	# End, iSTDP₁

			# _____ iSTDP₂ _____
			if spiked[cc] && on_istdp2
				if cc <= Ne
					# Excitatory neuron fired, modify inputs from 2nd i-population
					for dd = (Ncells - Ni2 + 1):Ncells
						(weights[dd, cc] == 0.) && (continue)
						weights[dd, cc] -= ilamda * ((1. - weights[dd, cc])^mi) * trace_expDecay[dd]
						(weights[dd, cc] < jei2min) && (weights[dd, cc] = jei2min)
					end
				elseif cc > (Ncells - Ni2)
					# 2nd i-population neuron fired, modify outputs to excitatory neurons
					for dd = 1:Ne
						(weights[cc, dd] == 0.) && (continue)
						weights[cc, dd] += ilamda * alfa * (weights[cc, dd]^mi) * trace_expDecay[dd]
						(weights[cc, dd] > jei2max) && (weights[cc, dd] = jei2max)
					end
				end
			end # End, iSTDP₂

			#  _____ eiSTDP _____
			if spiked[cc] && on_eistdp
				if cc <= Ne
					# Excitatory neuron fired, modify outputs to 2nd i-population
					for dd = (Ncells-Ni2+1):Ncells
						(weights[cc, dd] == 0.) && (continue)
						weights[cc, dd] += eta_ie * trace_eistdp[dd]
						(weights[cc, dd] > jiemax) && (weights[cc, dd] = jiemax)
					end
				elseif cc > (Ncells-Ni2)
					# 2nd i-population neuron fired, modify inputs from E neurons
					for dd = 1:Ne
						(weights[dd, cc] == 0.) && (continue)
						weights[dd, cc] += eta_ie * (trace_eistdp[dd] - Adep_ie)
						# weights[dd, cc] -= eta_ie * trace_eistdp[dd]
						if weights[dd, cc] > jiemax
							weights[dd, cc] = jiemax
						elseif weights[dd, cc] < jiemin
							weights[dd, cc] = jiemin
						end
					end
				end
			end # End, eiSTDP

			# _____ iSTDP₁₂ (I₁➡I₂): symmetric Hebbian with target I₂ rate r0_i2, as iSTDP₁ _____
			if spiked[cc] && on_istdp12
				if cc > (Ncells - Ni2)
					# I₂ neuron fired, potentiate inputs from I₁ neurons that fired recently
					for dd = (Ne+1):(Ncells-Ni2)
						(weights[dd, cc] == 0.) && (continue)
						weights[dd, cc] += eta_i12 * trace_istdp[dd]
						(weights[dd, cc] > jii12max) && (weights[dd, cc] = jii12max)
					end
				elseif cc > Ne
					# I₁ neuron fired, modify outputs to I₂ (net depression onto I₂ neurons firing below r0_i2)
					for dd = (Ncells-Ni2+1):Ncells
						(weights[cc, dd] == 0.) && (continue)
						weights[cc, dd] += eta_i12 * (trace_istdp[dd] - 2. * r0_i2 * tauy)
						if weights[cc, dd] > jii12max
							weights[cc, dd] = jii12max
						elseif weights[cc, dd] < jii12min
							weights[cc, dd] = jii12min
						end
					end
				end
			end # End, iSTDP₁₂

			# _____ iSTDP₂₂ (I₂➡I₂): anti-Hebbian, no rate target (normalized above) _____
			if spiked[cc] && on_istdp22 && (cc > (Ncells - Ni2))
				for dd = (Ncells-Ni2+1):Ncells
					# cc is postsynaptic, dd fired before (pre→post): depression
					if weights[dd, cc] != 0.
						weights[dd, cc] -= eta_i22 * trace_istdp[dd]
						(weights[dd, cc] < jii2min) && (weights[dd, cc] = jii2min)
					end
					# cc is presynaptic, dd fired before (post→pre): depression (symmetric) or potentiation (asymmetric)
					if weights[cc, dd] != 0.
						weights[cc, dd] += (asym_i22 ? 1. : -1.) * eta_i22 * trace_istdp[dd]
						if weights[cc, dd] < jii2min
							weights[cc, dd] = jii2min
						elseif weights[cc, dd] > jii2max
							weights[cc, dd] = jii2max
						end
					end
				end
			end # End, iSTDP₂₂

			# ___________ vSTDP ___________
			# vSTDP, LTD component
			if spiked[cc] && on_vstdp && (cc <= Ne)
				for dd = 1:Ne 	# Depress weights from cc to dd
					(weights[cc, dd] == 0.) && (continue)
					if u_vstdp[dd] > thetaltd
						weights[cc, dd] -= altd * (u_vstdp[dd] - thetaltd)
						(weights[cc, dd] < jeemin) && (weights[cc, dd] = jeemin)
					end
				end
			end  # End, LTD

			# vSTDP, LTP component
			if on_vstdp && (cc <= Ne) && (v[cc] > thetaltp) && (v_vstdp[cc] > thetaltd)
				for dd = 1:Ne
					(weights[dd, cc] == 0.) && (continue)
					weights[dd, cc] += dt * altp * x_vstdp[dd] * (v[cc] - thetaltp) * (v_vstdp[cc] - thetaltd)
					(weights[dd, cc] > jeemax) && (weights[dd, cc] = jeemax)
				end
			end # End LTP
		end  # End, loop over cells
		@. forwardInputsEPrev = forwardInputsE
		@. forwardInputsIPrev = forwardInputsI
		@. spiked = false

		# --- TRACKERS ---
		if mod(tt-1, tracker_dt) == 0
			for ipop = 1:Npop
				pmembers = filter(i->i>0, popmembers[:, ipop])
				for iipop = 1:Npop
					ppmembers = filter(i->i>0, popmembers[:, iipop])
					weightsEE[iipop, ipop, tracker_indx] = sum(@view weights[ppmembers, pmembers])
				end
				for cc = 1:Ni
					weightsIE[cc, ipop, tracker_indx] = sum(@view weights[cc+Ne, pmembers])
					if cc > (Ni - Ni2)
						weightsEI[(cc-(Ni-Ni2)), ipop, tracker_indx] = sum(@view weights[pmembers, (cc+Ne)])
					end
				end
			end
			tracker_indx += 1
		end
	end # End, loop over time

	print("\r")
	times = times[:, 1:maximum(ns)]

	return times, weights, popmembers, weightsEE, weightsIE, weightsEI
end
