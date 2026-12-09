# Generates sweep/stage1_configs.txt: one line of run_config.jl arguments per run.
# 4-D maximin Latin hypercube over the I-to-I strengths (one seed, common across configs) + baseline on 2 seeds.
using Random

ranges = (jii12=(12., 45.),	# I1→I2   (baseline 24.3; thesis: ≥40 silences I2, ≤20 strong interference)
	jii2=(10., 50.),		# I2→I2   (baseline 30)
	ji2i1=(4., 32.),		# I2→I1   (baseline 16.2, previously tied to jii)
	jii=(8., 30.))			# I1→I1   (baseline 16.2)
N = 18
rng = MersenneTwister(2026)

function lhs(rng, N, d)
	X = zeros(N, d)
	for j = 1:d
		X[:, j] = (randperm(rng, N) .- rand(rng, N)) ./ N
	end
	return X
end
mindist(X) = minimum(sum(abs2, X[i, :] .- X[j, :]) for i = 1:size(X, 1) for j = (i+1):size(X, 1))
best = lhs(rng, N, 4)
for _ = 1:5000
	X = lhs(rng, N, 4)
	mindist(X) > mindist(best) && (global best = X)
end

open(joinpath(@__DIR__, "stage1_configs.txt"), "w") do io
	println(io, "id=s1_base_seed1 seed=1")
	println(io, "id=s1_base_seed2 seed=2")
	for i = 1:N
		vals = [round(lo + best[i, j] * (hi - lo), digits=1) for (j, (lo, hi)) in enumerate(values(ranges))]
		kv = join(("$(k)=$(v)" for (k, v) in zip(keys(ranges), vals)), " ")
		println(io, "id=s1_$(lpad(i, 2, '0')) seed=1 ", kv)
	end
end
print(read(joinpath(@__DIR__, "stage1_configs.txt"), String))
