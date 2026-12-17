module InhSequences
    using UnPack
    using Random
    using Parameters
    using Statistics
    using ProgressBars
    using LinearAlgebra
    using Distributions

    include("structs.jl")
    include("simulation.jl")
    include("utils.jl")
    include("evaluate.jl")

    export simnew, sim
    export makeStim, makeStimSeq, makeStimSeq_brief
    export findI2populations, convolveSpikes, getPopulationRates
    export evaluateNetwork, makeWaves, structure_summary, FROZEN
    export InitializationParameters, NeuronalParameters, SynapticParameters, PlasticityParameters, SimulationParameters
end # module InhSequences
