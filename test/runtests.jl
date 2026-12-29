using TestItemRunner, Test

@testitem "Bosonic Configuration Tests" begin
    include("utils.jl")
    Hilbert = BosonHilbertSpace(10, OccupationNumberConstraint(0, 1))
    RNG = StableRNG(1234)
    config = BosonConfig(Hilbert)
    
    @testset "Int8 Variables" begin
        @test size(config) === (10,)
        @test config == BosonConfig(zeros(Int8,10))
        @test fulfills_constraint(config, Hilbert)
        rand!(RNG,config)
        @test !fulfills_constraint(config, Hilbert)
    end

    config1 = BosonConfig(zeros(Bool,10))
    config2 = BosonConfig(BitVector(zeros(Bool,10)))
    
    for config in (config1, config2)
        @testset "Bool Variables" begin
            @test size(config) === (10,)
            @test fulfills_constraint(config, Hilbert)
            rand!(RNG,config)
            @test fulfills_constraint(config, Hilbert)
        end
    end

    @testset "HardCoreConstraint" begin
        Hilbert = BosonHilbertSpace(10, HardCoreConstraint())
        config = BosonConfig(Hilbert)
        @test fulfills_constraint(config, Hilbert)
        rand!(RNG,config)
        @test fulfills_constraint(config, Hilbert)
    end

end

@testitem "AbstractConfigs" begin
    include("utils.jl")
    struct TestConfig{T} <: AbstractConfig{T,1}
        data::Matrix{T}
    end
    Base.parent(x::TestConfig) = x.data

    x = TestConfig(zeros(Int,10,2))
    @test getindex(x,1) == 0
    setindex!(x,1,1)
    @test x[1] == 1
    @test getindex(x,1,1) == 1

    @test sum(x) == 1

end
@testitem "Sparse Move Tests" begin
    include("utils.jl")
    moves = [
        Int8[0,-1,1],
        Int8[0,1,-1],
        Int8[1,0,1],
        Int8[-1,0,-1],
    ]

    moves_binary = [
        Bool[0,1,1],
        Bool[1,0,1]
    ]

    weights = -[0.5, 0.5, 0.2,0.2]
    weights_bin = -[0.5, 0.2]
    
    Hilbert = BosonHilbertSpace(3, HardCoreConstraint())

    diag = ZeroDiagOperator()
    local_op = localOperator(moves, weights, diag, Hilbert)

    config = BosonConfig(Int8[1,1,0])
    config_Bin = BosonConfig(Bool[1,1,0])

    @testset "SparseMove" begin
        move = GFMC.get_move(local_op, 1)
        GFMC.apply!(config, move)
        @test config == [1,0,1]
    end

    @testset "SparseMoveBinary" begin
        local_op_binary = localOperator(moves_binary, weights_bin, diag, Hilbert)
        move_binary = GFMC.get_move(local_op_binary, 1)
        GFMC.apply!(config_Bin, move_binary)
        @test config_Bin == Bool[1,0,1]
    end
end

##
@testitem "Diagonal Operator Tests" begin
    include("utils.jl")
    Nsites = 5
    Hilbert = BosonHilbertSpace(Nsites, HardCoreConstraint())
    x = BosonConfig(Hilbert)
    
    RNG = StableRNG(1234)
    rand!(RNG,x)

    d = rand(RNG, Nsites)
    v = rand(RNG, Nsites, Nsites)

    H1 = OneBodyDiagOperator(d)
    H2 = TwoBodyDiagOperator(v)

    Hsum = H1 + H2

    @testset "Diagonal Operators" begin
        @test Hsum isa DiagOperatorSum
        @test H1(x) == d'*x
        @test H2(x) == x'v*x
        @test Hsum(x) == H1(x)+H2(x)
    end
end
##
@testitem "Bosonic Walker Ensemble Tests" begin
    include("utils.jl")
    Hilbert = BosonHilbertSpace(3, HardCoreConstraint())
    config = BosonConfig(Hilbert)
    logψ = GFMC.EqualWeightSuperposition()
    
    CT = ContinuousTimePropagator(1.)
    
    H = localOperator(
        [
            Bool[0,1,1],
            Bool[0,0,1],
            Bool[0,1,0],
            Bool[1,1,0],
            ]
    , -[0.5, 0.3, 0.2 ,0.4], ZeroDiagOperator(), Hilbert)
    
    NumWalkers = 8
    ensemble = GFMC.allocate_walkerEnsemble(config,logψ,NumWalkers,H)
    @testset "FlipMoves" begin
        move = H.moves[1]
        @test move === GFMC.FlipMove(SC.SmallVector{2,Int}((2,3)))

        GFMC.move_dx_before(H.moves[1],config) === SC.SmallVector{2,Bool}((1,1))
        @test iszero(config)
        
        GFMC.apply!(config, move)
        @test config == Bool[0,1,1]
        GFMC.move_dx_after(H.moves[1],config) === SC.SmallVector{2,Bool}((1,1))

        GFMC.apply_inverse!(config, move)
        

    end
    @testset "Walker Ensemble Construction" begin
        @test length(ensemble.Configs) == NumWalkers
        @test length(ensemble.WalkerWeights) == NumWalkers
        @test length(ensemble.MoveWeights) == NumWalkers
        @test length(ensemble.Buffers) == NumWalkers
        @test all(length.(ensemble.MoveWeights) .== 4)
    end
    
    move_weights = GFMC.getMoveWeights(ensemble,1)
    
    GFMC.get_markov_weights!(move_weights, config, H, logψ, Hilbert, GFMC.getBuffer(ensemble, 1))
    operator_weights = GFMC.get_offdiagonal_elements(H)
    
    @testset "Markov Weights" begin
        @test all(>=(0), move_weights)
        @test move_weights == -operator_weights
    end
    
    RNG = [StableRNG(1234)]
    GFMC.propagateWalkers!(ensemble, H, logψ, Hilbert, CT, GFMC.SingleThreaded(),RNG)
    
    AllConfs = stack(ensemble.Configs)
    @testset "Continuous Time Propagation" begin
        @test AllConfs == Bool[0 0 0 0 1 0 0 0; 1 0 1 0 1 1 0 1; 0 1 1 0 0 0 0 1]
        GFMC.propagateWalkers!(ensemble, H, logψ, Hilbert, CT, GFMC.SingleThreaded(),RNG)

        @test stack(ensemble.Configs) != AllConfs
    end

end
##
@testitem "Discrete Propagator Walker Ensemble Tests" begin
    include("utils.jl")
    Hilbert = BosonHilbertSpace(3, HardCoreConstraint())
    config = BosonConfig(Hilbert)
    logψ = GFMC.EqualWeightSuperposition()

    DT = DiscretePropagator(1., 3)

    H = localOperator(
        [
            Bool[0,1,1],
            Bool[0,0,1],
            Bool[0,1,0],
            Bool[1,1,0],
            ]
    , -[0.5, 0.3, 0.2 ,0.4], ZeroDiagOperator(), Hilbert)

    NumWalkers = 8
    ensemble = GFMC.allocate_walkerEnsemble(config,logψ,NumWalkers,H)

    RNG = [StableRNG(1234)]
    GFMC.propagateWalkers!(ensemble, H, logψ, Hilbert, DT, GFMC.SingleThreaded(),RNG)

    @testset "Weights and Energies" begin
        @test all(isfinite, GFMC.getWalkerWeights(ensemble))
        @test all(>=(0), GFMC.getWalkerWeights(ensemble))
        @test all(isfinite, GFMC.getLocalEnergies(ensemble))
    end

    AllConfs = stack(ensemble.Configs)
    @testset "Discrete Time Propagation" begin
        @test AllConfs != zeros(Bool,3,NumWalkers)
    end

    @testset "Reproducibility" begin
        ensemble2 = GFMC.allocate_walkerEnsemble(config,logψ,NumWalkers,H)
        RNG2 = [StableRNG(1234)]
        GFMC.propagateWalkers!(ensemble2, H, logψ, Hilbert, DT, GFMC.SingleThreaded(),RNG2)

        @test stack(ensemble2.Configs) == AllConfs
        @test GFMC.getWalkerWeights(ensemble2) == GFMC.getWalkerWeights(ensemble)
        @test GFMC.getLocalEnergies(ensemble2) == GFMC.getLocalEnergies(ensemble)
    end
end
##


@testitem "main Usage" begin
    include("utils.jl")
    
    (;Hilbert,H) = getExampleHardcore(3,4,StableRNG(1234))

    config = BosonConfig(Hilbert)
    RNG = StableRNG(1234)
    rand!(RNG,config)
    logψ = GFMC.EqualWeightSuperposition()
    NWalkers = 10
    CT = ContinuousTimePropagator(1.)
    

    prob = GFMCProblem(config, NWalkers, CT; logψ, H, Hilbert)

    @testset "runGFMC" begin
        obs = NoObserver()
        runGFMC!(prob, obs, 10; rng= RNG)
        AllConfs = stack(prob.Walkers.Configs)
        @test AllConfs != zeros(Bool,3,NWalkers)
    end

    outfile = tempname()

    NSteps = 5

    ConfSaverFile = ConfigObserver(outfile, config, NSteps, NWalkers)

    @testset "ConfigObserver" begin

        @test isfile(outfile)
        runGFMC!(prob, ConfSaverFile, NSteps; rng= RNG)

        GFMC.HDF5.h5open(outfile, "r") do file
            @test haskey(file, "SaveConfigs")

            SaveConfigs = read(file["SaveConfigs"])

            @test haskey(file, "TotalWeights")
            TotalWeights = read(file["TotalWeights"])
            @test haskey(file, "energies")
            energies = read(file["energies"])
            @test haskey(file, "reconfigurationTable")
            reconfigurationTable = read(file["reconfigurationTable"])

            testSaveConf(SaveConfigs,TotalWeights,energies,reconfigurationTable,3,NWalkers,NSteps)
        end
    end
end

@testitem "Accumulator TFI" begin
    include("utils.jl")
    using GreenFunctionMonteCarlo.Statistics:mean

    function E_critPoint_exact(L)
        return 1 - csc(pi / (2 * (2 * L + 1)))
    end

    using GreenFunctionMonteCarlo.LinearAlgebra
    NSites = 2
    NSteps = 1500
    mProj = 20
    NWalkers = 2

    RNG = StableRNG(1234)

    Hilbert = BosonHilbertSpace(NSites, HardCoreConstraint())
    moves = eachcol(Bool.(I(NSites))) # each move flips a single spin
    offdiagElements = -ones(NSites)
    Hxx = DiagOperator(x-> sum(σz(i, x) * σz(i + 1, x) for i in eachindex(x)[1:end-1]))

    H = localOperator(moves, offdiagElements, Hxx, Hilbert)

    config = BosonConfig(Hilbert)
    rand!(RNG,config)
    logψ = GFMC.EqualWeightSuperposition()
    CT = ContinuousTimePropagator(0.1)
    
    prob = GFMCProblem(config, NWalkers, CT; logψ, H, Hilbert)

    # Estimate weights for the continuous time propagator

    weight_normalization, w_avg_estimate = GFMC.estimate_weights_continuousTime!(prob;Nepochs=3,Nsamples=30,mProj = 20,rng = RNG)
    CT = ContinuousTimePropagator(0.1, w_avg_estimate)
    
    outfile = tempname()

    BObs = GFMC.BasicObserver(outfile, NSteps, NWalkers)
    CObs = GFMC.ConfigurationObserver(outfile, config, NSteps, NWalkers)
    
    BasicAccumulatorFile = GFMC.BasicAccumulator(outfile, mProj, NWalkers; weight_normalization)
    ObsAccumulatorFile = GFMC.ObservableAccumulator(outfile,OccupationNumber(NSites),BasicAccumulatorFile, mProj, NWalkers, Threads.nthreads())

    Observer = GFMC.CombinedObserver((BObs, CObs,BasicAccumulatorFile, ObsAccumulatorFile))

    runGFMC!(prob, Observer, NSteps; rng = RNG)

    Energy = GFMC.getEnergies(BObs.TotalWeights, BObs.energies, mProj)
    # Energy_direct = BasicAccumulatorFile.en_numerator ./ BasicAccumulatorFile.Gnp_denominator .*NSites
    Energy_direct = mean(GFMC.get_energy_from_accumulator_bunching(BasicAccumulatorFile, 1)) .* NSites
    @testset "BasicAccumulator" begin

        @test isfile(outfile)

        GFMC.HDF5.h5open(outfile, "r") do file
            @test haskey(file, "Gnp_denominator")

            Gnp_denominator = read(file["Gnp_denominator"])

            @test haskey(file, "en_numerator")
            en_numerator = read(file["en_numerator"])
            @test !iszero(Gnp_denominator)
            @test !iszero(en_numerator)

            @test Energy ≈ Energy_direct atol = 1e-10
            @test Energy[end÷2] ≈ E_critPoint_exact(NSites) rtol = 3e-2
        end
    end

    Gnps = GFMC.precomputeNormalizedAccWeight(BObs.TotalWeights,2mProj)

    n_avg = stack(getObs_diagonal(Gnps,CObs.SaveConfigs,BObs.reconfigurationTable,OccupationNumber(NSites),1:mProj))

    n_avg_direct = mean(GFMC.get_obs_from_accumulator_bunching(ObsAccumulatorFile, 1))

    direct_mean = dropdims(mean( CObs.SaveConfigs,dims = (2,3)),dims=(2,3))
    
    @testset "ObservableAccumulator" begin

        @test isfile(outfile)
        GFMC.HDF5.h5open(outfile, "r") do file
            @test haskey(file, "OccupationNumber_denominator")

            OccupationNumber_denominator = read(file["OccupationNumber_denominator"])

            @test haskey(file, "OccupationNumber_numerator")
            OccupationNumber_numerator = read(file["OccupationNumber_numerator"])
            @test !iszero(OccupationNumber_denominator)
            @test !iszero(OccupationNumber_numerator)

            @test n_avg_direct[:,1] ≈ direct_mean atol = 1e-13
            @test n_avg ≈ n_avg_direct atol = 1e-10
        end
    end
end

@testitem "Accumulator TFI Discrete" begin
    include("utils.jl")
    using GreenFunctionMonteCarlo.Statistics:mean

    function E_critPoint_exact(L)
        return 1 - csc(pi / (2 * (2 * L + 1)))
    end
    σz(n::Bool) = (1 - 2 * n)
    σz(i, conf::AbstractArray) = σz(conf[i])

    using GreenFunctionMonteCarlo.LinearAlgebra
    NSites = 2
    NSteps = 1500
    mProj = 20
    NWalkers = 2
    nBranch = 5

    RNG = StableRNG(1234)

    Hilbert = BosonHilbertSpace(NSites, HardCoreConstraint())
    moves = eachcol(Bool.(I(NSites))) # each move flips a single spin
    offdiagElements = -ones(NSites)
    # Negative J: the diagonal (Ising) term has the opposite sign of the "Accumulator TFI" test above.
    # On this bipartite open chain, the staggered gauge transformation σz_i -> -σz_i on alternating sites
    # maps J -> -J while leaving the transverse-field term invariant, so the spectrum (and hence the exact
    # critical-point ground energy) is identical between positive- and negative-J TFI here.
    Hxx = DiagOperator(x-> -sum(σz(i, x) * σz(i + 1, x) for i in eachindex(x)[1:end-1]))

    H = localOperator(moves, offdiagElements, Hxx, Hilbert)

    config = BosonConfig(Hilbert)
    rand!(RNG,config)
    logψ = GFMC.EqualWeightSuperposition()

    # J is negative here, so H_xx(x) <= 0 for all reachable configurations, and Λ=1 keeps the self-loop
    # weight Λ - H_xx(x) safely positive without needing any pre-tuning of w_avg_estimate.
    DT = DiscretePropagator(1., nBranch)

    prob = GFMCProblem(config, NWalkers, DT; logψ, H, Hilbert)

    outfile = tempname()

    BObs = GFMC.BasicObserver(outfile, NSteps, NWalkers)
    CObs = GFMC.ConfigurationObserver(outfile, config, NSteps, NWalkers)

    BasicAccumulatorFile = GFMC.BasicAccumulator(outfile, mProj, NWalkers)
    ObsAccumulatorFile = GFMC.ObservableAccumulator(outfile,OccupationNumber(NSites),BasicAccumulatorFile, mProj, NWalkers, Threads.nthreads())

    Observer = GFMC.CombinedObserver((BObs, CObs,BasicAccumulatorFile, ObsAccumulatorFile))

    runGFMC!(prob, Observer, NSteps; rng = RNG)

    Energy = GFMC.getEnergies(BObs.TotalWeights, BObs.energies, mProj)
    Energy_direct = mean(GFMC.get_energy_from_accumulator_bunching(BasicAccumulatorFile, 1)) .* NSites
    @testset "BasicAccumulator" begin

        @test isfile(outfile)

        GFMC.HDF5.h5open(outfile, "r") do file
            @test haskey(file, "Gnp_denominator")

            Gnp_denominator = read(file["Gnp_denominator"])

            @test haskey(file, "en_numerator")
            en_numerator = read(file["en_numerator"])
            @test !iszero(Gnp_denominator)
            @test !iszero(en_numerator)

            @test Energy ≈ Energy_direct atol = 1e-10
            @test Energy[end÷2] ≈ E_critPoint_exact(NSites) rtol = 3e-2
        end
    end

    Gnps = GFMC.precomputeNormalizedAccWeight(BObs.TotalWeights,2mProj)

    n_avg = stack(getObs_diagonal(Gnps,CObs.SaveConfigs,BObs.reconfigurationTable,OccupationNumber(NSites),1:mProj))

    n_avg_direct = mean(GFMC.get_obs_from_accumulator_bunching(ObsAccumulatorFile, 1))

    direct_mean = dropdims(mean( CObs.SaveConfigs,dims = (2,3)),dims=(2,3))

    @testset "ObservableAccumulator" begin

        @test isfile(outfile)
        GFMC.HDF5.h5open(outfile, "r") do file
            @test haskey(file, "OccupationNumber_denominator")

            OccupationNumber_denominator = read(file["OccupationNumber_denominator"])

            @test haskey(file, "OccupationNumber_numerator")
            OccupationNumber_numerator = read(file["OccupationNumber_numerator"])
            @test !iszero(OccupationNumber_denominator)
            @test !iszero(OccupationNumber_numerator)

            @test n_avg_direct[:,1] ≈ direct_mean atol = 1e-13
            @test n_avg ≈ n_avg_direct atol = 1e-10
        end
    end
end

@testitem "RNG Threading reproducibility" begin
    include("utils.jl")
    using GreenFunctionMonteCarlo.Statistics:mean

    using GreenFunctionMonteCarlo.LinearAlgebra
    NSites = 8
    NSteps = 50
    mProj = 10
    NWalkers = 8

    Hilbert = BosonHilbertSpace(NSites, HardCoreConstraint())
    moves = eachcol(Bool.(I(NSites)))

    offdiagElements = -ones(NSites)
    Hxx = DiagOperator(x-> sum(σz(i, x) * σz(i + 1, x) for i in eachindex(x)[1:end-1]))

    H = localOperator(moves, offdiagElements, Hxx, Hilbert)

    config = BosonConfig(Hilbert)

    logψ = GFMC.EqualWeightSuperposition()
    CT = ContinuousTimePropagator(0.1)

    prob1 = GFMCProblem(config, NWalkers, CT; logψ, H, Hilbert)
    prob2 = GFMCProblem(config, NWalkers, CT; logψ, H, Hilbert)

    BObs1 = GFMC.BasicObserver(NSteps, NWalkers)
    BObs2 = GFMC.BasicObserver(NSteps, NWalkers)

    RNG1 = TaskLocalRNG()
    Random.seed!(RNG1, 1234)
    runGFMC!(prob1, BObs1, NSteps;rng = RNG1, parallelization = GFMC.MultiThreaded(2))

    RNG2 = TaskLocalRNG()
    Random.seed!(RNG2, 1234)
    runGFMC!(prob2, BObs2, NSteps;rng = RNG2, parallelization = GFMC.MultiThreaded(2))


    @testset "rng confs" begin
        @test prob1.Walkers.Configs == prob2.Walkers.Configs
        @test prob1.Walkers.WalkerWeights == prob2.Walkers.WalkerWeights
        @test BObs1.reconfigurationTable == BObs2.reconfigurationTable
        @test BObs1.energies == BObs2.energies
        @test BObs1.TotalWeights == BObs2.TotalWeights
    end
end

@testitem "MinimalReconfiguration records true walker ancestry" begin
    # Regression test for a bug where minimizeReconfiguration! computed the correct walker
    # ensemble (statistically) but left reconfigurationList (saved verbatim into
    # reconfigurationTable) out of sync with the copies actually performed by _replace_walkers!,
    # silently biasing every diagonal-observable backward-population trace (getPopulationMatrix!)
    # while leaving getEnergies (which never touches reconfigurationTable) unaffected.
    include("utils.jl")

    NWalkers = 20
    # getExampleHardcore uses ZeroDiagOperator() -- with EqualWeightSuperposition, every walker's
    # branching weight update is then identical regardless of its configuration, so
    # MinimalReconfiguration is (correctly) a documented no-op and this test would never exercise
    # any actual copies. getMinimalExample (a real TFI diagonal energy) gives genuine per-walker
    # weight spread instead.
    (;Hilbert,H) = getMinimalExample(6, 1.0, 1.0)

    config = BosonConfig(Hilbert)
    rand!(StableRNG(22), config)
    logψ = GFMC.EqualWeightSuperposition()
    CT = ContinuousTimePropagator(0.3)
    prob = GFMCProblem(config, NWalkers, CT; logψ, H, Hilbert, parallelization = GFMC.SingleThreaded())

    # Propagate a few real steps (no reconfiguration yet) so walker weights become genuinely
    # unequal -- MinimalReconfiguration is a documented no-op for identical weights, which
    # wouldn't exercise the copy/ancestry-recording logic this test targets at all.
    RNGs = [StableRNG(33)]
    for _ in 1:3
        GFMC.propagateWalkers!(prob.Walkers, H, logψ, Hilbert, CT, GFMC.SingleThreaded(), RNGs)
    end

    pre_configs = [copy(GFMC.getConfig(prob.Walkers, α)) for α in 1:NWalkers]

    reconfiguration = GFMC.MinimalReconfiguration(NWalkers)
    GFMC.reconfigurateWalkers!(prob.Walkers, reconfiguration, GFMC.SingleThreaded(), RNGs)
    # Sanity check that this scenario actually exercises real branching/death -- otherwise the
    # test below would trivially pass without ever touching the bug it's meant to catch.
    @test !isempty(reconfiguration.dead_walkers)

    list = GFMC.get_reconfigurationList(reconfiguration)
    @testset "reconfigurationList matches actual copies" begin
        for α in 1:NWalkers
            @test GFMC.getConfig(prob.Walkers, α) == pre_configs[list[α]]
        end
    end
end

@testitem "TFI L=3 open BC with Jastrow vs exact diagonalization" begin
    include("utils.jl")
    using GreenFunctionMonteCarlo.LinearAlgebra
    using GreenFunctionMonteCarlo.SparseArrays

    L = 3
    h, J = 0.4, 1.0

    Hilbert = BosonHilbertSpace(L, HardCoreConstraint())
    moves = [Bool[0 for _ in 1:L] for _ in 1:L]
    offdiagElements = zeros(Float64, L)
    for i in eachindex(moves)
        moves[i][i] = true
        offdiagElements[i] = -h
    end
    Hxx(conf) = -J * sum(σz(i, conf) * σz(i + 1, conf) for i in eachindex(conf)[1:end-1])
    H = localOperator(moves, offdiagElements, DiagOperator(Hxx), Hilbert)

    # Exact diagonalization reference (open BC; L=3 -> 2^3=8 states, trivial dense construction).
    # Convention: site 1 is the leftmost/most-significant tensor factor -- this only needs to be
    # self-consistent between the Hamiltonian and the Sz_i operators below, not matched to any
    # external convention.
    id = sparse(1.0I, 2, 2)
    σxmat = sparse([0.0 1.0; 1.0 0.0])
    σzmat = sparse([1.0 0.0; 0.0 -1.0])
    siteop(op, i) = foldl(kron, [k == i ? op : id for k in 1:L])
    Sz = [siteop(σzmat, i) for i in 1:L]
    Hmat = -J * sum(Sz[i] * Sz[i+1] for i in 1:(L-1)) - h * sum(siteop(σxmat, i) for i in 1:L)
    evals, evecs = eigen(Symmetric(Matrix(Hmat)))
    E0_exact = evals[1]
    ψ0 = evecs[:, 1]
    SzSz_exact = [ψ0' * (Sz[i] * Sz[j]) * ψ0 for i in 1:L, j in 1:L]

    # Decent (non-trivial) nearest-neighbor Jastrow guiding function on the hardcore-boson
    # representation -- EqualWeightSuperposition converges too slowly for a tight test.
    vij_jastrow = zeros(Float32, L, L)
    for i in 1:(L-1)
        vij_jastrow[i, i+1] = vij_jastrow[i+1, i] = 0.5f0
    end
    logψ = Jastrow(zeros(Float32, L), vij_jastrow)

    startConfig = BosonConfig(Hilbert)
    NWalkers = 300
    NSteps = 3000
    mProj = 30
    propagator = ContinuousTimePropagator(0.1)

    problem = GFMCProblem(startConfig, NWalkers, propagator; logψ, H, Hilbert)
    runGFMC!(problem, NoObserver(), 400; rng = StableRNG(101))
    ConfObs = ConfigObserver(startConfig, NSteps, NWalkers)
    runGFMC!(problem, ConfObs, NSteps; rng = StableRNG(202))

    E_gfmc = getEnergies(ConfObs, mProj)[end]
    @test isapprox(E_gfmc, E0_exact; atol = 0.1)

    SpinCorr = SpinCorrelations(L)
    SzSz_res = getObs_diagonal(ConfObs, SpinCorr, 1:mProj)
    SzSz_mat = get_matrix_from_tri(SzSz_res[end], SpinCorr.i_inds, SpinCorr.j_inds)
    @test all(isapprox.(SzSz_mat, SzSz_exact; atol = 0.05))
end

@testitem "Offdiagonal Observable Operator Tests" begin
    include("utils.jl")
    Hilbert = BosonHilbertSpace(3, HardCoreConstraint())
    logψ = GFMC.EqualWeightSuperposition()

    moves = [
        Bool[1,0,0],
        Bool[0,1,0],
        Bool[0,0,1],
    ]
    O = GFMC.offdiagonalObservable(moves, (idx, ψratio, x) -> ψratio, Hilbert)

    config = BosonConfig(Hilbert)
    Buffer = GFMC.allocate_GWF_buffer(logψ, config)
    weights = zeros(GFMC.n_moves(O))

    GFMC.get_observable_weights!(weights, config, O, logψ, Hilbert, Buffer)

    @testset "Weights" begin
        @test GFMC.n_moves(O) == 3
        @test weights ≈ ones(3)
    end

    RNG = StableRNG(1234)
    move, w = GFMC.sample_and_apply_observable!(config, weights, O, RNG)

    @testset "Sampling" begin
        @test move !== nothing
        @test w ≈ 3.0
        @test count(config) == 1
    end

    @testset "Reproducibility" begin
        config2 = BosonConfig(Hilbert)
        Buffer2 = GFMC.allocate_GWF_buffer(logψ, config2)
        weights2 = zeros(GFMC.n_moves(O))
        GFMC.get_observable_weights!(weights2, config2, O, logψ, Hilbert, Buffer2)

        RNG2 = StableRNG(1234)
        move2, w2 = GFMC.sample_and_apply_observable!(config2, weights2, O, RNG2)

        @test config2 == config
        @test w2 == w
    end
end

@testitem "Forward Walking Slot Mechanics" begin
    include("utils.jl")
    Hilbert = BosonHilbertSpace(3, HardCoreConstraint())
    logψ = GFMC.EqualWeightSuperposition()

    moves = [
        Bool[0,1,1],
        Bool[0,0,1],
        Bool[0,1,0],
        Bool[1,1,0],
    ]
    H = localOperator(moves, -[0.5, 0.3, 0.2, 0.4], ZeroDiagOperator(), Hilbert)
    Observable = GFMC.offdiagonalObservable(moves, (idx, ψratio, x) -> ψratio, Hilbert)

    config = BosonConfig(Hilbert)
    NWalkers = 4
    Walkers = GFMC.allocate_walkerEnsemble(config, logψ, NWalkers, H)
    GFMC.compute_GWF_buffers!(Walkers, logψ)
    GFMC.getWalkerWeights(Walkers) .= 1  # seeds are reweighted by the walker step weights (zero after allocation)

    CT = ContinuousTimePropagator(1.)
    mProj = 4
    cadence = 2
    n_slots = fld(mProj, cadence) + 1
    slots = [GFMC.allocate_forward_walking_slot(config, logψ, NWalkers, H) for _ in 1:n_slots]
    weights_buf = zeros(GFMC.n_moves(Observable))
    RNG = StableRNG(99)

    @testset "Seeding and advancing" begin
        @test count(s -> s.active, slots) == 0

        GFMC.seed_from_main_population!(slots[1], Walkers, Observable, logψ, Hilbert, 1, weights_buf, RNG)
        @test slots[1].active
        @test slots[1].n_seed == 1
        @test slots[1].step == 0
        @test slots[1].cum_weight == 1.0
        @test all(isfinite, slots[1].seed_weights)

        for _ in 1:mProj
            GFMC.advance_slot!(slots[1], CT, logψ, H, Hilbert, 1.0, GFMC.SingleThreaded(), RNG)
        end
        @test slots[1].step == mProj
        @test isfinite(slots[1].cum_weight)
    end

    @testset "Free slot lookup" begin
        free1 = GFMC._find_free_slot(slots)
        @test !free1.active
        free1.active = true

        free2 = GFMC._find_free_slot(slots)
        @test !free2.active
        @test free2 !== free1
    end
end

@testitem "Forward Walking Accumulator TFI" begin
    include("utils.jl")
    using GreenFunctionMonteCarlo.LinearAlgebra

    σz(n::Bool) = (1 - 2 * n)
    σz(i, conf::AbstractArray) = σz(conf[i])

    NSites = 2
    NSteps = 1500
    m_proj_Basic = 20
    mProj = 6
    cadence = 3
    NWalkers = 2

    RNG = StableRNG(1234)

    Hilbert = BosonHilbertSpace(NSites, HardCoreConstraint())
    moves = collect(eachcol(Bool.(I(NSites))))
    offdiagElements = -ones(NSites)
    Hxx = DiagOperator(x -> sum(σz(i, x) * σz(i + 1, x) for i in eachindex(x)[1:end-1]))

    H = localOperator(moves, offdiagElements, Hxx, Hilbert)
    # Same moves as H, weight = the bare guiding-function ratio (no extra phase factor): this is
    # the q=0 structure factor, i.e. Σ_i σx_i.
    Observable = GFMC.offdiagonalObservable(moves, (idx, ψratio, x) -> ψratio, Hilbert)

    # Exact diagonalization on the 4-state, 2-site Hilbert space, built directly from H's/Observable's
    # own move and matrix-element definitions (rather than a hand-derived matrix) to avoid a
    # transcription mismatch with what the simulation actually samples.
    basis = [BosonConfig(Bool[false,false]), BosonConfig(Bool[false,true]), BosonConfig(Bool[true,false]), BosonConfig(Bool[true,true])]
    idx_of(x) = findfirst(y -> y == x, basis)

    Hmat = zeros(4,4)
    Omat = zeros(4,4)
    for (n,x) in enumerate(basis)
        Hmat[n,n] = Hxx(x)
        for i in 1:NSites
            y = copy(x)
            GFMC.apply!(y, GFMC.get_move(H, i))
            Hmat[n, idx_of(y)] += offdiagElements[i]

            y2 = copy(x)
            GFMC.apply!(y2, GFMC.get_move(Observable, i))
            Omat[n, idx_of(y2)] += GFMC.observable_weight(Observable, i, 1.0, x)
        end
    end

    evals, evecs = eigen(Symmetric(Hmat))
    ψ0 = evecs[:,1]
    O_exact = ψ0' * Omat * ψ0

    config = BosonConfig(Hilbert)
    rand!(RNG, config)
    logψ = GFMC.EqualWeightSuperposition()
    CT = ContinuousTimePropagator(0.1)

    prob = GFMCProblem(config, NWalkers, CT; logψ, H, Hilbert)

    outfile = tempname()
    BObs = GFMC.BasicObserver(outfile, NSteps, NWalkers)
    BasicAccumulatorFile = GFMC.BasicAccumulator(outfile, m_proj_Basic, NWalkers)
    FWAcc = GFMC.ForwardWalkingAccumulator(outfile, Observable, BasicAccumulatorFile, config, logψ, H, Hilbert, CT, mProj, cadence, NWalkers; rng = StableRNG(4321))

    Observer = GFMC.CombinedObserver((BObs, BasicAccumulatorFile, FWAcc))

    runGFMC!(prob, Observer, NSteps; rng = RNG)

    estimate = GFMC.get_observable_from_accumulator(FWAcc)[1]

    @testset "Forward walking convergence" begin
        @test all(isfinite, estimate)
        # p=mProj (real forward continuation) should be at least as close to the exact ground-state
        # expectation value as p=0 (seed weight only, the biased mixed estimator).
        @test abs(estimate[end] - O_exact) <= abs(estimate[1] - O_exact) + 0.2
    end
end

@testitem "LazyObservableAccumulator with strided m_values" begin
    # The estimate at a given projection order must not depend on which other orders are requested.
    include("utils.jl")
    NSites, NWalkers, m_proj = 4, 10, 16
    (; Hilbert, H) = getMinimalExample(NSites, 1.0, 1.0)
    config = BosonConfig(Hilbert)
    prob = GFMCProblem(config, NWalkers, ContinuousTimePropagator(0.1, -5.0); logψ = GFMC.EqualWeightSuperposition(), H, Hilbert)
    BAcc = GFMC.BasicAccumulator(nothing, m_proj, NWalkers)
    Occ = OccupationNumber(NSites)
    m_lists = (0:m_proj-1, 1:m_proj-1, 0:2:m_proj-1, 0:5:m_proj-1, [m_proj - 1], [9, 3, 7])
    Accs = [LazyObservableAccumulator(config, Occ, BAcc, ms, NWalkers, 1) for ms in m_lists]
    BufferedAcc = ObservableAccumulator(Occ, BAcc, m_proj, NWalkers, 1)
    runGFMC!(prob, CombinedObserver((BAcc, BufferedAcc, Accs...)), 300; rng = StableRNG(7), logger = nothing)
    get_result(Acc) = only(GFMC.get_obs_from_accumulator_bunching(Acc, 1))
    reference = get_result(BufferedAcc)
    @testset "m_values = $ms" for (ms, Acc) in zip(m_lists, Accs)
        @test get_result(Acc) ≈ reference[:, ms .+ 1] atol = 1e-10
    end
end

@testitem "Diagonal accumulators: right-hand side projection" begin
    include("utils.jl")
    using GreenFunctionMonteCarlo.Statistics: mean

    NSites = 4
    NSteps = 400
    NWalkers = 5
    m_proj = 12
    (; Hilbert, H) = getMinimalExample(NSites, 1.0, 1.0)
    config = BosonConfig(Hilbert)
    prob = GFMCProblem(config, NWalkers, ContinuousTimePropagator(0.1, -5.0); logψ = GFMC.EqualWeightSuperposition(), H, Hilbert)

    outfile = tempname()
    BObs = GFMC.BasicObserver(nothing, NSteps, NWalkers)
    CObs = GFMC.ConfigurationObserver(nothing, config, NSteps, NWalkers)
    BAcc = GFMC.BasicAccumulator(nothing, m_proj, NWalkers)
    Occ = OccupationNumber(NSites)
    strided = 0:3:m_proj-1

    m_rhs_list = (nothing, 0, 4)
    Accs = [ObservableAccumulator(Occ, BAcc, m_proj, NWalkers, 1; m_rhs) for m_rhs in m_rhs_list]
    LazyAccs = [LazyObservableAccumulator(config, Occ, BAcc, strided, NWalkers, 1; m_rhs) for m_rhs in m_rhs_list]
    FileAcc = LazyObservableAccumulator(outfile, config, Occ, BAcc, strided, NWalkers, 1; m_rhs = 4)

    runGFMC!(prob, CombinedObserver((BObs, CObs, BAcc, Accs..., LazyAccs..., FileAcc)), NSteps; rng = StableRNG(12), logger = nothing)

    get_result(Acc) = only(GFMC.get_obs_from_accumulator_bunching(Acc, 1))
    results = get_result.(Accs)
    for (m_rhs, res, LazyAcc) in zip(m_rhs_list, results, LazyAccs)
        @testset "m_rhs = $m_rhs" begin
            Gnps = GFMC.precomputeNormalizedAccWeight(BObs.TotalWeights, 2m_proj)
            reference = stack(getObs_diagonal(Gnps, CObs.SaveConfigs, BObs.reconfigurationTable, Occ, 1:m_proj; m_rhs))
            @test res ≈ reference atol = 1e-10
            @test get_result(LazyAcc) ≈ reference[:, strided .+ 1] atol = 1e-10
        end
    end
    # the right-hand side must have an effect, and agree where the windows coincide
    @test !isapprox(results[1], results[2]; rtol = 1e-6)
    @test results[1][:, 1] ≈ results[2][:, 1] # m = 0
    @test results[1][:, 5] ≈ results[3][:, 5] # m = 4

    @test GFMC.HDF5.h5read(outfile, "OccupationNumber_m_rhs_values") == fill(4, length(strided))

    @testset "invalid projection lengths" begin
        @test_throws ArgumentError ObservableAccumulator(Occ, BAcc, m_proj, NWalkers, 1; m_rhs = -1)
        @test_throws ArgumentError ObservableAccumulator(Occ, BAcc, m_proj, NWalkers, 1; m_rhs = m_proj + 1)
        @test_throws ArgumentError LazyObservableAccumulator(config, Occ, BAcc, strided, NWalkers, 1; m_rhs = 2m_proj)
        @test_throws AssertionError ObservableAccumulator(Occ, BAcc, m_proj + 1, NWalkers, 1; m_rhs = 0)
    end
end

@testitem "Forward Walking right-hand side projection" begin
    include("utils.jl")
    using GreenFunctionMonteCarlo.LinearAlgebra
    using GreenFunctionMonteCarlo.Statistics

    NSites = 6
    (; Hilbert, H) = getMinimalExample(NSites, 1.0, 1.0)
    moves = collect(eachcol(Bool.(I(NSites))))
    Observable = GFMC.offdiagonalObservable(moves, (idx, ψratio, x) -> ψratio, Hilbert) # Σᵢ σxᵢ
    logψ = GFMC.EqualWeightSuperposition()
    config = BosonConfig(Hilbert)

    basis = [BosonConfig(Bool.(digits(k, base = 2, pad = NSites))) for k in 0:2^NSites-1]
    X = [count(x .!= y) == 1 ? 1.0 : 0.0 for x in basis, y in basis]
    ψ0 = eigen(Symmetric(Diagonal(GFMC.get_diagonal(H).(basis)) - X)).vectors[:, 1]
    X_exact = ψ0' * X * ψ0

    NWalkers = 4
    mProj = 10
    cadence = 3
    prob = GFMCProblem(config, NWalkers, ContinuousTimePropagator(0.1); logψ, H, Hilbert, parallelization = GFMC.SingleThreaded()) # reproducible for any number of threads
    mean_w, w_avg = GFMC.estimate_weights_continuousTime!(prob; Nepochs = 5, Nsamples = 500, logger = nothing, rng = StableRNG(1))
    CT = ContinuousTimePropagator(0.1, w_avg)

    makeFW(BAcc, seed; kwargs...) = GFMC.ForwardWalkingAccumulator(Observable, BAcc, config, logψ, H, Hilbert, CT, mProj, cadence, NWalkers; rng = StableRNG(seed), kwargs...)

    @testset "default and invalid values" begin
        BAcc = GFMC.BasicAccumulator(nothing, mProj + 1, NWalkers)
        @test makeFW(BAcc, 1).m_rhs_values == 0:mProj
        @test makeFW(BAcc, 1; m_rhs = 3).m_rhs_values == fill(3, mProj + 1)
        @test_throws ArgumentError makeFW(BAcc, 1; m_rhs = -1)
        @test_throws ArgumentError makeFW(BAcc, 1; m_rhs = 2(mProj + 1))
    end

    # Records Σ_α seed_weights[origin[α]] / Nsub * cum_weight of each active slot, i.e. the numerator without
    # the right-hand side weight. Must run after the ForwardWalkingAccumulator `FW`, whose cadence must not
    # divide mProj (otherwise, finished slots are immediately reused).
    struct SlotRecorder{T} <: GFMC.AbstractObserver
        FW::T
        data::Dict{Tuple{Int,Int},Vector{Float64}}  # (n_seed, p) => value for each move
    end
    function GFMC.saveObservables_before!(R::SlotRecorder, n, args...)
        for slot in R.FW.slots
            group = slot isa AbstractVector ? slot : [slot]
            s = first(group)
            s.n_seed > 0 && s.n_seed + s.step == n || continue
            R.data[(s.n_seed, s.step)] = [mean(g.seed_weights[g.origin]) * g.cum_weight for g in group]
        end
    end
    GFMC.saveObservables_after!(::SlotRecorder, args...) = nothing

    @testset "numerator and denominator are weighted with both sides, order = $order" for order in (mProj + 1, 6)
        # order = 6: smallest BasicAccumulator that allows for mProj = 10
        NSteps = 60
        BObs = GFMC.BasicObserver(nothing, NSteps, NWalkers)
        BAcc = GFMC.BasicAccumulator(nothing, order, NWalkers; weight_normalization = mean_w)
        FWs = (makeFW(BAcc, 1), makeFW(BAcc, 2; m_rhs = 0), makeFW(BAcc, 3; m_rhs = 5), makeFW(BAcc, 4; m_rhs = 5, resolve_moves = true))
        Recorders = map(FW -> SlotRecorder(FW, Dict{Tuple{Int,Int},Vector{Float64}}()), FWs)
        runGFMC!(prob, CombinedObserver((BObs, BAcc, FWs..., Recorders...)), NSteps; Propagator = CT, rng = StableRNG(2), logger = nothing)
        w = BObs.TotalWeights ./ mean_w
        for (FW, R) in zip(FWs, Recorders), p in 0:mProj
            m_rhs = FW.m_rhs_values[p+1]
            seeds = [s for s in cadence:cadence:NSteps if s > m_rhs && s + p <= NSteps]
            @test FW.Denom[p+1, 1] ≈ sum(prod(w[s-m_rhs+1:s+p]) for s in seeds)
            Num = ndims(FW.Num) == 3 ? FW.Num[:, p+1, 1] : FW.Num[p+1, 1:1]
            @test Num ≈ sum(prod(w[s-m_rhs+1:s]) * R.data[(s, p)] for s in seeds)
        end
    end

    @testset "removes population control bias" begin
        # With few walkers, forward walking alone converges to a biased value.
        NSteps = 200_000
        num_bins = 30
        BAcc = GFMC.BasicAccumulator(nothing, 16, NWalkers; weight_normalization = mean_w, num_bins, bin_elements = cld(NSteps, num_bins))
        FWdefault = makeFW(BAcc, 5)
        FWfixed = makeFW(BAcc, 6; m_rhs = 10, resolve_moves = true)
        FWnone = makeFW(BAcc, 7; m_rhs = 0)
        runGFMC!(prob, CombinedObserver((BAcc, FWdefault, FWfixed, FWnone)), NSteps; Propagator = CT, rng = StableRNG(3), logger = nothing)
        estimate(FW) = GFMC.get_observable_from_accumulator(FW, 1:num_bins)
        err_default = abs(estimate(FWdefault)[end] / X_exact - 1)
        err_fixed = abs(sum(estimate(FWfixed)[:, end]) / X_exact - 1)
        err_none = abs(estimate(FWnone)[end] / X_exact - 1)
        @test err_default < err_none / 2
        @test err_fixed < err_none / 2
    end
end

@testitem "Forward Walking resolve_moves skips forbidden moves" begin
    # resolve_moves applies every move to its own copy of each walker. A move that is forbidden in the
    # walker's configuration (zero weight) must not be applied: with a hard-core constraint it used to
    # throw InexactError (Bool(2)).
    include("utils.jl")
    Hilbert = BosonHilbertSpace(2, HardCoreConstraint())
    logψ = GFMC.EqualWeightSuperposition()
    H = localOperator([Bool[1, 0], Bool[0, 1]], [-1.0, -1.0], ZeroDiagOperator(), Hilbert)
    moves = [Int8[1, -1], Int8[-1, 1]]
    valid(x, m) = all(i -> 0 <= x[i] + m[i] <= 1, eachindex(m))
    Observable = GFMC.offdiagonalObservable(moves, (idx, ψratio, x) -> valid(x, moves[idx]) ? ψratio : 0.0, Hilbert)
    config = BosonConfig(Hilbert)
    config .= Bool[0, 1]
    Walkers = GFMC.allocate_walkerEnsemble(config, logψ, 2, H)
    foreach(α -> GFMC.getConfig(Walkers, α) .= config, 1:2)
    GFMC.getWalkerWeights(Walkers) .= 1
    group = GFMC.allocate_forward_walking_group(config, logψ, 2, H, 2)
    GFMC.seed_from_main_population!(group, Walkers, Observable, logψ, Hilbert, 1)
    @test group[1].seed_weights == [1.0, 1.0]
    @test all(α -> GFMC.getConfig(group[1].Walkers, α) == Bool[1, 0], 1:2)
    @test group[2].seed_weights == [0.0, 0.0]
    @test all(α -> GFMC.getConfig(group[2].Walkers, α) == Bool[0, 1], 1:2)
end

@testitem "Forward Walking multithreaded joint advance vs ED" begin
    # Several ForwardWalkingAccumulators in one CombinedObserver are advanced in one joint parallel
    # pass (advance_forward_walking!). Checks that (i) every active slot is advanced exactly once per
    # step, and (ii) the multithreaded estimates agree with exact diagonalization, for both the summed
    # (resolve_moves=false) and the per-move (resolve_moves=true) observable.
    include("utils.jl")
    using GreenFunctionMonteCarlo.LinearAlgebra
    using GreenFunctionMonteCarlo.Statistics

    NSites = 6
    (; Hilbert, H) = getMinimalExample(NSites, 1.0, 1.0)
    Observable = GFMC.offdiagonalObservable(collect(eachcol(Bool.(I(NSites)))), (idx, ψratio, x) -> ψratio, Hilbert)

    basis = [BosonConfig(Bool.(digits(k, base = 2, pad = NSites))) for k in 0:2^NSites-1]
    idx_of(x) = findfirst(==(x), basis)
    Hmat = zeros(length(basis), length(basis))
    Xmat = zeros(length(basis), length(basis))  # σx on site 1
    for (n, x) in enumerate(basis)
        Hmat[n, n] = GFMC.get_diagonal(H)(x)
        for i in 1:NSites
            y = copy(x)
            GFMC.apply!(y, GFMC.get_move(H, i))
            Hmat[n, idx_of(y)] += -1.0
            i == 1 && (Xmat[n, idx_of(y)] += 1.0)
        end
    end
    ψ0 = eigen(Symmetric(Hmat)).vectors[:, 1]
    X_exact = ψ0' * Xmat * ψ0  # translation invariant (periodic Hxx_TFI): same on every site

    NWalkers = 200
    NSteps = 6000
    mProj = 12
    cadence = 3
    num_bins = 30
    par = GFMC.BatchMultiThreaded(2 * Threads.nthreads())
    logψ = GFMC.EqualWeightSuperposition()
    config = BosonConfig(Hilbert)
    rand!(StableRNG(5), config)
    prob = GFMCProblem(config, NWalkers, ContinuousTimePropagator(0.1); logψ, H, Hilbert, parallelization = par)
    mean_w, w_avg = GFMC.estimate_weights_continuousTime!(prob; Nepochs = 5, Nsamples = 200, logger = nothing, rng = StableRNG(4))
    CT = ContinuousTimePropagator(0.1, w_avg)
    runGFMC!(prob, NoObserver(), 300; Propagator = CT, logger = NoLogger(), rng = StableRNG(6))

    BAcc = GFMC.BasicAccumulator(nothing, 10, NWalkers; weight_normalization = mean_w, num_bins, bin_elements = cld(NSteps, num_bins))
    FWsum = GFMC.ForwardWalkingAccumulator(Observable, BAcc, config, logψ, H, Hilbert, CT, mProj, cadence, NWalkers; parallelization = par, rng = StableRNG(7), num_bins)
    FWmoves = GFMC.ForwardWalkingAccumulator(Observable, BAcc, config, logψ, H, Hilbert, CT, mProj, cadence, NWalkers; parallelization = par, rng = StableRNG(8), num_bins, resolve_moves = true)
    FWsum2 = GFMC.ForwardWalkingAccumulator(Observable, BAcc, config, logψ, H, Hilbert, CT, mProj, 2, NWalkers; parallelization = par, rng = StableRNG(9), num_bins)
    Observer = CombinedObserver((BAcc, FWsum, FWmoves, FWsum2))

    @testset "each slot advances once per step" begin
        runGFMC!(prob, Observer, 1:10; Propagator = CT, logger = NoLogger(), rng = StableRNG(10))
        n = 10
        for FW in (FWsum, FWmoves, FWsum2), slot in GFMC._flat_slots(FW.slots)
            slot.active || continue
            @test slot.step == n - slot.n_seed
            @test !slot.advanced
        end
    end

    runGFMC!(prob, Observer, 11:NSteps; Propagator = CT, logger = NoLogger(), rng = StableRNG(11))

    @testset "multithreaded FW matches ED" begin
        # The result is not reproducible despite the seeds, since walkers are assigned to threads
        # dynamically. The tolerances are thus at least 5 standard deviations (~0.7%) away from the expected
        # result, which deviates by ~0.5% due to the finite mProj. The mixed estimator (p = 0) is off by 27%.
        est_sum = mean(GFMC.get_observable_from_accumulator_bunching(FWsum, 1))
        est_sum2 = mean(GFMC.get_observable_from_accumulator_bunching(FWsum2, 1))
        est_moves = mean(GFMC.get_observable_from_accumulator_bunching(FWmoves, 1))
        @test isapprox(est_sum[end] / NSites, X_exact; rtol = 0.05)
        @test isapprox(est_sum2[end] / NSites, X_exact; rtol = 0.05)
        @test all(isapprox.(est_moves[:, end], X_exact; rtol = 0.05))
    end
end

@testitem "MinimalReconfiguration records true walker ancestry" begin
    # Regression test for a bug where minimizeReconfiguration! computed the correct walker
    # ensemble (statistically) but left reconfigurationList (saved verbatim into
    # reconfigurationTable) out of sync with the copies actually performed by _replace_walkers!,
    # silently biasing every diagonal-observable backward-population trace (getPopulationMatrix!)
    # while leaving getEnergies (which never touches reconfigurationTable) unaffected.
    include("utils.jl")

    NWalkers = 20
    # getExampleHardcore uses ZeroDiagOperator() -- with EqualWeightSuperposition, every walker's
    # branching weight update is then identical regardless of its configuration, so
    # MinimalReconfiguration is (correctly) a documented no-op and this test would never exercise
    # any actual copies. getMinimalExample (a real TFI diagonal energy) gives genuine per-walker
    # weight spread instead.
    (;Hilbert,H) = getMinimalExample(6, 1.0, 1.0)

    config = BosonConfig(Hilbert)
    rand!(StableRNG(22), config)
    logψ = GFMC.EqualWeightSuperposition()
    CT = ContinuousTimePropagator(0.3)
    prob = GFMCProblem(config, NWalkers, CT; logψ, H, Hilbert, parallelization = GFMC.SingleThreaded())

    # Propagate a few real steps (no reconfiguration yet) so walker weights become genuinely
    # unequal -- MinimalReconfiguration is a documented no-op for identical weights, which
    # wouldn't exercise the copy/ancestry-recording logic this test targets at all.
    RNGs = [StableRNG(33)]
    for _ in 1:3
        GFMC.propagateWalkers!(prob.Walkers, H, logψ, Hilbert, CT, GFMC.SingleThreaded(), RNGs)
    end

    pre_configs = [copy(GFMC.getConfig(prob.Walkers, α)) for α in 1:NWalkers]

    reconfiguration = GFMC.MinimalReconfiguration(NWalkers)
    GFMC.reconfigurateWalkers!(prob.Walkers, reconfiguration, GFMC.SingleThreaded(), RNGs)
    # Sanity check that this scenario actually exercises real branching/death -- otherwise the
    # test below would trivially pass without ever touching the bug it's meant to catch.
    @test !isempty(reconfiguration.dead_walkers)

    list = GFMC.get_reconfigurationList(reconfiguration)
    @testset "reconfigurationList matches actual copies" begin
        for α in 1:NWalkers
            @test GFMC.getConfig(prob.Walkers, α) == pre_configs[list[α]]
        end
    end
end

@testitem "TFI L=3 open BC with Jastrow vs exact diagonalization" begin
    include("utils.jl")
    using GreenFunctionMonteCarlo.LinearAlgebra
    using GreenFunctionMonteCarlo.SparseArrays

    L = 3
    h, J = 0.4, 1.0

    Hilbert = BosonHilbertSpace(L, HardCoreConstraint())
    moves = [Bool[0 for _ in 1:L] for _ in 1:L]
    offdiagElements = zeros(Float64, L)
    for i in eachindex(moves)
        moves[i][i] = true
        offdiagElements[i] = -h
    end
    Hxx(conf) = -J * sum(σz(i, conf) * σz(i + 1, conf) for i in eachindex(conf)[1:end-1])
    H = localOperator(moves, offdiagElements, DiagOperator(Hxx), Hilbert)

    # Exact diagonalization reference (open BC; L=3 -> 2^3=8 states, trivial dense construction).
    # Convention: site 1 is the leftmost/most-significant tensor factor -- this only needs to be
    # self-consistent between the Hamiltonian and the Sz_i operators below, not matched to any
    # external convention.
    id = sparse(1.0I, 2, 2)
    σxmat = sparse([0.0 1.0; 1.0 0.0])
    σzmat = sparse([1.0 0.0; 0.0 -1.0])
    siteop(op, i) = foldl(kron, [k == i ? op : id for k in 1:L])
    Sz = [siteop(σzmat, i) for i in 1:L]
    Hmat = -J * sum(Sz[i] * Sz[i+1] for i in 1:(L-1)) - h * sum(siteop(σxmat, i) for i in 1:L)
    evals, evecs = eigen(Symmetric(Matrix(Hmat)))
    E0_exact = evals[1]
    ψ0 = evecs[:, 1]
    SzSz_exact = [ψ0' * (Sz[i] * Sz[j]) * ψ0 for i in 1:L, j in 1:L]

    # Decent (non-trivial) nearest-neighbor Jastrow guiding function on the hardcore-boson
    # representation -- EqualWeightSuperposition converges too slowly for a tight test.
    vij_jastrow = zeros(Float32, L, L)
    for i in 1:(L-1)
        vij_jastrow[i, i+1] = vij_jastrow[i+1, i] = 0.5f0
    end
    logψ = Jastrow(zeros(Float32, L), vij_jastrow)

    startConfig = BosonConfig(Hilbert)
    NWalkers = 300
    NSteps = 3000
    mProj = 30
    propagator = ContinuousTimePropagator(0.1)

    problem = GFMCProblem(startConfig, NWalkers, propagator; logψ, H, Hilbert)
    runGFMC!(problem, NoObserver(), 400; rng = StableRNG(101))
    ConfObs = ConfigObserver(startConfig, NSteps, NWalkers)
    runGFMC!(problem, ConfObs, NSteps; rng = StableRNG(202))

    E_gfmc = getEnergies(ConfObs, mProj)[end]
    @test isapprox(E_gfmc, E0_exact; atol = 0.1)

    SpinCorr = SpinCorrelations(L)
    SzSz_res = getObs_diagonal(ConfObs, SpinCorr, 1:mProj)
    SzSz_mat = get_matrix_from_tri(SzSz_res[end], SpinCorr.i_inds, SpinCorr.j_inds)
    @test all(isapprox.(SzSz_mat, SzSz_exact; atol = 0.05))
end

include("Jastrow_tests.jl")
include("ClusterCPS_tests.jl")
include("parTemp_test.jl")
@run_package_tests verbose=true

