# Advanced Usage
## Accumulators
For long- running simulations with many walkers, the amount of data generated can be substantial. The `ConfigSaver`, introduced in [Transverse Field Ising Model Example](Example_transverseFieldIsing.md), must store the configurations of *each* walker at *each* observation step, which can lead to high memory consumption. Typically, one is ultimately interested in the expectation values of a handful of observables, which may also be obtained by accumulating data on-the-fly during the simulation.
GreenFunctionMonteCarlo.jl provides a [`BasicAccumulator`](@ref) which stores the energy and some additional data required for other accumulators, as well as a [`LazyObservableAccumulator`](@ref) and an [`ObservableAccumulator`](@ref) which can be used to accumulate arbitrary observables defined as subtypes of `AbstractObservable`.

In summary, the advantages of accumulators are:
- **Reduced Storage Usage**
The drawbacks are:
- **Limited Post-Processing Flexibility**: The observables cannot be obtained from post-processing. The maximum projection time needs to be defined before the simulation.
- **Possible Numerical Instabilities**: Accumulating data on-the-fly can introduce numerical instabilities, especially when the estimated average weight of the walkers is not accurate (in which case at each step, some very large and very small numbers are added to numerator and denominator). It is advisable to initialize the `ContinuousTimePropagator` with a reasonable estimate of the ground state energy to mitigate this issue. Below, it is shown how to do that. Another strategy is to use more than one bin for the accumulation, so that not too many numbers are added up to the same storage.

### Example run
A full worked example — estimating the average walker weight, setting up a `BasicAccumulator` together with `LazyObservableAccumulator`s for [`OccupationNumber`](@ref) and [`SpinCorrelations`](@ref), and running the simulation — is shown in the ["Efficient observable accumulation for large runs"](Example_transverseFieldIsing.md#Efficient-observable-accumulation-for-large-runs) section of the tutorial. The `BasicAccumulator` stores running sums of the numerator and the denominator for the energy, and also provides internal buffers used by `LazyObservableAccumulator`s and by the reconfiguration process; several observables are combined via a `CombinedObserver`, which updates each of them at every observation step.

In the tutorial's example, `outfile = "observables.h5"`, `m_proj = mProj`, and `NSteps_total = 2000`.

### Example evaluation
After the simulation, the accumulated data can be accessed from the HDF5 file. We still need to do some post-processing, such as averaging over the bins. This is not done automatically in the previous step, because the binning may also be used to estimate error bars, provided that the simulation is long enough to decorrelate the bins.

[`get_energy_from_accumulator_bunching`](@ref) and [`get_obs_from_accumulator_bunching`](@ref) can read directly from an HDF5 file, given its path and (for observables) the name they were stored under — this generalizes to any observable stored via `LazyObservableAccumulator`/`ObservableAccumulator`, since they all share the `Obs_Name_numerator`/`Obs_Name_denominator`/`Obs_Name_m_values` naming convention. `SpinCorrelations` additionally needs its upper-triangular buffer expanded back into a full matrix, for which we reuse [`get_matrix_from_tri`](@ref).
```julia
# Note: If the accumulators themselves are still in memory, we can of course also use them instead.
getSSCorr(v::AbstractVector) = get_matrix_from_tri(v) # expand one upper-triangular buffer into a full Nsites × Nsites matrix
getSSCorr(M::AbstractMatrix) = stack(getSSCorr.(eachcol(M))) # ...for every projection step (one column each)

function read_obs(file, key, bunching)
    obs = GFMC.get_obs_from_accumulator_bunching(file, key, bunching)
    m_values = h5read(file, "$(key)_m_values")
    return obs, m_values
end

function readObs(file, bunching)
    Energy = GFMC.get_energy_from_accumulator_bunching(file, bunching)

    OccupationNumbers, mvalues_occ = read_obs(file, "OccupationNumber", bunching)
    SpinCorrs, mvalues_corr = read_obs(file, "SpinCorrelations", bunching)
    SSCorr = getSSCorr.(SpinCorrs) # one full correlation matrix per m-value, per bin

    dtau = h5read(file, "params/dtau") # any other parameter saved via `save_params_dict` (see below) can be read back the same way

    return (;Energy, dtau, mvalues_occ, OccupationNumbers, mvalues_corr, SSCorr)
end
```
If we call the function with `bunching = 8`, the following will happen:
- Numerators and denominators will be normalized to avoid numerical instabilities when adding up many numbers.
- Numerators and denominators of each 8 bins will be added up.
- We will divide the summed numerators by the summed denominators to obtain the final expectation values.
- Since there were `num_bins = 32` bins in total, we will obtain 4 data points for each observable, which can be used to estimate error bars.

!!! warning
    To estimate error bars, you must ensure that the bins are sufficiently decorrelated. This typically requires long simulations.

## Projection on both sides of an observable
For observables which do not commute with the Hamiltonian, the ground state has to be projected out on *both* sides of the operator. The two sides play different roles:
- **Left-hand side**, `m` steps *after* the measurement (forward walking): projects the guiding function onto the ground state. This is required for any number of walkers.
- **Right-hand side**, `m_rhs` steps *before* the measurement: removes the population control bias, which is present because of the finite number of walkers and decreases as ``1/N_\mathrm{walkers}``.

By default, both sides use the same number of steps, `m_rhs = m`. This is a safe choice, since the bias vanishes on both sides as `m` is increased. However, the estimator is reweighted with a product of `m + m_rhs` average walker weights, and the fluctuations of this product increase the statistical error. The right-hand side can be fixed independently with the keyword `m_rhs`, which is accepted by [`LazyObservableAccumulator`](@ref), [`ObservableAccumulator`](@ref), [`ForwardWalkingAccumulator`](@ref) and [`getObs_diagonal`](@ref):
```julia
OccNumAcc = LazyObservableAccumulator(outfile, startConfig, OccNum, BasicAcc, projection_values, NWalkers, 1; m_rhs = 10)
```
A rough estimate for when this is worthwhile can be obtained from the energy. Let ``\delta E`` be the difference between the *total* energy at projection order zero and its converged value, i.e. the population control bias of the energy. The right-hand side projection over an imaginary time ``\tau_\mathrm{rhs}`` then increases the statistical error by a factor of up to roughly ``e^{\delta E \, \tau_\mathrm{rhs}}``:
- If ``\delta E \, \tau_\mathrm{rhs} \ll 1`` (many walkers, good guiding function), there is little to gain and the default is fine.
- Otherwise, choose the smallest `m_rhs` for which the energy is converged as a function of the projection order, and then check the convergence of the observable in `m`.

!!! warning
    `m_rhs = 0` leaves the population control bias uncorrected. This bias does not vanish as `m` is increased, so the observable may appear converged to a wrong value.

The values used are stored in the output file as `Obs_Name_m_rhs_values` (`Obs_Name_ForwardWalking_m_rhs_values` for a `ForwardWalkingAccumulator`). For diagonal observables, the total projection length `m + m_rhs` is limited to `2m_proj - 1`, where `m_proj` is the projection order of the `BasicAccumulator`. For a `ForwardWalkingAccumulator`, this limit applies to each side separately.

## Saving simulation parameters
To store parameters of the simulation, such as model parameters, number of walkers, time step, etc., GreenFunctionMonteCarlo.jl provides a function `save_params_dict`, which saves a dictionary of key-value pairs to an HDF5 file. This can be useful for keeping track of the simulation settings alongside the results.
Nested dicts are also supported and will be stored as HDF5 groups.
```@example julia
using GreenFunctionMonteCarlo
using GreenFunctionMonteCarlo.HDF5
params = Dict(
    "mProj" => 5,
    "misc" => Dict(:a => 1, :b => 2.0, :c => "test"), 
    "NSteps_total" => 55,
    "mean_TotalWeights" => 55.,
    "configs" => zeros(Int8,3,2),
)
outfile = tempname()
save_params_dict(outfile, Dict("params" => params), mode="w")
h5open(outfile, "r") do f
    println(read(f))
end
```

## Buffered ObservableAccumulator
If the observables are costly to compute, it can be advisable to use the [`ObservableAccumulator`](@ref) instead of [`LazyObservableAccumulator`](@ref).
- **Increased memory usage**: To avoid costly recomputation of expensive obersvables for the same configurations, accumulators use buffers to store the observables for the last couple of iterations to do the projection. The memory size required is given by `NObs* NWalkers * N_projection_steps*size(data_type)`. It can be advisable to use a more efficient `data_type` for the buffer, such as `Float32`. For example, accumulating the local magnetization for *N_sites*, the memory usage will be
```@example julia
N_sites = 500
N_obs = N_sites
NWalkers = 5000
m_proj = 150
Base.format_bytes(Base.summarysize(zeros(Float32, N_obs))* NWalkers * m_proj)
```

## Parallelization
`GFMCProblem` accepts a `parallelization` keyword argument controlling how walkers are distributed across threads, defaulting to `MultiThreaded` (which uses `Threads.@spawn` over chunks of walkers). Two other schemes are available:
- `SingleThreaded`: no parallelization, mainly useful for debugging.
- [`BatchMultiThreaded`](@ref): uses [Polyester.jl](https://github.com/JuliaSIMD/Polyester.jl) for static, low-overhead task scheduling instead of `Threads.@spawn`. It generally performs better than `MultiThreaded` when many CPU cores are available, and is used throughout the tutorial's accumulator example.

```julia
parallelization = BatchMultiThreaded(Threads.nthreads()) # nTasks should be a small multiple of Threads.nthreads()
problem = GFMCProblem(startConfig, NWalkers, ContinuousTimePropagator(dtau); logψ, H, Hilbert, parallelization)
```

The parallelization scheme can also be overridden per call, e.g. `runGFMC!(problem, Observer, NSteps; parallelization = BatchMultiThreaded(Threads.nthreads()))`.

## Cluster correlator product states
[`ClusterCPS`](@ref) is a guiding function built from correlators on clusters of sites (also called entangled-plaquette states). Each cluster ``c = (s_{c,1}, \dots, s_{c,L_c})`` carries a table ``T_{t(c)}`` that assigns a value to every local configuration of the cluster:
```math
\log\psi(x) = \sum_c T_{t(c)}\big[I_c(x)\big], \qquad I_c(x) = \sum_{k=1}^{L_c} \big(x_{s_{c,k}} - n_\mathrm{min}\big)\, d^{\,k-1}.
```
Here ``d`` is the number of local states (`local_dim`, 2 for hard-core bosons) and ``n_\mathrm{min}`` the smallest occupation (`min_occupation`). A table for a cluster of ``L`` sites therefore has ``d^L`` entries, and entry `I + 1` belongs to the pattern whose base-``d`` digits, least significant first, are the occupations of the cluster's sites in the order they were listed.

Unlike a [`Jastrow`](@ref) factor, a CPS captures correlations of arbitrary order within each cluster, e.g. the ring-exchange structure of a plaquette. Pair and single-site clusters reproduce a Jastrow factor exactly.

### Building a CPS
Clusters can have any size, can overlap, and do not need to cover all sites. Every cluster refers to one table, and clusters may share a table:
```julia
using GreenFunctionMonteCarlo
L = 12
Hilbert = BosonHilbertSpace(L, HardCoreConstraint())

# all plaquettes of 4 consecutive sites share one table (translation invariance)
plaquettes = [[mod1(i + k, L) for k in 0:3] for i in 1:L]
logψ = ClusterCPS(plaquettes, zeros(2^4))

# clusters of different sizes, each size with its own table: bonds use table 1, triangles table 2
bonds = [[i, mod1(i + 1, L)] for i in 1:L]
triangles = [[i, mod1(i + 1, L), mod1(i + 2, L)] for i in 1:L]
logψ = ClusterCPS([bonds; triangles], [zeros(2^2), zeros(2^3)], [fill(1, L); fill(2, L)])

# soft-core bosons with occupations 0, 1, 2
logψ = ClusterCPS(bonds, zeros(3^2); local_dim = 3)
```
`clusters` may also be a matrix whose columns are the clusters.

The simplest way to fill a table from a function of the local occupations is `digits`, which uses the same digit order as the CPS:
```julia
d, Lc = 2, 4
f(n) = -0.3 * sum(n[k] * n[mod1(k + 1, Lc)] for k in 1:Lc)    # any function of the cluster's occupations n[1:Lc]
table = [f(digits(I; base = d, pad = Lc)) for I in 0:d^Lc-1]     # add min_occupation to the digits if it is nonzero
```

### Precompiling the moves of the Hamiltonian
`log_psi_diff` only visits the clusters that contain a site changed by the move. By default it finds them, and their pattern changes, from scratch at every call, which works for any move type. Passing the moves of the Hamiltonian lets the constructor precompute this for every move:
```julia
logψ = ClusterCPS(plaquettes, table; moves = H.moves)
```
For every combination of a table and a change of a cluster's local states that occurs among the moves, the constructor also tabulates the differences ``T[I'] - T[I]`` for all patterns ``I``. A precompiled move then costs one lookup per touched cluster. These difference tables are shared between all clusters and moves with the same table and the same change, so for translation-invariant clusters and moves they stay small (16 blocks of 64 entries in the example below).

On a pyrochlore ring-exchange model (768 sites, 768 hexagon clusters sharing one table, 25 clusters touched per move, 100 walkers) this made a full GFMC step 2× faster than the generic path.

Precompiled moves are found by identity (`===`), so a move that is not in the list is still handled exactly by the generic path. Supported are moves with a state-independent `move_dx` (such as `SparseMove`) and `FlipMove`s, which require `local_dim = 2` and `min_occupation = 0`.

### Parameters
[`get_params`](@ref) returns a copy of all tables concatenated into one vector, with a shared table appearing once, and [`GreenFunctionMonteCarlo.get_tables`](@ref) a copy of each table. Change the parameters with [`GreenFunctionMonteCarlo.set_params!`](@ref), which also updates the difference tables of the precompiled moves:
```julia
params = get_params(logψ)
params[1:16] .= trained_plaquette_table
GreenFunctionMonteCarlo.set_params!(logψ, params)
```
Walker buffers stay valid, since they only store the integer pattern of each cluster, which is also updated exactly after every move (no accumulation of round-off errors).

### Forbidden patterns
A table entry of `-Inf` sets ``\psi = 0`` for every configuration in which the cluster shows that pattern, so moves into such configurations get zero weight. For example, a nearest-neighbour exclusion constraint on a chain:
```julia
logψ = ClusterCPS([[i, i + 1] for i in 1:L-1], [0.0, 0.0, 0.0, -Inf])   # pattern (1,1) forbidden
```
Walkers must start in configurations with finite ``\log\psi``. `NaN` and `+Inf` entries are rejected by the constructor.

### Consistency checks
Occupations outside `min_occupation:min_occupation+local_dim-1` cannot be represented by the tables. The CPS throws an `ArgumentError` when a configuration, or the target of a move, contains such an occupation on a site that belongs to a cluster, instead of reading a wrong table entry. This happens, for example, when the Hilbert space allows more particles per site than `local_dim` covers.

## DiscretePropagator
[`ContinuousTimePropagator`](@ref) is the recommended propagator for most problems. [`DiscretePropagator`](@ref) implements the more traditional discrete-time projector `G = Λ·I - H`: at each of `nBranch` sub-steps, a walker either stays put (self-loop weight `Λ - H_xx(x)`) or moves via an off-diagonal matrix element. This requires choosing `Λ ≥ H_xx(x)` for every configuration visited, and is only efficient when a reasonably tight such `Λ` is known — i.e. when the diagonal part `H_xx` is small or zero. Otherwise, the self-loop probability dominates the sampling and `ContinuousTimePropagator` should be preferred.

```julia
propagator = DiscretePropagator(Λ, nBranch) # Λ ≥ max(Hxx(x)) over all reachable configurations x
```
