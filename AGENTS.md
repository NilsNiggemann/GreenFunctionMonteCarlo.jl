# AGENTS.md — GreenFunctionMonteCarlo.jl (GFMC)

Guide for coding agents. Facts checked against the source on 2026-11-07 (branch `fw-seed-weights`, based on `fd7887a`).

**Where to look**
- Usage of any function: `grep -rn <name> test/ docs/src/`. Tests and docs call every exported function.
- `docs/src/Example_transverseFieldIsing.md` has a full worked run, including accumulators and HDF5 output.
- `docs/src/Advanced.md` covers accumulators, reading HDF5 files, `save_params_dict`, parallelization and `DiscretePropagator`.
- Docstrings: abstract types document their interface in `src/AbstractTypes/*.jl` (**Interface** and **Interface (optional)** sections).

## The method in one screen

- **Goal:** ground-state properties from the imaginary-time projection $e^{-\tau H} \lvert \psi_G \rangle$ at large $\tau$. Here $\psi_G$ is the guiding function, `logψ` in the code.
- **Walkers** are basis configurations $x$ (spins or bosons) with weights. Walkers jump $x \to x'$ with rate $-H_{x'x} \psi_G(x')/\psi_G(x)$, computed by `get_markov_weights!`.
- While a walker stays at $x$, its weight decays as $e^{-\tau e_L(x)}$. The local energy is $e_L(x) = \sum_{x'} H_{x'x} \psi_G(x')/\psi_G(x)$.
- **Sign-free only:** $H_{xx'} \le 0$ for $x \ne x'$, and $\psi_G > 0$. The package has no fixed-node approximation.
- **`ContinuousTimePropagator(dτ)`** samples the jump times exactly, so there is **no time-step error**. `dτ` is only the time between reconfigurations. A `dτ` dependence of a result at converged $p$ means a bug.
- **Reconfiguration** (`MinimalReconfiguration`, Buonaura & Sorella, PRB 57, 11446 (1998)) resamples the fixed number $N_w$ of walkers by weight after every step. Each step's walker set taken alone is not the projected distribution.
  - Reweighting with $G_{n,p}$ (`BasicAccumulator.Gnps`), the product of the total walker weights over the last $p$ steps, restores it exactly once the projection time is long enough, for **any** $N_w$.
  - **With large enough projection there is no walker-population (population-control) bias, at any $N_w$.** $N_w$ sets only the statistical error and the cost. Never attribute a bias to "too few walkers" and never prescribe an $N_w$ scan to remove bias.
  - So every estimate is a function of the projection order $p$.
- **Energy:** the mixed estimator $\langle \psi_G \rvert H \lvert \psi \rangle / \langle \psi_G \vert \psi \rangle$ is exact for $H$, because $H$ commutes with the projector.
- **Diagonal observables:** the mixed estimate is biased toward $\psi_G$. Forward walking (FW) fixes this. A configuration from step $n-m$ is weighted by its number of descendants $m$ steps later (`PopulationMatrix`, built from `reconfigurationTable`). It then also uses $G_{n,2m+1}$.
- **Off-diagonal observables:** use `ForwardWalkingAccumulator`, which applies $O$ once and then propagates a sub-population forward.

## Limitations: check these for every result

1. **Plateau in $p$ (energy) or $m$ (FW).**
   - Small $p$ leaves the start/guide distribution unprojected (projection not converged), and guide bias for FW.
   - Large $p$ adds noise, because $G_{n,p}$ is a product of many fluctuating weights.
   - Quote the plateau value, not the last row.
2. **$N_w$ is not a bias parameter.** At converged $p$ the estimate is unbiased for any $N_w$; $N_w$ changes only the error bar, $p$ convergence rate (large $N_w$  : more accurate even at low $p$) and the cost per step. A remaining deviation means unconverged $p$, trapping (ergodicity), bad error bars or a bug, never "too few walkers". A better guide lowers the variance and the $p$ needed.
3. **Ergodicity.** The walkers explore only the sector connected by the moves of $H$, for example a sector with fixed conserved flux or winding. The start configurations pick the sector.
4. **Error bars** from bins are valid only if the bins are decorrelated. Compare several bunching sizes.
5. **Floating point.** Accumulators sum products of many weights. Always pass the outputs of `estimate_weights_continuousTime!` to `ContinuousTimePropagator(dτ, w_avg)` and to `BasicAccumulator(...; weight_normalization)`.
6. **Memory.** FW orders up to $m$ need $m$ stored steps of configurations (`LazyObservableAccumulator`) or of observable outputs (`ObservableAccumulator`, size `NObs * Nw * m_proj`).

## Layout (`src/`)

| Path | Contents |
|---|---|
| `AbstractTypes/` | All interfaces (guide, observable, operator, propagator, observer, ...). Read their docstrings first. |
| `DefaultFormalism/` | `BosonicConfig.jl` (`BosonConfig`, `BosonHilbertSpace`, `HardCoreConstraint`), `LocalOperator.jl` (`localOperator`, `SparseMove`, diagonal operators), `ManyWalkerGFMC.jl` (`GFMCProblem`, `runGFMC!`, Markov step), `ContinuousTimePropagator.jl`, `DiscretePropagator.jl` |
| `Reconfiguration/` | `MinimalReconfiguration` |
| `Variational/` | Guides: `EqualWeightSuperposition`, `Jastrow`, `NaiveFunction` |
| `Observers/` | `BasicAccumulator`, `LazyObservableAccumulator`, `ObservableAccumulator`, `CombinedObserver`, `ConfigObserver`, `estimate_weights.jl` |
| `Observables/` | `OccupationNumber`, `SpinCorrelations` (both with `average_obs_walkers`) |
| `Optional/ForwardWalking/` | Off-diagonal FW: estimator math (`ForwardWalkingAccumulator.jl`), seeding (`ForwardWalkingPopulation.jl`), default observable (`OffdiagonalObservableOperator.jl`) |
| `IO.jl`, `utils.jl` | `save_params_dict`, mmapped HDF5 arrays (`maybe_MMap_array`) |

## Standard run recipe

```julia
problem = GFMCProblem(BosonConfig(Hilbert), Nw, ContinuousTimePropagator(dτ); logψ, H, Hilbert, parallelization = BatchMultiThreaded(2Threads.nthreads()))
for (i, c) in enumerate(GFMC.getConfigs(problem)); c .= start[mod1(i, length(start))]; end   # start configs pick the sector
mean_w, w_avg = GFMC.estimate_weights_continuousTime!(problem; Nepochs = 7, Nsamples = 400, logger = nothing)
CT = ContinuousTimePropagator(dτ, w_avg)
runGFMC!(problem, NoObserver(), NSteps ÷ 5; Propagator = CT, logger = NoLogger())             # equilibrate
BAcc = BasicAccumulator(outfile, m_proj, Nw; weight_normalization = mean_w, num_bins, bin_elements = cld(NSteps, num_bins))
OAcc = LazyObservableAccumulator(outfile, BosonConfig(Hilbert), OccupationNumber(...), BAcc, m_values, Nw, Threads.nthreads())
runGFMC!(problem, CombinedObserver((BAcc, OAcc)), NSteps; Propagator = CT, logger = NoLogger())
E = get_energy_from_accumulator_bunching(outfile, bins_per_chunk)   # Vector over chunks of E/N vs p
```

- `dτ = 0.05–0.1` is a good start.
- `BatchMultiThreaded` (Polyester) beats the default `MultiThreaded` on many cores.
- Create the accumulators (mmapped datasets) **before** any other write to the same HDF5 file. Datasets created after other writes can be misaligned and fail to mmap. Then call `save_params_dict(outfile, Dict("params" => ...); mode = "cw")`.

## Accumulators

- **`BasicAccumulator(file, m_proj, Nw; weight_normalization, num_bins, bin_elements)`**
  - Gives the energy **per site**. Row `p` of `en_numerator ./ Gnp_denominator` is projection order `p - 1`.
  - All other accumulators read its buffers. Pass the **same object** to them, and list it **first** in `CombinedObserver`.
  - Steps past `num_bins * bin_elements` are folded into the last bin, with a warning.
- **`LazyObservableAccumulator(file, conf, O, BAcc, m_values, Nw, NThreads)`**
  - Stores configurations and re-evaluates `O` for every `m`, so the cost per step scales as `length(m_values) * NObs`.
  - A custom `O` needs `average_obs_walkers(O, obs_idx, walker_confs, populations)`. Without it, it errors at the first step.
  - Requires `maximum(m_values) + 1 <= m_proj`.
  - **Known bug:** see "Known bugs" below.
- **`ObservableAccumulator(file, O, BAcc, m_proj, Nw, NThreads)`**
  - Evaluates `O(out, conf)` once per configuration and buffers the outputs (memory: see Limitations 6).
  - Uses contiguous `m = 0:m_proj-1`.
  - Use it for expensive observables with few outputs.
- **Reading results**
  - Functions: `get_energy_from_accumulator_bunching(acc_or_file, n)`, `get_obs_from_accumulator_bunching(acc_or_file[, name], n)`, `get_observable_from_accumulator_bunching(FW, n)`.
  - `n` is the number of **bins per chunk** (the code calls `chunks(...; size = n)`). The docstring "number of bunches" is wrong. For `k` chunks, pass `num_bins ÷ k`.
  - HDF5 names: `en_numerator`, `Gnp_denominator`, `<Obs_Name>_numerator` (NObs × m × bin), `<Obs_Name>_denominator`, `<Obs_Name>_m_values`.

## Extending

- **Diagonal observable** `<: AbstractObservable`: define `obs(O)` (output buffer), `(O)(out, conf)` (fills and returns `out`) and `Base.copy(O)` (one copy per thread). With `LazyObservableAccumulator`, also define `average_obs_walkers`.
- **Guide** `<: AbstractGuidingFunction`: see the docstring in `AbstractTypes/AbstractGuidingFunctions.jl`.
  - Required: `logψ(x)`.
  - For speed, add a buffer: `allocate_GWF_buffer`, `compute_GWF_buffer!`, `post_move_affect!` and `setBuffer!`. Reconfiguration copies buffers with `setBuffer!`.
  - `log_psi_diff` returns `-Inf` for a forbidden move.
  - Overriding the internal `_get_markov_weights!(weights, x, H, ψ, Hilbert, Buffer)` gives the most speed, but recheck it whenever the package is updated.
  - Always test the fast $\Delta \log\psi$ against `logψ(x') - logψ(x)` on random moves.
- **Hamiltonian:** `localOperator(moves, offdiag_elements, diag_operator, Hilbert)`. All `offdiag_elements` must be ≤ 0. For moves on `Bool` configs, pass `Int8` dx to `SparseMove(inds, vals)`.
- `EqualWeightSuperposition` is 1 on **every** configuration that satisfies the constraint, including ones outside the sector you care about. An off-diagonal observable must return weight 0 for such targets itself.

## Off-diagonal forward walking (`ForwardWalkingAccumulator`)

- `FW.BasicAcc` must be the same `BasicAccumulator`, listed **before** the FW accumulators. It needs `mProj < 2 * m_proj`, and `Nsub` must equal `Nw`.
- Custom `AbstractOffdiagonalObservable`: define `n_moves(O)`, `get_observable_weights!(w, x, O, logψ, Hilbert, Buffer)` and `sample_and_apply_observable!(x, w, O, rng)`. The last one returns `(move, weight)`, or `(nothing, 0.0)` for zero weight.
  - Import them: `import GreenFunctionMonteCarlo: get_observable_weights!, sample_and_apply_observable!, n_moves`.
- **Method ambiguity:** annotate every argument more specifically than the package method.
  - `(w::AbstractVector, x::GFMC.AbstractConfig, O::MyObs, logψ::GFMC.AbstractGuidingFunction, Hilbert::GFMC.AbstractHilbertSpace, Buffer)`
  - `sample_and_apply_observable!(x::GFMC.AbstractConfig, w::AbstractVector, O::MyObs, rng::Random.AbstractRNG)`
- **Threading** (branch `fw-multithreading`, issue #28): the `parallelization` keyword (default `SingleThreaded()`) covers seeding (parallel over walkers, or over (move, walker) with `resolve_moves`) and advancing. Pass `BatchMultiThreaded(2nthreads)`. Each accumulator keeps `fld(mProj, cadence) + 1` sub-populations.
  - A `CombinedObserver` advances the sub-populations of **all** its FW accumulators in one joint pass (`advance_forward_walking!`): one parallel loop over (sub-population, walker) pairs, then one over sub-populations for reconfiguration. It uses the first accumulator's `parallelization` and RNGs; accumulators with a different propagator, guide, Hilbert space or `BasicAcc` advance themselves.
  - Per-thread RNGs and weight buffers are allocated once at construction, so multithreaded FW is not bitwise reproducible.
- `resolve_moves = true` skips moves with zero weight (before #28 it applied them, which crashed on forbidden moves, e.g. non-flippable hexagons: `InexactError: Bool(2)`).
- `get_observable_from_accumulator(FW, bins)` returns the vector over `p = 0..mProj`.
- Branch `fw-seed-weights` (uncommitted, 2026-11-07): the seed must carry the step weight of its walker. Without it, $\langle O \rangle$ is biased by about $-\mathrm{cov}(w, O_{\mathrm{loc}})/\bar w$, which scales with `dτ`.

## Known bugs (unfixed on all branches as of 2026-11-07)

- **`Lazy_Obs_Acc_projection!` with sparse `m_values`** (e.g. `0:25:175`). It builds populations only up to `length(m_values) - 1` steps (`m_max = projection_order(...)`) and reads population column `m_index` instead of `m + 1`.
  - Effect: FW results at `m > 0` combine configurations with populations from the wrong step.
  - Not affected: `m = 0` and the energy.
  - Safe: contiguous `m_values = 0:M`.
  - Fix: use `m_max = maximum(m_values)` and column `m + 1`.
- The docstring of `get_*_from_accumulator_bunching` says `n` is the number of bunches; it is the chunk size.
