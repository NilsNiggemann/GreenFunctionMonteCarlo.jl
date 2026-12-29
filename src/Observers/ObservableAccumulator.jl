"""
    ObservableAccumulator{ObsType<:AbstractObservable, T_high<:AbstractFloat, T_low<:Real}

An accumulator for observables in Monte Carlo simulations. This struct is designed to collect and process measurements of a given observable type during the simulation, supporting both high-precision (`T_high`) and lower-precision (`T_low`) data types.

# Type Parameters
- `ObsType<:AbstractObservable`: The type of observable being accumulated.
- `T_high<:AbstractFloat`: The floating-point type used for high-precision accumulation (e.g., `Float64`).
- `T_low<:Real`: The type used for lower-precision to speed-up calculations (typically `Float32`).

# Description
`ObservableAccumulator` is typically used as part of the observer pattern in Monte Carlo simulations, where it collects measurements of observables at each step and provides methods for statistical analysis, such as computing averages and variances.


# See Also
- [`BasicAccumulator`](@ref)
"""
struct ObservableAccumulator{ObsType<:AbstractObservable,T_high<:AbstractFloat,T_low<:Real} <: AbstractObserver
    BasicAcc::BasicAccumulator{T_high}
    ObsFunc_buffer::Vector{ObsType}
    Obs_Buffers::CircularArrays.CircularArray{T_low, 3, Array{T_low, 3}}
    Obs_numerators::Array{T_high,3}
    Obs_denominators::Matrix{T_high}
    m_rhs_values::Vector{Int}
end
projection_order(Observables::ObservableAccumulator) = size(Observables.Obs_denominators,1) - 1

function reset_accumulator!(Observables::ObservableAccumulator)
    set_zero!(Observables.Obs_numerators)
    set_zero!(Observables.Obs_denominators)
    return Observables
end
_type_stripped(::T) where T = nameof(T)
"""
    ObservableAccumulator(filename, Observable::AbstractObservable, BasicAcc::BasicAccumulator, m_proj::Integer, NWalkers::Integer, NThreads::Integer; Obs_Name = _type_stripped(Observable), m_rhs = nothing)

Constructs an `ObservableAccumulator` for accumulating measurements of a given observable during a Monte Carlo simulation.

# Arguments
- `filename`: The path to the file where accumulated data will be stored. This argument can be in which case the accumulator will store the result only in memory.
- `Observable::AbstractObservable`: The observable to be measured and accumulated.
- `BasicAcc::BasicAccumulator`: The basic accumulator object used for storing intermediate results.
- `m_proj::Integer`: The projection quantum number or index relevant to the observable.
- `NWalkers::Integer`: The number of walkers used in the simulation.
- `NThreads::Integer`: The number of threads to be used for parallel accumulation.
- `Obs_Name`: (optional) The name of the observable, defaults to the name of the Observable struct.
- `m_rhs`: (optional) Number of projection steps applied *before* the measurement (right-hand side), see [`resolve_m_rhs`](@ref). `nothing` (default) uses the same number of steps on both sides of the observable. An integer keeps the right-hand side fixed for every projection order.

# Returns
An `ObservableAccumulator` object configured for the specified observable and simulation parameters.
"""
function ObservableAccumulator(filename,Observable::AbstractObservable,BasicAcc::BasicAccumulator,m_proj::Integer,NWalkers::Integer,NThreads::Integer;Obs_Name = _type_stripped(Observable),m_rhs::Union{Nothing,Integer}=nothing)
    Obs_out = obs(Observable)
    NumObs = length(Obs_out)

    num_bins = get_num_bins(BasicAcc)

    @assert m_proj <= projection_order(BasicAcc) "Projection order m_proj=$(m_proj) must not exceed the projection order of the BasicAccumulator =$(projection_order(BasicAcc))"
    m_values = collect(0:m_proj-1)
    m_rhs_values = resolve_m_rhs(m_rhs,m_values,max_projection_window(BasicAcc))

    ObsFunc_buffer = [copy(Observable) for _ in 1:NThreads]
    Obs_Buffers = CircularArrays.CircularArray(zeros(eltype(Obs_out),NumObs,NWalkers,m_proj))

    Obs_numerators = maybe_MMap_array(filename,"$(Obs_Name)_numerator",Float64,(NumObs,m_proj,num_bins))
    Obs_denominators = maybe_MMap_array(filename,"$(Obs_Name)_denominator",Float64,(m_proj,num_bins))

    maybe_write_array(filename,"$(Obs_Name)_m_values", m_values)
    maybe_write_array(filename,"$(Obs_Name)_m_rhs_values", m_rhs_values)
    ObsAcc = ObservableAccumulator(BasicAcc,ObsFunc_buffer,Obs_Buffers,Obs_numerators,Obs_denominators,m_rhs_values)
    return ObsAcc
end

ObservableAccumulator(Observable::AbstractObservable,BasicAcc::BasicAccumulator,m_proj::Integer,NWalkers::Integer,NThreads::Integer;kwargs...) = ObservableAccumulator(nothing,Observable,BasicAcc,m_proj,NWalkers,NThreads;kwargs...)

function saveObservables_before!(Observables::ObservableAccumulator,i,Walkers::AbstractWalkerEnsemble,H::AbstractSignFreeOperator,reconfiguration::AbstractReconfigurationScheme)
    # saveObservables_before!(Observables.BasicAcc,i,Walkers,H,reconfiguration)
    return nothing
end

function compute_ObsAccumBuffers!(Observables::ObservableAccumulator,i,Walkers::AbstractWalkerEnsemble)
    numThreads = length(Observables.ObsFunc_buffer)
    if numThreads == 1
        _compute_ObsAccumBuffers_singlethreaded!(Observables,i,Walkers)
    else
        _compute_ObsAccumBuffers_multithreaded!(Observables,i,Walkers)
    end
    return
end

function _compute_ObsAccumBuffers_singlethreaded!(Observables::ObservableAccumulator,i,Walkers::AbstractWalkerEnsemble)
    (;ObsFunc_buffer,Obs_Buffers) = Observables

    ObsFunc! = ObsFunc_buffer[begin]

    for α in eachindex(Walkers)
        conf = getConfig(Walkers,α)
        _kernel_compute_ObsAccumBuffers!(Obs_Buffers,conf,α,i,ObsFunc!)
    end
    return
end

function _compute_ObsAccumBuffers_multithreaded!(Observables::ObservableAccumulator,i,Walkers::AbstractWalkerEnsemble)
    (;ObsFunc_buffer,Obs_Buffers) = Observables

    batches = ChunkSplitters.chunks(eachindex(Walkers), n = length(ObsFunc_buffer),split = ChunkSplitters.RoundRobin())

    @sync for (i_chunk, αinds) in enumerate(batches)
        ObsFunc! = ObsFunc_buffer[i_chunk]

        Threads.@spawn for α in αinds
            conf = getConfig(Walkers,α)
            _kernel_compute_ObsAccumBuffers!(Obs_Buffers,conf,α,i,ObsFunc!)
        end
    end
    return
end

Base.@propagate_inbounds function _kernel_compute_ObsAccumBuffers!(Obs_Buffers,conf,α,i,ObsFunc!)
    obs_val = obs(ObsFunc!)
    ObsFunc!(obs_val,conf)
    Obs_buff_arr = parent(Obs_Buffers)
    i_wrapped = mod1(i,lastindex(Obs_Buffers,3))
    Base.@boundscheck checkbounds(Obs_buff_arr,eachindex(obs_val),α,i_wrapped)
    #  Obs_buff_arr[:,α,i_wrapped] .= obs_val
    LoopVectorization.@turbo Obs_buff_arr[:,α,i_wrapped] .= obs_val
end

function saveObservables_after!(Observables::ObservableAccumulator,i,Walkers::AbstractWalkerEnsemble,H::AbstractSignFreeOperator,reconfiguration::AbstractReconfigurationScheme)
    # saveObservables_after!(Observables.BasicAcc,i,Walkers,H,reconfiguration)
    Obs_Acc_projection!(Observables,i,Walkers)
    return nothing
end

function Obs_Acc_projection!(Observables::ObservableAccumulator,n,Walkers::AbstractWalkerEnsemble)

    (;Obs_numerators,Obs_denominators,Obs_Buffers,m_rhs_values) = Observables
    (;PopulationMatrix,Gnps,reconfigurationTable) = Observables.BasicAcc
    
    nThreads = length(Observables.ObsFunc_buffer)
    compute_ObsAccumBuffers!(Observables,n,Walkers)    
    m_max = projection_order(Observables)

    getPopulationMatrix!(PopulationMatrix,reconfigurationTable,n,m_max)
    Nw = length(eachindex(Walkers))
    Obs_Buffers_arr = parent(Obs_Buffers)
    m_values = 0:m_max
    
    bin_index = get_bin_index(n,Observables.BasicAcc)

    Base.@boundscheck checkbounds(Obs_Buffers_arr,axes(Obs_numerators,1),1:Nw,:)
    Base.@boundscheck checkbounds(m_values,axes(Obs_numerators,2))
    Base.@boundscheck checkbounds(Obs_numerators,:,:,bin_index)
    PopulationMatrix_parent = parent(PopulationMatrix)
    Nw⁻¹ = 1/Nw

    batches = ChunkSplitters.chunks(axes(Obs_numerators,2), n = nThreads,split = ChunkSplitters.RoundRobin())
    # return
    @sync for m_batch in batches
        Threads.@spawn begin
            for m_index in m_batch
                m = m_values[m_index]
                n > m + m_rhs_values[m_index] || continue # warm-up: not enough previous steps yet
                Gnp = Gnps[n,1+m+m_rhs_values[m_index]]
                Gnp == 0 && continue
                Obs_denominators[m_index,bin_index] += Gnp
                n_m_wrapped = mod1(n-m,lastindex(Obs_Buffers,3))
                m_index_wrapped = mod1(m_index,lastindex(PopulationMatrix_parent,2))
                for α in 1:Nw
                    mult = PopulationMatrix_parent[α,m_index_wrapped]
                    mult == 0 && continue
                    mult *= Nw⁻¹*Gnp
                    LoopVectorization.@tturbo for i in axes(Obs_numerators,1)
                        Obs_numerators[i,m_index,bin_index] += Obs_Buffers_arr[i,α,n_m_wrapped]*mult
                    end
                end
            end
        end
    end
end

"""
    get_obs_from_accumulator(Obs_numerators::AbstractArray{<:Any,3}, Obs_denominators::AbstractMatrix, bin_indices::AbstractVector)

Compute the observable estimate (at each projection order) obtained from the bins in `bin_indices`, given the raw `Obs_numerators`/`Obs_denominators` arrays as accumulated by an [`ObservableAccumulator`](@ref) or [`LazyObservableAccumulator`](@ref) (shaped `(NumObs, num_proj, num_bins)` and `(num_proj, num_bins)` respectively).

Averages the two arrays over the given bins (normalized by the mean zero-order denominator to improve numerical precision) and returns their ratio.
"""
@views function get_obs_from_accumulator(Obs_numerators::AbstractArray{<:Any,3},Obs_denominators::AbstractMatrix,bin_indices::AbstractVector)
    Normalization = Statistics.mean(Obs_denominators[1,:])

    Obs_num = zeros(eltype(Obs_numerators),size(Obs_numerators,1),size(Obs_numerators,2))
    Obs_denom = zeros(eltype(Obs_denominators),size(Obs_denominators,1))

    for bin_idx in bin_indices
        Obs_num .+= Obs_numerators[:,:,bin_idx] ./ Normalization
        Obs_denom .+= Obs_denominators[:,bin_idx] ./ Normalization
    end
    Obs_num ./= Obs_denom'
    return Obs_num
end
"""
    get_obs_from_accumulator(Obs_numerators::AbstractArray{<:Any,3}, Obs_denominators::AbstractMatrix)

Compute the observable estimate for each individual bin separately (i.e. without bunching), returning a vector of per-bin estimates.
"""
get_obs_from_accumulator(Obs_numerators::AbstractArray{<:Any,3},Obs_denominators::AbstractMatrix) = [get_obs_from_accumulator(Obs_numerators,Obs_denominators,idx:idx) for idx in axes(Obs_denominators,2)]

"""
    get_obs_from_accumulator_bunching(Obs_numerators::AbstractArray{<:Any,3}, Obs_denominators::AbstractMatrix, n_bunch::Integer; kwargs...)

Compute the observable estimates by bunching together `n_bunch` groups of bins from the raw `Obs_numerators`/`Obs_denominators` arrays.

# Arguments
- `Obs_numerators`, `Obs_denominators`: the accumulated numerator/denominator arrays, as accumulated by an [`ObservableAccumulator`](@ref) or [`LazyObservableAccumulator`](@ref).
- `n_bunch::Integer`: The number of bunches to divide the data into for statistical analysis. For no bunching, pass `n_bunch=1`.
- `kwargs...`: Additional keyword arguments for customization of the chunking process, such as `size` or `split`.

# Returns
- A vector of observable estimates (at each projection order), one per bunch, which can be used for error analysis or to reduce autocorrelation effects in Monte Carlo simulations.
"""
function get_obs_from_accumulator_bunching(Obs_numerators::AbstractArray{<:Any,3},Obs_denominators::AbstractMatrix,n_bunch::Integer;kwargs...)
    chunks = ChunkSplitters.chunks(axes(Obs_denominators,2), size = n_bunch, split = ChunkSplitters.Consecutive();kwargs...)
    return [
        get_obs_from_accumulator(Obs_numerators,Obs_denominators,chunk)
        for chunk in chunks
    ]
end

"""
    get_obs_from_accumulator(Obs::Union{ObservableAccumulator,NamedTuple}, bin_indices::AbstractVector)
    get_obs_from_accumulator(Obs::Union{ObservableAccumulator,NamedTuple})
    get_obs_from_accumulator_bunching(Obs::Union{ObservableAccumulator,NamedTuple}, n_bunch::Integer; kwargs...)

Extract `Obs_numerators`/`Obs_denominators` from `Obs` — a live [`ObservableAccumulator`](@ref), or a `NamedTuple` with fields of the same name (e.g. built from an HDF5 file's `<Obs_Name>_numerator`/`<Obs_Name>_denominator` datasets) — and forward to the array-based methods above.

See also [`LazyObservableAccumulator`](@ref), which provides the same methods for its own type.
"""
get_obs_from_accumulator(Obs::Union{ObservableAccumulator,NamedTuple},bin_indices::AbstractVector) = get_obs_from_accumulator(Obs.Obs_numerators,Obs.Obs_denominators,bin_indices)
get_obs_from_accumulator(Obs::Union{ObservableAccumulator,NamedTuple}) = get_obs_from_accumulator(Obs.Obs_numerators,Obs.Obs_denominators)
get_obs_from_accumulator_bunching(Obs::Union{ObservableAccumulator,NamedTuple},n_bunch::Integer;kwargs...) = get_obs_from_accumulator_bunching(Obs.Obs_numerators,Obs.Obs_denominators,n_bunch;kwargs...)

"""
    get_obs_from_accumulator_bunching(filename::AbstractString, Obs_Name::AbstractString, n_bunch::Integer; kwargs...)

Read the `\$(Obs_Name)_numerator`/`\$(Obs_Name)_denominator` datasets directly from the HDF5 file written by an [`ObservableAccumulator`](@ref) or [`LazyObservableAccumulator`](@ref) (`Obs_Name` defaults to the observable type's name, see their constructors), and bunch them into `n_bunch` groups.
"""
function get_obs_from_accumulator_bunching(filename::AbstractString,Obs_Name::AbstractString,n_bunch::Integer;kwargs...)
    Obs_numerators,Obs_denominators = HDF5.h5open(filename,"r") do file
        read(file["$(Obs_Name)_numerator"]),read(file["$(Obs_Name)_denominator"])
    end
    return get_obs_from_accumulator_bunching(Obs_numerators,Obs_denominators,n_bunch;kwargs...)
end