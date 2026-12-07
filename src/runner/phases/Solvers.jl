# The phases of the solvers: Evolve and Thermalize, made of steps, and GroundState and
# SteadyState, a search each, committed at the end of each sweep.

export Evolve, Thermalize, GroundState, SteadyState

"""
    log_mpo(sim, what, d, bytes, start)

log the bond dimension `d` of the MPO of `what`, the evolver for instance, which sets the cost of
the phase, the memory `bytes` it takes, and the seconds since `start` it took to build, which the
first step does not count
"""
function log_mpo(sim::Simulation, what::String, d::Int, bytes::Int, start::Float64)
    log_message(sim, "The MPO of the $what has bond dimension $d, takes " *
                     "$(Base.format_bytes(bytes)), built in $(round(time() - start; digits = 3)) s")
    getfield(sim, :run).step_start = time()
    return nothing
end

# the memory of the prepared form of `pre`, without the caches of the systems it shares with the
# other operators. Held in place in the fields, a system escapes `exclude` in Julia 1.13, and so
# does the set of its hashes, whose dictionary does not
prepared_bytes(pre::PreMPO) =
    Base.summarysize(pre; exclude = Union{DataType, Core.TypeName, Core.MethodInstance,
                                          Dict{IndexedOp{IsOperator}, Any}, Set{UInt},
                                          Dict{UInt, Nothing}, Dict{Conserved, System}})

# the bond dimension of its MPO, the term finished taking a channel more, see `make_mpo`, and
# the memory of its prepared form
log_mpo(sim::Simulation, what::String, pre::PreMPO, start::Float64) =
    log_mpo(sim, what, maximum(pre.linkdims; init = 0) + 1, prepared_bytes(pre), start)

log_mpo(sim::Simulation, what::String, mpo::MPO, start::Float64) =
    log_mpo(sim, what, maxlinkdim(mpo), Base.summarysize(mpo), start)

# that of the effective operator of a trajectory
log_mpo(sim::Simulation, what::String, e::JumpEvolver, start::Float64) =
    log_mpo(sim, what, e.pre, start)

# the evolver of a state of one's own, which need not be an MPO
function log_mpo(sim::Simulation, what::String, ::Any, start::Float64)
    log_message(sim, "The $what was prepared in $(round(time() - start; digits = 3)) s")
    getfield(sim, :run).step_start = time()
    return nothing
end

"""
    step_number(span, step, what, sim)

the number of steps of `step` covering `span`, the step adjusted to the nearest one that does so
and taken with the sign of `span`, which is logged, as a phase of no step
"""
function step_number(span::Number, step::Number, what::String, sim::Simulation)
    n = round(Int, abs(span / step))
    if n == 0
        log_message(sim, "Skipping $what of $span, shorter than half a step")
    elseif !(span / n ≈ step)
        log_message(sim, "Taking a step of $(span / n) rather than $step to cover $span in " *
                         "$n steps")
    end
    return n
end

"""
    Evolve(; evolver, duration, time_step | nsteps, algo = Tdvp(), limits, mpo_limits,
             measurements, measurements_period, on, name, time_start, final_measurements)

a phase of time evolution, see `evolve`.

- `name`, `time_start`, `final_measurements`: the fields of every phase, see
  `TensorMixedStates.AbstractPhase`
- `evolver`: `-im * H` for a Hamiltonian `H`, plus dissipators for a mixed state or a
  trajectory, whose jumps it draws with the generator of the sample, or for an
  evolver depending on time a vector of terms `[A, B => g]`, see `evolve`, the time being that
  of the simulation
- `duration`: the duration of the evolution
- `time_step`: the time step, adjusted to the nearest one dividing the duration into a whole
  number of steps, and taken with the sign of the duration (no step when that number is zero),
  or `nsteps`, the number of steps, one of the two being given
- `algo`: the method, see `EvolutionAlgorithm`
- `limits`: the limits of the state, see `Limits`
- `mpo_limits`: the truncation of the MPO of the evolver, see `PreMPO` (default none)
- `measurements`: the measurements made after every `measurements_period` steps (default 1),
  see `output`; the state the phase starts from is measured by the final measurements of the
  phase before
- `on`: the name of the state the phase evolves, see `CopyState`, or a vector of names, the
  states of one system and one representation evolved together under the evolver, the time
  advancing once, for two time correlations for instance (default `:state`)

# Examples

    Evolve(evolver = -im * (Z(1) * Z(2) + Z(2) * Z(3)), duration = 2., time_step = 0.1,
           measurements = "data" => [X, Y, Z])
"""
@kwdef struct Evolve <: AbstractPhase
    name::String = "Time evolution"
    time_start::Union{Nothing, Number} = nothing
    final_measurements = []
    evolver
    duration::Number
    time_step::Union{Nothing, Number} = nothing
    nsteps::Union{Nothing, Int} = nothing
    algo::EvolutionAlgorithm = Tdvp()
    limits::Limits = Limits()
    mpo_limits::Limits = Limits()
    measurements = []
    measurements_period::Int = 1
    on::Union{Symbol, Vector{Symbol}} = :state
    function Evolve(name, time_start, final_measurements, evolver, duration, time_step, nsteps,
                    algo, limits, mpo_limits, measurements, measurements_period, on)
        evolution_steps("an Evolve", duration, nsteps, time_step, "time_step")
        check_period(measurements_period, "measurements_period")
        return new(name, time_start, final_measurements, evolver, duration, time_step, nsteps,
                   algo, limits, mpo_limits, measurements, measurements_period, on)
    end
end

"""
    EvolveSteps(algo, pre, limits, nsteps, start, duration, on)

an `Evolve` prepared: its method, its evolver prepared, see `prepared_evolver`, its
limits, its number of steps, the time it starts from, its duration and the names of the states
it evolves
"""
struct EvolveSteps{A <: EvolutionAlgorithm, P}
    algo::A
    pre::P
    limits::Limits
    nsteps::Int
    start::Number
    duration::Number
    on::Vector{Symbol}
end

function prepare_phase(phase::Evolve, sim::Simulation)
    names = state_names(phase.on)
    n = if isnothing(phase.nsteps)
        step_number(phase.duration, phase.time_step, "an evolution", sim)
    else
        phase.nsteps
    end
    if n == 0
        return EvolveSteps(phase.algo, nothing, phase.limits, 0, sim.time, phase.duration, names)
    end
    states = [ state_named(sim, name) for name in names ]
    # one PreMPO for all, which is that of a representation and of a system
    if any(st -> typeof(st) ≠ typeof(states[1]) || st.system ≠ states[1].system, states)
        error("the states an Evolve evolves together need one system and one representation")
    end
    what = names == [:state] ? "the state" : "the states " * join(names, ", ")
    log_message(sim, "Evolving $what from time $(time_text(sim, sim.time)) to " *
                     time_text(sim, sim.time + phase.duration))
    log_ignored(sim, states[1], phase, (:algo, :limits, :mpo_limits))
    start = time()
    pre = prepared_evolver(states[1], phase.evolver, phase.mpo_limits; duration = phase.duration)
    log_mpo(sim, "evolver", pre, start)
    return EvolveSteps(phase.algo, pre, phase.limits, n, sim.time, phase.duration, names)
end

step_count(e::EvolveSteps) = e.nsteps

# the times of the steps are those of evolve, the last one the end asked for; the jumps of the
# trajectory :state are counted in the value :jumps of a simulation making trajectories, and
# listed in :jump_list, each dissipator by its name
function run_step(e::EvolveSteps, sim::Simulation, k::Int)
    dt = e.duration / e.nsteps
    jumps = []
    for name in e.on
        # only :state carries a weight, the others brought back to their trace
        pre = with_rng(e.pre, sim.rng, name === :state ? jumps : nothing;
                       weighed = name === :state, stop = e.start + e.duration)
        st = evolve_step(e.algo, pre, state_named(sim, name), e.start + (k - 1) * dt, dt, k,
                         step_limits(e.limits, k))
        sim = with_state(sim, name, st)
    end
    values = getfield(sim, :values)
    if !isempty(jumps) && getfield(sim, :run).outputs.weighted
        listed = [ (; j.time, dissipator = obs_name(j.dissipator), j.kraus) for j in jumps ]
        values = merge(values, Dict(:jumps => get(values, :jumps, 0) + length(jumps),
                                    :jump_list => [ get(values, :jump_list, []) ; listed ]))
    end
    return Simulation(sim.state, k == e.nsteps ? e.start + e.duration : e.start + k * dt, values,
                      getfield(sim, :run))
end

"""
    Thermalize(; hamiltonian, beta, beta_step | nsteps, algo = Tdvp(), limits, mpo_limits,
                 measurements, measurements_period, on, name, time_start, final_measurements)

a phase that takes a mixed state ``\\rho`` to ``e^{-\\beta H/2} \\rho \\, e^{-\\beta H/2}``,
normalized to trace one, by an evolution in imaginary time, see `thermalize`: from
`"FullyMixed"`, the thermal state ``e^{-\\beta H}/Z``. The time does not move. It provides the
values `:beta`, the inverse temperature reached, and `:log_trace`, the logarithm of the trace
before normalization, see `thermalize`: 0 both for a `beta` shorter than half a step, which
leaves the state normalized only. A trajectory, drawn from a mixed state, is taken to
``e^{-\\beta H/2} \\psi`` normalized, its weight multiplied by the trace before normalization, so
that the averages of the samples are those of the thermal state.

- `name`, `time_start`, `final_measurements`: the fields of every phase, see
  `TensorMixedStates.AbstractPhase`
- `hamiltonian`: the Hamiltonian ``H``
- `beta`: the inverse temperature ``\\beta``
- `beta_step`: its step, adjusted as the time step of `Evolve`, or `nsteps`, the number of steps,
  one of the two being given
- `algo`: the method, see `EvolutionAlgorithm`
- `limits`: the limits of the state, see `Limits`
- `mpo_limits`: the truncation of the MPO of the Hamiltonian, see `PreMPO` (default none)
- `measurements`: the measurements made after every `measurements_period` steps (default 1)
- `on`: the name of the state the phase acts on, see `CopyState` (default `:state`)

# Examples

    Thermalize(hamiltonian = -sum(Z(i) * Z(i + 1) for i in 1:9) - sum(X(i) for i in 1:10),
               beta = 2., beta_step = 0.1, limits = Limits(maxdim = 64),
               measurements = "thermo" => [:beta, :log_trace, Z(5)])
"""
@kwdef struct Thermalize <: AbstractPhase
    name::String = "Thermalization"
    time_start::Union{Nothing, Number} = nothing
    final_measurements = []
    hamiltonian
    beta::Real
    beta_step::Union{Nothing, Real} = nothing
    nsteps::Union{Nothing, Int} = nothing
    algo::EvolutionAlgorithm = Tdvp()
    limits::Limits = Limits()
    mpo_limits::Limits = Limits()
    measurements = []
    measurements_period::Int = 1
    on::Symbol = :state
    function Thermalize(name, time_start, final_measurements, hamiltonian, beta, beta_step,
                        nsteps, algo, limits, mpo_limits, measurements, measurements_period, on)
        evolution_steps("a Thermalize", beta, nsteps, beta_step, "beta_step")
        check_period(measurements_period, "measurements_period")
        return new(name, time_start, final_measurements, hamiltonian, beta, beta_step, nsteps,
                   algo, limits, mpo_limits, measurements, measurements_period, on)
    end
end

provided_values(::Thermalize) = (:beta, :log_trace)

"""
    ThermalSteps(algo, pre, limits, nsteps, beta, on)

a `Thermalize` prepared: its method, the `PreMPO` of its Hamiltonian on the mixed state,
`nothing` for one shorter than half a step, made of a step that normalizes only, its limits, its
number of steps, the inverse temperature it reaches and the name of its state
"""
struct ThermalSteps{A <: EvolutionAlgorithm, P <: Union{Nothing, PreMPO}}
    algo::A
    pre::P
    limits::Limits
    nsteps::Int
    beta::Real
    on::Symbol
end

"""
    ThermalOwn(phase, nsteps)

a `Thermalize` of `nsteps` on a state of one's own, each step by its `thermalize`
"""
struct ThermalOwn
    phase::Thermalize
    nsteps::Int
end

step_count(t::ThermalOwn) = t.nsteps

# `sim` with its state `on` thermalized to `st` at step `k` of `nsteps` towards `beta`, `l` the
# logarithm of the trace the step took, added up; a trajectory carries into its weight its trace
# `before` the first step and these logarithms
function thermalized(sim::Simulation, on::Symbol, before, st, l::Real, k::Int, nsteps::Int,
                     beta::Real)
    weight = get(getfield(sim, :values), :log_weight, 0.)
    if k == 1 && before isa AbstractState{Trajectory}
        weight += log(real(trace(before)))
    end
    sim = with_state(sim, on, st; beta = k == nsteps ? beta : k * (beta / nsteps),
                     log_trace = (k == 1 ? 0. : sim.log_trace) + l)
    return st isa AbstractState{Trajectory} ? with_values(sim; log_weight = weight + l) : sim
end

function run_step(t::ThermalOwn, sim::Simulation, k::Int)
    p = t.phase
    state = state_named(sim, p.on)
    l, st = thermalize(p.hamiltonian, p.beta / t.nsteps, state; p.algo, nsteps = 1,
                       limits = step_limits(p.limits, k), p.mpo_limits, step = k,
                       total_beta = p.beta)
    return thermalized(sim, p.on, state, st, l, k, t.nsteps, p.beta)
end

function prepare_phase(phase::Thermalize, sim::Simulation)
    state = state_named(sim, phase.on)
    if state isa AbstractState{Trajectory} && phase.on ≠ :state
        error("a Thermalize of a trajectory acts on :state, whose trace is the weight of the " *
              "sample")
    elseif state isa Union{State{Pure}, ExactState{Pure}}
        error("a thermal state needs a mixed representation or trajectories: mix the state " *
              "first, see ToMixed, or draw trajectories, CreateState{Trajectory}(system, " *
              "\"FullyMixed\")")
    end
    n = if isnothing(phase.nsteps)
        step_number(phase.beta, phase.beta_step, "a thermalization", sim)
    else
        phase.nsteps
    end
    # a step that only normalizes, giving the values all the same
    if n == 0
        return ThermalSteps(phase.algo, nothing, phase.limits, 1, 0., phase.on)
    end
    log_message(sim, "Thermalizing the state to beta $(phase.beta)")
    if !(state isa State)
        log_ignored(sim, state, phase, (:algo, :limits, :mpo_limits))
        return ThermalOwn(phase, n)
    end
    start = time()
    pre = prepared_operator(state, phase.hamiltonian, phase.mpo_limits)
    log_mpo(sim, "Hamiltonian", pre, start)
    return ThermalSteps(phase.algo, pre, phase.limits, n, phase.beta, phase.on)
end

step_count(t::ThermalSteps) = t.nsteps

# as thermalize: normalized at the first step only, see `thermalized`
function run_step(t::ThermalSteps, sim::Simulation, k::Int)
    state = state_named(sim, t.on)
    st, l = (k == 1 ? normalize(state) : state), 0.
    if !isnothing(t.pre)
        st, l = thermal_step(t.algo, t.pre, st, t.beta / t.nsteps, k, step_limits(t.limits, k))
    end
    return thermalized(sim, t.on, state, st, l, k, t.nsteps, t.beta)
end

"""
    run_search(phase, sim, done, mpo, result, check; args...)

run the search of `phase`, `GroundState` or `SteadyState`, of the lowest eigenvector of `mpo`
from the state `phase.on` of `sim`, its first `done` sweeps done, each sweep ending with
`step_done` on the state `result` makes of the eigenvector, a resumed search going on from the
eigenvector itself, as the uninterrupted one, and return the simulation with that state and the
eigenvalue as the value `name`; `check(value, state)` warns about the state of the last sweep,
before its step, and `args` are the other keywords of `search`
"""
function run_search(phase, sim::Simulation, done::Int, mpo::MPO, result, check, name::Symbol;
                    args...)
    energy = done == 0 ? nothing : getproperty(sim, name)
    reached = Ref(sim)
    function hook(k, e, st, ends)
        r = result(st)
        # before the step, which may stop the run: a resumed run skips the phase ended there
        if ends
            check(e, r)
        end
        measured = with_state(sim, phase.on, r; (name => e,)...)
        resume = ends || r === st ? measured : with_state(sim, phase.on, st; (name => e,)...)
        reached[] = step_done(measured, phase, k; last = ends, resume_from = resume)
    end
    e, st = search(phase.algo, mpo, state_named(sim, phase.on), phase.limits; sweep_done = hook,
                   done, energy, args...)
    return with_state(reached[], phase.on, result(st); (name => e,)...)
end

"""
    GroundState(; hamiltonian, algo, limits, mpo_limits, orthogonal_to, weight, measurements,
                  measurements_period, on, name, time_start, final_measurements)

a phase that searches the ground state of a Hamiltonian from the pure state, see
`ground_state`, or an excited state, the value `:energy` taking the energy of each sweep.

- `name`, `time_start`, `final_measurements`: the fields of every phase, see
  `TensorMixedStates.AbstractPhase`
- `hamiltonian`: the Hamiltonian
- `algo`: the method, see `SearchAlgorithm`
- `limits`: the limits of the sweeps, see `Limits`, which may give one value per sweep
- `mpo_limits`: the truncation of the MPO of the Hamiltonian, see `PreMPO` (default none)
- `orthogonal_to`: the eigenstates the state searched is orthogonal to, by their names in the
  simulation, see `CopyState`, or given, and `weight`, see `ground_state` (default none)
- `measurements`: the measurements made after every `measurements_period` sweeps (default 1)
- `on`: the name of the state the phase acts on, see `CopyState` (default `:state`)

# Examples

    GroundState(hamiltonian = X(1) * X(2), algo = Dmrg(nsweeps = 10, tol = 1e-10),
                limits = Limits(maxdim = [10, 20, 30]))
    [GroundState(hamiltonian = H, algo = Dmrg(nsweeps = 10)), CopyState(:state => :ground),
     GroundState(hamiltonian = H, algo = Dmrg(nsweeps = 20), orthogonal_to = [:ground])]
"""
@kwdef struct GroundState <: AbstractPhase
    name::String = "Ground state search"
    time_start::Union{Nothing, Number} = nothing
    final_measurements = []
    hamiltonian
    algo::SearchAlgorithm = nothing
    limits::Limits = Limits()
    mpo_limits::Limits = Limits()
    orthogonal_to::Vector = []
    weight::Union{Nothing, Real} = nothing
    measurements = []
    measurements_period::Int = 1
    on::Symbol = :state
    # the method, which has no default, asked for with what to write
    GroundState(name, time_start, final_measurements, hamiltonian, algo, limits, mpo_limits,
                orthogonal_to, weight, measurements, measurements_period, on) =
        new(name, time_start, final_measurements, hamiltonian, search_algo(algo, "GroundState"),
            limits, mpo_limits, orthogonal_to, weight, measurements,
            check_period(measurements_period, "measurements_period"), on)
end

provided_values(::GroundState) = (:energy,)

"""
    searched_once(phase, sim, result, name)

the simulation after the search of `phase` on a state of one's own, its `ground_state` or its
`steady_state` giving `result`, `(value, state)`, as a single step measured at its end, the value
under `name`
"""
function searched_once(phase, sim::Simulation, result, name::Symbol)
    value, state = result
    return step_done(with_state(sim, phase.on, state; (name => value,)...), phase, 1; last = true)
end

function run_phase(phase::GroundState, sim::Simulation, done::Int)
    state = state_named(sim, phase.on)
    ms = [ m isa Symbol ? state_named(sim, m) : m for m in phase.orthogonal_to ]
    if !(state isa State)
        log_message(sim, "Searching the ground state")
        log_ignored(sim, state, phase, (:algo, :limits, :mpo_limits))
        return searched_once(phase, sim, ground_state(phase.hamiltonian, state; phase.algo,
                             phase.limits, phase.mpo_limits, orthogonal_to = ms, phase.weight),
                             :energy)
    end
    if state isa AbstractState{Trajectory}
        not_searched()
    elseif !(state isa State{Pure})
        error("GroundState searches a pure state: search it pure and mix it")
    end
    start = time()
    pre = prepared_operator(state, phase.hamiltonian, phase.mpo_limits)
    check_hermitian(state, phase.hamiltonian, pre, phase.mpo_limits)
    args = orthogonal_args(state, pre, ms, phase.weight)
    log_message(sim, isempty(args) ? "Searching the ground state" :
                     "Searching an excited state, of weight $(args.weight)")
    mpo = cached_mpos(() -> make_mpo(pre), pre, :mpo, nothing)
    log_mpo(sim, "Hamiltonian", mpo, start)
    return run_search(phase, sim, done, mpo, identity,
                      (_, st) -> check_orthogonal(st, args, phase.weight), :energy; args...)
end

"""
    SteadyState(; lindbladian, algo, limits, mpo_limits, measurements, measurements_period, on,
                  name, time_start, final_measurements)

a phase that searches the steady state of a Lindbladian from the mixed state, see
`steady_state`, the value `:residual` taking the eigenvalue of ``L^\\dagger L`` of each sweep, 0
for a steady state, and the state measured after a sweep having trace one. Its lists of
measurements cannot read `:energy`, which would be that of another phase.

- `name`, `time_start`, `final_measurements`: the fields of every phase, see
  `TensorMixedStates.AbstractPhase`
- `lindbladian`: the Lindbladian ``L``, `-im * H` plus dissipators
- `algo`: the method, see `SearchAlgorithm`
- `limits`: the limits of the sweeps, see `Limits`
- `mpo_limits`: the truncation of the MPO of ``L^\\dagger L``, see `PreMPO` (default none)
- `measurements`: the measurements made after every `measurements_period` sweeps (default 1)
- `on`: the name of the state the phase acts on, see `CopyState` (default `:state`)

# Examples

    SteadyState(lindbladian = -im * H + D, algo = Dmrg(nsweeps = 10, tol = 1e-5),
                limits = Limits(maxdim = [10, 20, 50]))
"""
@kwdef struct SteadyState <: AbstractPhase
    name::String = "Steady state search"
    time_start::Union{Nothing, Number} = nothing
    final_measurements = []
    lindbladian
    algo::SearchAlgorithm = nothing
    limits::Limits = Limits()
    mpo_limits::Limits = Limits()
    measurements = []
    measurements_period::Int = 1
    on::Symbol = :state
    # refused when the phase is written, as the fields of Evolve and ApproxW, the method asked for
    # with what to write
    SteadyState(name, time_start, final_measurements, lindbladian, algo, limits, mpo_limits,
                measurements, measurements_period, on) =
        new(name, time_start, final_measurements, lindbladian, search_algo(algo, "SteadyState"),
            limits, mpo_limits, measurements,
            check_period(measurements_period, "measurements_period"), on)
end

provided_values(::SteadyState) = (:residual,)

refused_reads(::SteadyState) =
    ((:energy, "the value of a steady state search is residual, the eigenvalue of L†L"),)

function run_phase(phase::SteadyState, sim::Simulation, done::Int)
    state = state_named(sim, phase.on)
    if !(state isa State)
        log_message(sim, "Searching the steady state")
        log_ignored(sim, state, phase, (:algo, :limits, :mpo_limits))
        return searched_once(phase, sim, steady_state(phase.lindbladian, state; phase.algo,
                             phase.limits, phase.mpo_limits), :residual)
    end
    if state isa AbstractState{Trajectory}
        not_yet("a steady state")
    elseif !(state isa State{Mixed})
        error("SteadyState searches a density matrix: mix the state first, see ToMixed")
    end
    start = time()
    l2 = squared_lindbladian(prepared_operator(state, phase.lindbladian), phase.mpo_limits)
    log_message(sim, "Searching the steady state")
    log_mpo(sim, "squared Lindbladian", l2, start)
    return run_search(phase, sim, done, l2, st -> st / trace(st), steady_result, :residual;
                      krylov = steady_krylov)
end
