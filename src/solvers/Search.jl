# The searches of a state by dmrg: ground_state, the lowest eigenvector of a Hamiltonian, and
# steady_state, that of L†L for a Lindbladian L, through search, which each method implements,
# calling a function at the end of each sweep.

export ground_state, steady_state

"""
    SweepHook(tol, energy, done, nsweeps, state, mpo, sweep_done)

the observer of a dmrg search from `state` of `nsweeps` sweeps: at the end of each sweep,
`sweep_done(sweep, energy, state, ends)`, unless it is `nothing`, the sweeps counted after the
`done` ones a resumed search had made, `ends` telling whether the search ends there, and a stop
once the energy changes by less than `tol` from one sweep to the next, `energy` being that of
the last. Given `mpo`, the energy is that of `mpo` on the state, and not the one dmrg gives,
which holds the penalty of a search orthogonal to other states.
"""
mutable struct SweepHook <: ITensorMPS.AbstractObserver
    tol::Float64
    energy::Union{Nothing, Float64}
    done::Int
    nsweeps::Int
    state::State
    mpo::Union{Nothing, MPO}
    sweep_done
end

function ITensorMPS.checkdone!(o::SweepHook; energy, sweep, psi, kwargs...)
    # normalized as the search normalizes what it returns, an eigenvector having a sign of its
    # own, and in place, so that the state measured and saved is the one dmrg goes on with: a
    # copy normalized apart differed from it by a rounding on some processors, and a resumed
    # search from the uninterrupted one
    st = isnothing(o.sweep_done) && isnothing(o.mpo) ? nothing :
         State(o.state, copy(normalize!(psi)))
    e = isnothing(o.mpo) ? energy : real(inner(st.state', o.mpo, st.state))
    stop = !isnothing(o.energy) && abs(o.energy - e) < o.tol
    o.energy = e
    if !isnothing(o.sweep_done)
        o.sweep_done(sweep + o.done, e, st, stop || sweep + o.done == o.nsweeps)
    end
    return stop
end

"""
    lowest_on_site(mpo, state, orthogonal_to, weight)

the search of `search` on a single site, which dmrg of ITensorMPS does not take: the lowest
eigenvector, normalized, of the matrix of `mpo` plus `weight` times the projectors of the states
of `orthogonal_to`, among the states of the sector of charge of `state`, and its energy, that of
`mpo` alone
"""
function lowest_on_site(mpo::MPO, state::State, orthogonal_to::Vector{State{Pure}}, weight::Real)
    x = state.state[1]
    s = only(inds(x))
    h = mpo[1]
    for m in orthogonal_to
        y = m.state[1]
        h += weight * prime(y) * dag(y)
    end
    sector = [ k for k in 1:dim(s) if flux(onehot(s => k)) == flux(x) ]
    λ = eigen(Hermitian(Array(h, s', s)[sector, sector]))
    v = zeros(eltype(λ.vectors), dim(s))
    v[sector] = λ.vectors[:, 1]
    y = ITensor(v, s)
    return (real(scalar(dag(prime(y)) * mpo[1] * y)), State(state, MPS([y])))
end

"""
    search(algo, mpo, state, limits; sweep_done = nothing, krylov = Krylov(), done = 0,
           energy = nothing[, orthogonal_to, weight])

the lowest eigenvalue of `mpo` and its eigenvector, normalized, searched from `state` by the
method `algo`, `limits` the limits of the sweeps, see `Limits`; `sweep_done(sweep, energy,
state, ends)` is called at the end of each sweep, `ends` telling whether the search ends there,
on its tolerance or its last sweep, with the state it returns, and `krylov` gives the defaults
of the method of the caller. A search
resumed after `done` sweeps takes the rest of the schedules, `energy` being that of the last
sweep, which it returns when no sweep is left. Given `orthogonal_to`, pure states on the system
of `state`, the search is that of the lowest eigenvector orthogonal to them, which dmrg makes
by adding `weight` times their projectors to `mpo`, the energy being that of `mpo` alone. A
single site, which dmrg does not take, is diagonalized whole, in one sweep, see
`lowest_on_site`. A `SearchAlgorithm` of one's own adds a method, taking these two keywords only
if it searches excited states.
"""
function search(algo::Dmrg, mpo::MPO, state::State, limits::Limits; sweep_done = nothing,
                krylov::Krylov = Krylov(), done::Int = 0, energy = nothing,
                orthogonal_to::Vector{State{Pure}} = State{Pure}[], weight::Real = 0.)
    nonzero_norm(state, "the search")
    # ITensorMPS, asked for no sweep, gives an energy of 0; a resumed search gives back that of its
    # last sweep, as the search it resumes
    if done ≥ algo.nsweeps
        st = normalize(state)
        return (something(energy, real(inner(st.state', mpo, st.state))), st)
    end
    if length(state) == 1
        e, st = lowest_on_site(mpo, state, orthogonal_to, weight)
        if !isnothing(sweep_done)
            sweep_done(done + 1, e, st, true)
        end
        return (e, st)
    end
    # ITensorMPS counts its sweeps from 1: a resumed search asks for those it has left, with the
    # tail of its schedules
    excited = !isempty(orthogonal_to)
    hook = SweepHook(algo.tol, energy, done, algo.nsweeps, state, excited ? mpo : nothing,
                     sweep_done)
    kwargs = (; outputlevel = 0, nsweeps = algo.nsweeps - done, observer = hook,
              truncation(later_steps(limits, done); sweeps = true)...,
              noise = later_steps(algo.noise, done),
              krylov_kwargs(algo.krylov, krylov, "eigsolve_")...)
    e, st = if excited
        dmrg(mpo, [ m.state for m in orthogonal_to ], state.state; weight, kwargs...)
    else
        dmrg(mpo, state.state; kwargs...)
    end
    return (excited ? hook.energy : e, normalize(State(state, st)))
end

"""
    search_algo(algo, what)

the search method `algo` of `what`, which has no default, refused with what to write when it is
not given
"""
function search_algo(algo, what::String)
    if isnothing(algo)
        error("$what needs its search method: algo = Dmrg(nsweeps = 10), for instance")
    end
    return algo
end

"""
    orthogonal_args(state, pre, orthogonal_to, weight)

the keywords of `search` for a state orthogonal to the pure states `orthogonal_to`, on the system
of `state`, none when there are none: the states of another sector of charge than `state` are
left out, orthogonal to it already, the others normalized, so that `weight` multiplies their
projectors, and the weight is by default 1.1 times the bound of the width of the spectrum of the
Hamiltonian of `pre`, see `term_width`, above any gap between its eigenvalues even when the
bound is exact, as on a spectrum of two levels
"""
function orthogonal_args(state::State{Pure}, pre::PreMPO{Pure}, orthogonal_to::AbstractVector,
                         weight::Union{Nothing, Real})
    ms = State{Pure}[]
    for m in orthogonal_to
        if !(m isa State{Pure})
            error("ground_state searches a state orthogonal to pure states, not to a $(typeof(m))")
        elseif m.system ≠ state.system
            error("a state of orthogonal_to is on another system than that of the state, " *
                  system_difference(m.system, state.system))
        end
        if ITensorMPS.flux(m.state) == ITensorMPS.flux(state.state)
            push!(ms, normalize(m))
        end
    end
    return isempty(ms) ? (;) : (; orthogonal_to = ms, weight = something(weight, 1.1 * pre.width))
end

"""
    check_orthogonal(state, args, weight)

warn when `state`, found by a search orthogonal to other states, see `orthogonal_args`, keeps
an overlap with one of them beyond the precision of the numbers: a weight not above the gap, or
a search that has not converged; `weight` is the one given, `nothing` for the default
"""
function check_orthogonal(state::AbstractState, args::NamedTuple, weight::Union{Nothing, Real})
    for m in get(args, :orthogonal_to, State{Pure}[])
        p = abs2(inner(m, state))
        if p > sqrt(eps())
            given = isnothing(weight) ? " (the default)" : ""
            @warn "the state found keeps an overlap of $(round(p; sigdigits = 2)) with a state " *
                  "of orthogonal_to: the weight $(args.weight)$given does not exceed the gap, or " *
                  "the search has not converged: give a larger weight, as weight = " *
                  "$(2 * args.weight), or more sweeps"
        end
    end
end

# the logarithm of the Frobenius norm of the operator compacted `c`, by QR decompositions of its
# MPO from the left, each factor passed on normalized and its norm counted in the logarithm:
# accurate to rounding where the inner product of an MPO with itself loses half the digits of a
# small operator made of large parts, and free of the overflow of the norm of the identity on
# many sites
function log_frobenius(c::CompactedOp)
    m = make_mpo(PreMPO(c.system, [c]))
    total = 0.0
    for k in 1:length(m) - 1
        q, r = qr(m[k], uniqueinds(m[k], m[k + 1]))
        s = norm(r)
        if iszero(s)
            return -Inf
        end
        total += log(s)
        m[k + 1] = (r / s) * m[k + 1]
    end
    return log(norm(m[end])) + total
end

# whether the operator compacted `c` is Hermitian up to 1e-8 of its size: minus its adjoint zero
# but for rounding, see `zero_operator`, or of a Frobenius norm under 1e-8 of its own
function nearly_hermitian(c::CompactedOp{Pure})
    if isnothing(c.flux)
        return true
    elseif c.flux ≠ QN()
        return false
    end
    d = combined(c.system, [(c, 1), (c', -1)])
    if zero_operator(d)
        return true
    end
    return log_frobenius(d) - log_frobenius(c) ≤ log(1e-8)
end

"""
refuse the Hamiltonian of `ground_state` of `terms` when its difference with its adjoint exceeds
1e-8 of their size, far from rounding and from real anti-Hermitian parts, unless that of
`compacted()` is as small, see `nearly_hermitian`, the only test for `terms = nothing`
"""
function check_hermitian(terms::Union{Nothing, Vector{Term}}, compacted)
    if !isnothing(terms)
        diff = reduced([ terms ; scaled(-1, map(dag, terms)) ])
        if sum(term_size, diff; init = 0.0) ≤ 1e-8 * sum(term_size, terms; init = 0.0)
            return nothing
        end
    end
    if !nearly_hermitian(compacted())
        error("ground_state needs a Hermitian Hamiltonian, which this one is not; the steady " *
              "state of a Lindbladian is given by steady_state")
    end
    return nothing
end

# the parts of the PreMPO `pre` summed, compacted
whole(pre::PreMPO) = length(pre.parts) == 1 ? only(pre.parts) :
                     combined(pre.system, [ (c, 1) for c in pre.parts ])

# the Hamiltonian `h` of a search on `state` refused when it is not Hermitian, see
# `check_hermitian`: from the terms of the operator given, or from its PreMPO, before
# `mpo_limits` truncates it; then its PreMPO `pre`, refused when the truncation broke it
function check_hermitian(state::State{Pure}, h, pre::PreMPO{Pure}, mpo_limits::Limits)
    sys = pre.system
    given = mpo_limits == Limits() ? pre : h isa PreMPO ? h : PreMPO(state, h)
    if !(h isa IndexedOp && placed_hermitian(sys, followed_operator(h)))
        terms = h isa IndexedOp ? developed(sys, gathered(sys, followed_operator(h))) :
                length(given.parts) == 1 ? only(given.parts).terms : nothing
        check_hermitian(terms, () -> whole(given))
    end
    if given !== pre && !nearly_hermitian(whole(pre))
        error("mpo_limits make the MPO of the Hamiltonian not Hermitian: change maxdim or " *
              "cutoff")
    end
    return nothing
end

"""
    ground_state(hamiltonian, state; algo, limits = Limits(), mpo_limits = Limits(),
                 orthogonal_to = [], weight = nothing)

the ground state of the Hamiltonian, searched from the pure `state` by the method `algo`, see
`SearchAlgorithm`, as the named tuple `(energy, state)`. The Hamiltonian may be given as its
`PreMPO(state, hamiltonian)`, prepared once for several searches and keeping its MPO. `limits`,
see `Limits`, may give one value per sweep, with a default cutoff of `1e-26`, and `mpo_limits`
truncates the MPO of the Hamiltonian, see `PreMPO` (default none). A mixed state is
refused: search the pure state and mix it; the steady state of a Lindbladian is given by
`steady_state`. A Hamiltonian that is not Hermitian is refused.

Given `orthogonal_to`, eigenstates of the Hamiltonian found before, the search gives the lowest
eigenstate orthogonal to them, an excited state, `weight` times their projectors being added to
the Hamiltonian; it must exceed the gap between the state searched and each of them, and is by
default 1.1 times a bound of the width of the spectrum, sure but slow to converge, a weight just
above the gap converging faster. Its precision is that of the states given, and the penalty is
exact only for eigenstates. A warning says when the state found keeps an overlap with one of
them. The energy is that of the Hamiltonian alone.

# Examples

    energy, state = ground_state(H, state; algo = Dmrg(nsweeps = 10),
                                 limits = Limits(maxdim = [10, 20, 50]))
    e1, excited = ground_state(H, state; algo = Dmrg(nsweeps = 20), orthogonal_to = [ground])
"""
function ground_state(hamiltonian, state::State{Pure};
                      algo::Union{Nothing, SearchAlgorithm} = nothing, limits::Limits = Limits(),
                      mpo_limits::Limits = Limits(), orthogonal_to::AbstractVector = State{Pure}[],
                      weight::Union{Nothing, Real} = nothing)
    algo = search_algo(algo, "ground_state")
    pre = prepared_operator(state, hamiltonian, mpo_limits)
    check_hermitian(state, hamiltonian, pre, mpo_limits)
    args = orthogonal_args(state, pre, orthogonal_to, weight)
    mpo = cached_mpos(() -> make_mpo(pre), pre, :mpo, nothing)
    e, st = search(algo, mpo, state, limits; args...)
    check_orthogonal(st, args, weight)
    return (energy = e, state = st)
end

not_searched() =
    error("a trajectory is not searched: search the state in Pure, then " *
          "ConvertState{Trajectory}")

# ::Any rather than _, which Julia 1.10 refuses before keywords
ground_state(::Any, ::State{Mixed}; kwargs...) =
    error("ground_state searches a pure state: search it pure and mix it")
ground_state(::Any, ::State{Trajectory}; kwargs...) = not_searched()

"""
    squared_lindbladian(pre, mpo_limits)

the MPO of ``L^\\dagger L`` for the Lindbladian of `pre`, with as few channels as its rank across
each link, see the product of PreMPOs `*`, truncated by `mpo_limits`, see `product`, kept in
`pre`
"""
squared_lindbladian(pre::PreMPO{Mixed}, mpo_limits::Limits) =
    cached_mpos(() -> make_mpo(product(pre', pre, mpo_limits)), pre, :squared_lindbladian,
                mpo_limits)

"""
    steady_krylov

the defaults of the Krylov search of `steady_state`, which the spectrum of ``L^\\dagger L``,
crowded near zero, needs
"""
const steady_krylov = Krylov(dim = 8, maxiter = 3)

"""
    steady_result(value, state)

what `steady_state` returns of the eigenvector found: the state divided by its trace, a complex
number, which takes away the phase that dividing by its real part, as normalize does, would
leave, with a warning when it is not hermitian or when its purity exceeds one, the purity being
one over the squared trace of the normalized vector, above one exactly when that trace is below
one, which no positive matrix gives. The excess of
purity is of first order in the error on the state, where the deviation from hermiticity is of
second order, hence the bounds of `1e-3` and `1e-6`.
"""
function steady_result(value, state::AbstractState)
    ρ = state / trace(state)
    δ = 1 - hermiticity(ρ)
    if δ > 1e-6
        @warn "the steady state found has a HermiticityDeviation of $(round(δ; sigdigits = 2)): " *
              "the search has not converged, or the steady state is not unique, see steady_state"
    end
    p = purity(ρ)
    if p > 1 + 1e-3
        @warn "the steady state found has a purity of $(round(p; sigdigits = 2)), above one, " *
              "which no density matrix has: the vector found has too small a trace for its " *
              "norm, as when the search has not converged or the steady state is not unique, " *
              "see steady_state"
    end
    return (residual = value, state = ρ)
end

"""
    steady_state(lindbladian, state; algo, limits = Limits(), mpo_limits = Limits())

the steady state of the Lindbladian ``L``, `-im * H` plus dissipators, the lowest eigenvector
of ``L^\\dagger L`` searched from the mixed `state` by the method `algo`, see
`SearchAlgorithm`, as the named tuple `(residual, state)`, the state of trace one and
`residual` the eigenvalue reached, zero for a steady state. The MPO of ``L^\\dagger L``,
built from that of ``L``, has as few channels as its rank across each link. The Lindbladian
may be given as its `PreMPO(state, lindbladian)`, prepared once and keeping the MPO of
``L^\\dagger L``.

- `limits`: the limits of the sweeps, see `Limits`, with a default cutoff of `1e-26`
- `mpo_limits`: the truncation of the MPO of ``L^\\dagger L``, see `PreMPO` (default none)

The Krylov search of `Dmrg` takes `dim = 8` and `maxiter = 3` by default, which the spectrum of
``L^\\dagger L``, crowded near zero, needs. A Lindbladian may have several steady states, one in
each sector of a quantity it conserves for instance, and dmrg returns any combination of them,
in general not a density matrix; declaring the quantity `strong` keeps the search in the
sector of the starting state. A warning is given when the state found is not hermitian, its
`HermiticityDeviation` above `1e-6`, or when its purity exceeds `1 + 1e-3`, as for a
combination whose traces nearly cancel: the search has not converged, or the steady state is
not unique.

# Examples

    value, rho = steady_state(-im * H + D, rho; algo = Dmrg(nsweeps = 10),
                              limits = Limits(maxdim = [10, 20, 50]))
"""
function steady_state(lindbladian, state::State{Mixed};
                      algo::Union{Nothing, SearchAlgorithm} = nothing, limits::Limits = Limits(),
                      mpo_limits::Limits = Limits())
    algo = search_algo(algo, "steady_state")
    l2 = squared_lindbladian(prepared_operator(state, lindbladian), mpo_limits)
    return steady_result(search(algo, l2, state, limits; krylov = steady_krylov)...)
end

# ::Any rather than _, which Julia 1.10 refuses before keywords
steady_state(::Any, ::State{Trajectory}; kwargs...) = not_yet("a steady state")
steady_state(::Any, ::State{Pure}; kwargs...) =
    error("steady_state searches a density matrix: mix the state")
