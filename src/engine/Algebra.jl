# The operators compacted on a system, see `CompactedOp`, in which an operator is measured and
# laid as an MPO, and their algebra: the adjoint, the product, the linear combinations and the
# powers, each reduced to as few channels as its rank, see `reduced_block`. An operator is
# compacted from its terms, but for the products of sums that would develop into many terms,
# made of the compactions of their factors multiplied, and so are the gates and the dissipators
# of operators of many terms, from the sides of these.

"""
    term_size(t)

the coefficient of the term `t` times the operator norms of its blocks, which bounds its norm,
the strings of `F` changing none, and so the expectation values of the term on a normalized state
"""
term_size(t::Term) = abs(t.coef) * prod(opnorm(b.m) for b in t.blocks; init = 1.0)

"""
    term_width(system, t)

a bound of the width of the spectrum of ``(t + t^\\dagger)/2`` for the term `t` of an operator on
a pure state of `system`: the bounds of its terms add up to one of a Hermitian operator, by the
inequalities of Weyl. It is exact for a term of at most two sites, as `apply` takes them dense,
and twice the norm of the term beyond; with a Jordan-Wigner string, it is twice the largest
eigenvalue, in absolute value, of the Hermitian part of the term with the `F` of the string on
the site of its first block, the `F` of the sites between, ±1, changing nothing; a constant
has none
"""
function term_width(system::System, t::Term)
    if isempty(t.blocks)
        return 0.
    elseif length(t.blocks) > 2
        return 2abs(t.coef) * prod(opnorm(b.m) for b in t.blocks)
    end
    m = t.coef * foldl(kron, [ on_string(t.kets, b.site) ? b.m * matrix(F, system[b.site]) : b.m
                               for b in t.blocks ])
    λ = eigvals(Hermitian((m + m') / 2))
    return isempty(t.kets) ? last(λ) - first(λ) : 2maximum(abs, λ)
end

"""
    terms_flux(R, system, a, terms)

the flux of the terms of the operator `a`, all the same once checked, see `check_flux`:
`nothing` when there is none, and no charge on a system conserving nothing
"""
terms_flux(::Type{R}, system::System, a, terms::Vector{Term}) where R =
    isempty(terms) ? nothing : is_charged(system) ? term_flux(R, system, a, first(terms)) : QN()

"""
    CompactedOp{R}

an operator compacted on `system`, see `compacted`, a superoperator for `R = Mixed`: its
constant, its terms of one site, a matrix for each site, and its block of channels, the bounds of
its norm and of the width of its spectrum, see `term_size` and `term_width`, its flux, `nothing`
when it has no term, and its terms when it was made of them alone. Each time function of a
`PreMPO` holds one.
"""
struct CompactedOp{R}
    system::System
    constant::Number
    # a dictionary of its own element type: converting a Dict{Int, Matrix{Float64}} into a
    # Dict{Int, Matrix} failed on Julia 1.10 and 1.13 (UndefVarError T in setindex!), depending
    # on what a session compiled first, JuliaLang/julia#63928
    singles::Dict{Int, <:Matrix}
    block::Union{Nothing, ComBlock}
    norm::Float64
    width::Float64
    flux::Union{Nothing, QN}
    terms::Union{Nothing, Vector{Term}}
end

"""
    op_eltype(c)

the type of the values of the operator compacted `c`, `Float64` at least: real for a real
operator, whose MPO is real, cheaper to contract
"""
op_eltype(c::CompactedOp) =
    promote_type(Float64, typeof(c.constant), (eltype(m) for m in values(c.singles))...,
                 isnothing(c.block) ? Float64 : eltype(c.block))

"""
    zero_op(R, system)

the operator zero compacted on `system`, of no term
"""
zero_op(::Type{R}, system::System) where R =
    CompactedOp{R}(system, 0, Dict{Int, Matrix}(), nothing, 0.0, 0.0, nothing, nothing)

"""
    from_terms(R, system, a, terms, limits = Limits())

the operator `a` compacted on `system` from its `terms`, see `compacted`, truncated by `limits`,
the bounds of its norm and of its width the sums of those of its terms, the width that of a pure
state alone, `a` naming the operator in the refusals
"""
function from_terms(::Type{R}, system::System, a, terms::Vector{Term},
                    limits::Limits = Limits()) where R
    width = R <: Ket ? sum(t -> term_width(system, t), terms; init = 0.0) : 0.0
    return CompactedOp{R}(system, compacted(R, system, terms, limits)...,
                          sum(term_size, terms; init = 0.0), width,
                          terms_flux(R, system, a, terms), terms)
end

"""
    channel_count(c, k)

the number of channels of the block of `c` on the link on the right of site `k`, none outside
the block
"""
function channel_count(c::CompactedOp, k::Int)
    b = c.block
    if isnothing(b) || !(b.start ≤ k < b.start + length(b.pieces) - 1)
        return 0
    end
    return b.dims[k - b.start + 1]
end

"""
    site_moves(c, k)

the moves of the operator compacted `c` on site `k`, as their matrices and the scales of their
rounding, see `combination_scale`, between the states of the links on either side: a channel, 0
the term not yet begun or -1 the term finished, the identity going from 0 to 0 and from -1 to
-1, the constant a term of one site on the first site
"""
function site_moves(c::CompactedOp{R}, k::Int) where R
    d = block_dim(R, c.system[k])
    T = op_eltype(c)
    id = Matrix{T}(I, d, d)
    moves = Dict{Tuple{Int, Int}, Matrix{T}}((0, 0) => id, (-1, -1) => id)
    scales = Dict{Tuple{Int, Int}, Float64}((0, 0) => 1.0, (-1, -1) => 1.0)
    if k == 1 && !iszero(c.constant)
        add!(moves, (0, -1), c.constant * id)
        add!(scales, (0, -1), abs(c.constant))
    end
    if haskey(c.singles, k)
        add!(moves, (0, -1), Matrix{T}(c.singles[k]))
        add!(scales, (0, -1), opnorm(c.singles[k]))
    end
    b = c.block
    if !isnothing(b) && b.start ≤ k < b.start + length(b.pieces)
        j = k - b.start + 1
        # in operator norm, which a product of matrices bounds without growing as the Frobenius
        # norm does on the identity
        norms = Float64[ opnorm(m) for m in b.atoms[j] ]
        for ((l, r), comb) in b.pieces[j]
            lr = (l == 0 ? 0 : l, r == 0 ? -1 : r)
            add!(moves, lr, Matrix{T}(combination_matrix(b, j, comb, d)))
            add!(scales, lr, combination_scale(comb, norms))
        end
    end
    return Dict(lr => (m, scales[lr]) for (lr, m) in moves)
end

"""
    adjoint(c)

the adjoint of the operator compacted `c`, its pieces taken adjoint, of the opposite flux
"""
function Base.adjoint(c::CompactedOp{R}) where R
    b = c.block
    block = isnothing(b) ? nothing :
        ComBlock(b.start, copy(b.dims),
                 [ typeof(p)(lr => typeof(comb)(a => conj(x) for (a, x) in comb)
                             for (lr, comb) in p) for p in b.pieces ],
                 [ [ collect(m') for m in atoms ] for atoms in b.atoms ])
    return CompactedOp{R}(c.system, conj(c.constant),
                          typeof(c.singles)(k => collect(m') for (k, m) in c.singles), block,
                          c.norm, c.width, isnothing(c.flux) ? nothing : -c.flux, nothing)
end

"""
    from_moves(R, system, T, dims, moves, limits)

the terms of one site and the block of channels of the operator compacted on `system` whose
pieces on each site `k` are `moves(k)`, as `(l, r, m, x, s)`: `x` times the matrix `m`, of
scale of rounding `s`, see `Coef`, from channel `l` of the link on the left to channel `r` of
the link on the right, `dims` their numbers, 0 for an opening or a closing, a term of one site
when both are; the matrices of each site numbered as its atoms, each divided by the power of
two of its norm, which goes into its coefficient, the block reduced, see `reduced_block`, and
truncated by `limits`
"""
function from_moves(::Type{R}, sys::System, ::Type{T}, dims::Vector{Int}, moves,
                    limits::Limits) where {R, T}
    n = length(sys)
    singles = Dict{Int, Matrix{T}}()
    pieces = [ SitePieces{T}() for _ in 1:n ]
    atoms = [ Matrix{T}[] for _ in 1:n ]
    for k in 1:n
        ids = Dict{Matrix{T}, Int}()
        for (l, r, m, x, s) in moves(k)
            if l == 0 && r == 0
                add!(singles, k, x * m)
                continue
            end
            # atoms of sizes far apart make the basis of the site ill-conditioned, see
            # `on_basis!`, and the sweeps then drop channels that are not negligible
            e = iszero(m) ? 0 : exponent(norm(m))
            m = m * exp2(-e)
            a = get!(ids, m) do
                push!(atoms[k], m)
                return length(atoms[k])
            end
            add!(get!(Combination{T}, pieces[k], (l, r)), a,
                 Coef(T(x) * exp2(e), iszero(m) ? 0.0 : s / opnorm(m)))
        end
    end
    block = n == 1 ? nothing :
            reduced_block(R, sys, ComBlock{T}(1, dims, pieces, atoms), singles, limits)
    return singles, block
end

"""
    product(a, b, limits = Limits())

the product of the operators compacted `a` and `b`, of one system: the channels of a link the
pairs of its states in `a` and in `b`, see `site_moves`, the pieces the products of theirs, the
block reduced, see `reduced_block`, to as few channels as the rank of the product across each
link and truncated by `limits`, at a cost linear in the number of sites where the terms of the
product grow as the product of theirs. The bound of its norm is the product of theirs, and that
of the width of its spectrum twice that, the width of the Hermitian part of an operator being at
most twice its norm.
"""
function product(a::CompactedOp{R}, b::CompactedOp{R}, limits::Limits = Limits()) where R
    sys = a.system
    if isnothing(a.flux) || isnothing(b.flux)
        return zero_op(R, sys)
    end
    n = length(sys)
    T = promote_type(op_eltype(a), op_eltype(b))
    ends = ((0, 0), (-1, -1))
    channels = map(1:n-1) do k
        sa, sb = [0; 1:channel_count(a, k); -1], [0; 1:channel_count(b, k); -1]
        pairs = [ (x, y) for x in sa for y in sb if (x, y) ∉ ends ]
        return Dict(p => i for (i, p) in enumerate(pairs))
    end
    function moves(k)
        out = Tuple{Int, Int, Matrix{T}, T, Float64}[]
        ma = [ (lr, m, s, opnorm(m)) for (lr, (m, s)) in site_moves(a, k) ]
        mb = [ (lr, m, s, opnorm(m)) for (lr, (m, s)) in site_moves(b, k) ]
        for ((a1, b1), m1, s1, n1) in ma, ((a2, b2), m2, s2, n2) in mb
            from, to = (a1, a2), (b1, b2)
            # nothing comes from the left of the first site, nothing open goes past the last
            if (from == to && from in ends) || (k == 1 && from ≠ (0, 0)) ||
               (k == n && to ≠ (-1, -1))
                continue
            end
            m = m1 * m2
            # the rounding of each factor counted once, see `Coef`
            s = s1 * n2 + n1 * (s2 - n2)
            # a product vanishing but for rounding, which would be an atom of its own, measured
            # in Frobenius norm, cheaper and above the operator norm
            if norm(m) > rounding_tol * s
                push!(out, (from == (0, 0) ? 0 : channels[k-1][from],
                            to == (-1, -1) ? 0 : channels[k][to], m, one(T), s))
            end
        end
        return out
    end
    singles, block = from_moves(R, sys, T, [ length(c) for c in channels ], moves, limits)
    bound = a.norm * b.norm
    return CompactedOp{R}(sys, zero(T), singles, block, bound, 2bound, a.flux + b.flux, nothing)
end

"""
    combined(system, parts, limits = Limits(), what = "the sum")

the sum of the operators compacted on `system` of `parts`, pairs of an operator and its
coefficient: the channels of a link those of all of them side by side, the coefficient of each
on its openings, the block reduced, see `reduced_block`, and truncated by `limits`. The bound of
its norm is the sum of theirs times the coefficients, and that of the width of its spectrum the
sum of theirs, by the inequalities of Weyl, a complex coefficient `c` giving `2|c|` times the
norm. Refused when they change the charges by different amounts, see `flux_refusal`, `what`
naming the operator.
"""
function combined(sys::System, parts::Vector{<:Tuple{CompactedOp{R}, Number}},
                  limits::Limits = Limits(), what = "the sum") where R
    kept = [ (c, x) for (c, x) in parts if !iszero(x) && !isnothing(c.flux) ]
    if isempty(kept)
        return zero_op(R, sys)
    end
    fluxes = unique(c.flux for (c, _) in kept)
    if length(fluxes) > 1
        flux_refusal(sys, what, fluxes)
    end
    n = length(sys)
    T = promote_type((op_eltype(c) for (c, _) in kept)..., (typeof(x) for (_, x) in kept)...)
    # the channels of the i-th operator on link k numbered after those of the ones before
    offsets = [ cumsum([ 0; [ channel_count(c, k) for (c, _) in kept ] ]) for k in 1:n-1 ]
    # the moves of each operator but the identity, its coefficient on its openings
    moves(k) = [ (from == 0 ? 0 : offsets[k-1][i] + from, to == -1 ? 0 : offsets[k][i] + to, m,
                  from == 0 ? T(x) : one(T), from == 0 ? abs(x) * s : s)
                 for (i, (c, x)) in enumerate(kept) for ((from, to), (m, s)) in site_moves(c, k)
                 if !(from == to && from in (0, -1)) ]
    singles, block = from_moves(R, sys, T, last.(offsets), moves, limits)
    return CompactedOp{R}(sys, zero(T), singles, block, sum(abs(x) * c.norm for (c, x) in kept),
                          sum(isreal(x) ? abs(x) * c.width : 2abs(x) * c.norm for (c, x) in kept),
                          only(fluxes), nothing)
end

"""
    power(c, p)

the `p`-th power of the operator compacted `c` by squaring, the power 4 being `(c c)(c c)`, two
products, and the power 0 the identity
"""
function power(c::CompactedOp{R}, p::Integer) where R
    if p < 0
        error("a PreMPO has no power $p: it has no inverse")
    elseif p == 0
        return CompactedOp{R}(c.system, 1.0, Dict{Int, Matrix}(), nothing, 1.0, 0.0, QN(), nothing)
    elseif p == 1
        return c
    end
    h = power(c, p ÷ 2)
    s = product(h, h)
    return isodd(p) ? product(s, c) : s
end

"""
    vanishes(c)

whether the operator compacted `c` is zero but for rounding: no term, or no channel and terms
of one site of rounding size next to the bound of its norm
"""
vanishes(c::CompactedOp) = isnothing(c.flux) ||
    ((isnothing(c.block) || all(iszero, c.block.dims)) &&
     abs(c.constant) ≤ rounding_tol * c.norm &&
     all(m -> normalized_norm(m) ≤ rounding_tol * c.norm, values(c.singles)))

# whether the operator compacted `c` is zero but for rounding, as `vanishes`, its terms of one site
# added up: the compaction may leave parts of the identity on several sites, which cancel together
function zero_operator(c::CompactedOp)
    if isnothing(c.flux)
        return true
    elseif !(isnothing(c.block) || all(iszero, c.block.dims))
        return false
    end
    small = rounding_tol * c.norm
    total = c.constant
    for m in values(c.singles)
        t = tr(m) / size(m, 1)
        if normalized_norm(m - t * I) > small
            return false
        end
        total += t
    end
    return abs(total) ≤ small
end

"""
    addends(a)

the operators the placed operator `a` is the sum of, its coefficient left out, `a` itself when it
is no sum
"""
function addends(a::IndexedOp)
    s = scalararg(a)
    return s isa SumOp ? s.subs : [s]
end

"""
    blocked_product(fs, factor)

the product of the operators `fs`, `factor(f)` giving the compaction of the factor `f`, equal
factors in a row raised by squaring, see `power`
"""
function blocked_product(fs, factor)
    c = nothing
    k = 1
    while k ≤ length(fs)
        run = findfirst(f -> f ≠ fs[k], fs[k:end])
        n = isnothing(run) ? length(fs) - k + 1 : run - 1
        p = power(factor(fs[k]), n)
        c = isnothing(c) ? p : product(c, p)
        k += n
    end
    return c
end

"""
    add_part!(parts, c, coef)

add to `parts`, to be summed by `combined`, the operator compacted `c` times `coef`, unless it
vanishes, see `vanishes`: a product of definite fluxes that vanishes has none
"""
function add_part!(parts::Vector, c::CompactedOp, coef::Number)
    if !vanishes(c)
        push!(parts, (c, coef))
    end
    return parts
end

"""
    compacted_op(system, op, limits = Limits(); side = nothing)

the operator `op`, placed on sites, compacted on `system` and truncated by `limits`, see
`truncated_block`: from its terms when it develops, see `developed`, otherwise its sums and its
products composed from their parts, made the same way, the parts that develop compacted
together, the factors of a product multiplied, equal factors in a row by squaring, see `power`,
and all added in one reduction, see `combined`. With `side`, `:left` or `:right`, the
superoperator ``\\rho \\mapsto op\\,\\rho`` or ``\\rho \\mapsto \\rho\\,op^\\dagger``, see
`side_terms`, a product made of the sides of its factors in the same order on both sides,
``\\rho (AB)^\\dagger`` being ``(\\rho B^\\dagger) A^\\dagger``. Refused when it changes the
charges by no definite amount, see `FluxError`.
"""
function compacted_op(system::System, a::IndexedOp{IsOperator}, limits::Limits = Limits();
                      side::Union{Nothing, Symbol} = nothing)
    check_indices(system, a)
    g = gathered(system, a)
    return compacted_form(system, a, g, limits, side, developed(system, g))
end

"""
    checked_side(system, a, terms, side)

the terms of the operator `a` refused without definite flux, see `check_flux`, and for a `side`
those of its superoperator, see `side_terms`
"""
function checked_side(system::System, a, terms::Vector{Term}, side::Union{Nothing, Symbol})
    terms = check_flux(Pure, system, a, terms)
    return isnothing(side) ? terms : check_flux(Mixed, system, a, side_terms(side, terms))
end

# the operator `a`, gathered as `g`, compacted as `compacted_op` does, `ts` its terms when it
# develops, `nothing` otherwise
function compacted_form(system::System, a, g::IndexedOp{IsOperator}, limits::Limits,
                        side::Union{Nothing, Symbol}, ts::Union{Nothing, Vector{Term}})
    R = isnothing(side) ? Pure : Mixed
    if !isnothing(ts)
        return from_terms(R, system, a, checked_side(system, a, ts, side), limits)
    end
    # the side of the right takes the adjoint of the operator, and so of its coefficients
    coef(x) = side == :right ? conj(x) : x
    form(x) = compacted_form(system, x, x, Limits(), side, developed(system, x))
    s = scalararg(g)
    parts = Tuple{CompactedOp{R}, Number}[]
    if s isa ProdOp && is_charged(system)
        # a factor of no definite flux taken in its parts of each flux, see `sector_product`
        ps = [ flux_parts(system, f, side) for f in s.subs ]
        definite = [ length(p) == 1 for p in ps ]
        order, sign = flux_sunk(system, s.subs, definite)
        fs, ps = s.subs[order], ps[order]
        runs = flux_runs(system, R, i -> ps[i], definite[order], a)
        if !isnothing(runs)
            # a run of several factors keyed by its range, equal to no factor
            keys = [ isnothing(c) ? fs[first(r)] : r for (r, c) in runs ]
            made = Dict(k => (isnothing(c) ? last(only(ps[first(r)])) : c)
                        for (k, (r, c)) in zip(keys, runs))
            add_part!(parts, blocked_product(keys, k -> made[k]), sign * coef(scalarcoef(g)))
        end
    elseif s isa ProdOp
        add_part!(parts, blocked_product(s.subs, form), coef(scalarcoef(g)))
    elseif s isa SumOp
        dev = Term[]
        for x in s.subs
            t = developed(system, x)
            if isnothing(t)
                add_part!(parts, compacted_form(system, x, x, Limits(), side, t),
                          coef(scalarcoef(g)))
            else
                append!(dev, t)
            end
        end
        if !isempty(dev)
            add_part!(parts, from_terms(R, system, a, checked_side(system, a, reduced(dev), side)),
                      coef(scalarcoef(g)))
        end
    else
        error("$(obs_name(g)) develops into its terms, which compacted_form was not given")
    end
    return combined(system, parts, limits, a)
end

"""
    flux_groups(system, f)

the terms of the factor `f`, gathered, of a product on the charged `system`, grouped by their
flux as pairs `flux => terms`, those of rounding size next to the largest left out, see
`normalized_size`; `nothing` when it does not develop, see `developed`
"""
function flux_groups(system::System, f::IndexedOp{IsOperator})
    ts = developed(system, f)
    if isnothing(ts)
        return nothing
    end
    sizes = normalized_size.(ts)
    small = rounding_tol * maximum(sizes; init = 0.0)
    groups = Pair{QN, Vector{Term}}[]
    for (t, z) in zip(ts, sizes)
        if z ≤ small
            continue
        end
        q = term_flux(Pure, system, f, t)
        k = findfirst(p -> first(p) == q, groups)
        if isnothing(k)
            push!(groups, q => [t])
        else
            push!(last(groups[k]), t)
        end
    end
    return groups
end

"""
    flux_parts(system, f, side)

the factor `f`, gathered, of a product on the charged `system`, compacted as `compacted_op` does
with `side`, in its parts of definite flux, as pairs `flux => part`: its terms grouped by their
flux when it develops, see `flux_groups`; otherwise its compaction, of the one flux it must then
have
"""
function flux_parts(system::System, f::IndexedOp{IsOperator}, side::Union{Nothing, Symbol})
    R = isnothing(side) ? Pure : Mixed
    groups = flux_groups(system, f)
    if isnothing(groups)
        c = compacted_form(system, f, f, Limits(), side, nothing)
        return isnothing(c.flux) ? Pair{QN, CompactedOp{R}}[] : [c.flux => c]
    end
    return Pair{QN, CompactedOp{R}}[ q => from_terms(R, system, f, checked_side(system, f, g, side))
                                     for (q, g) in groups ]
end

"""
    sector_product(system, R, parts)

the product of factors given by their parts of definite flux, `parts` holding the pairs
`flux => part` of each, compacted on `system`, as pairs `flux => product` over the fluxes the
products reach: accumulated factor by factor, the products reaching one flux summed, see
`combined`, as `cancelling_products` does for the terms of no flux, a flux left out when its
sum vanishes, see `vanishes`.
A product of factors of no definite flux, as `X(1) * Swap(1, 2) * X(2)` conserving `N`, can
have one, the products of the other fluxes vanishing.
"""
function sector_product(system::System, ::Type{R}, parts::Vector) where R
    unit = CompactedOp{R}(system, 1.0, Dict{Int, Matrix}(), nothing, 1.0, 0.0, QN(), nothing)
    return foldl((acc, ps) -> sector_step(system, acc, ps), parts;
                 init = Pair{QN, CompactedOp{R}}[ QN() => unit ])
end

"""
the product `acc` of factors, as `sector_product` gives it, times the factor of parts `ps`
"""
function sector_step(system::System, acc::Vector, ps::Vector)
    next = empty(acc)
    for (q, x) in acc, (r, b) in ps
        y = product(x, b)
        if vanishes(y)
            continue
        end
        k = findfirst(p -> first(p) == q + r, next)
        if isnothing(k)
            push!(next, (q + r) => y)
        else
            next[k] = first(next[k]) => combined(system, [(last(next[k]), 1), (y, 1)])
        end
    end
    # a flux whose products cancel once summed
    return filter!(p -> !vanishes(last(p)), next)
end

"""
    flux_sunk(system, fs, definite)

the order of the factors `fs` of a product, gathered, and its sign, in which each factor of no
definite flux, `!definite[i]`, is moved right past the factors of definite flux that commute
with it, on other sites, up to the first that does not, so that its run, see `flux_runs`,
starts there rather than where `gathered` put it
"""
function flux_sunk(system::System, fs::Vector, definite::AbstractVector{Bool})
    order = collect(eachindex(fs))
    sign = 1
    for i in length(fs)-1:-1:1
        if definite[order[i]]
            continue
        end
        f = fs[order[i]]
        p = parity_on(system, f)
        j = i
        while j < length(fs) && definite[order[j + 1]]
            g = fs[order[j + 1]]
            q = parity_on(system, g)
            # a part of no definite parity does not commute with an odd one on other sites
            if !isdisjoint(sites_of(f), sites_of(g)) || (isnothing(p) && q ≠ 0) ||
               (isnothing(q) && p ≠ 0)
                break
            end
            if p == 1 && q == 1
                sign = -sign
            end
            order[j], order[j + 1] = order[j + 1], order[j]
            j += 1
        end
    end
    return order, sign
end

"""
    flux_runs(system, R, part, definite, a)

the factors of a product on the charged `system` cut into runs of definite flux, as pairs of a
range and its product, see `sector_product`: a factor of definite flux, `definite[i]`, alone, of
product `nothing`, and from a factor of several fluxes the shortest run whose product has one,
the factors given by their parts `part(i)`; the whole product when a run reaches its end
without one, the factors before it being able to cancel its other fluxes. `nothing` when a run
vanishes; refused when the whole product has no definite flux, `a` naming it.
"""
function flux_runs(system::System, ::Type{R}, part, definite::AbstractVector{Bool}, a) where R
    n = length(definite)
    runs = Tuple{UnitRange{Int}, Union{Nothing, CompactedOp{R}}}[]
    i = 1
    while i ≤ n
        if definite[i]
            push!(runs, (i:i, nothing))
            i += 1
            continue
        end
        acc, j = part(i), i
        while length(acc) > 1 && j < n
            j += 1
            acc = sector_step(system, acc, part(j))
        end
        if length(acc) > 1 && i > 1
            acc, i = sector_product(system, R, [ part(k) for k in 1:n ]), 1
            empty!(runs)
        end
        if isempty(acc)
            return nothing
        elseif length(acc) > 1
            flux_refusal(system, a, first.(acc))
        end
        push!(runs, (i:j, last(only(acc))))
        i = j + 1
    end
    return runs
end

"""
    whole_matrix(system, op)

the matrix of the operator `op`, placed on sites, on all the sites of `system`, see
`system_matrix`: from its terms when it develops, see `developed`, otherwise the sum or the
product of the matrices of its parts, made the same way, as `compacted_op` does
"""
function whole_matrix(system::System, a::IndexedOp{IsOperator})
    g = gathered(system, a)
    ts = developed(system, g)
    if !isnothing(ts)
        return system_matrix(Pure, system, ts)
    end
    s = scalararg(g)
    if s isa ProdOp
        return scalarcoef(g) * prod(f -> whole_matrix(system, f), s.subs)
    end
    return scalarcoef(g) * sum(x -> whole_matrix(system, x), s.subs)
end

"""
    matrix(op, system; max_dense)

the matrix of the operator `op`, placed on sites, on all the sites of `system`, the
Jordan-Wigner strings of its fermionic operators laid, on the basis of the product states
ordered as `kron` orders them, the first site varying the slowest, as `dense_state` and `Vector`
order them: the matrix an exact diagonalization of a small system checks a result against.

- `max_dense`: the number of elements beyond which the matrix is refused, `nothing` for no
  bound, by default `TensorMixedStates.dense_elements[]`, a matrix of 4096 × 4096 at first

# Examples

    eigvals(Hermitian(matrix(hamiltonian, System(10, Qubit()))))
"""
function matrix(a::IndexedOp{IsOperator}, system::System;
                max_dense::Union{Nothing, Int} = dense_elements[])
    check_indices(system, a)
    d = prod(float(dim(s)) for s in system.sites)
    check_elements(d^2, "the matrix of $(obs_name(a)) on $(length(system)) sites", max_dense)
    # charges play no part in a matrix, which an operator of no definite charge has as well
    return whole_matrix(weaken(system, ()), a)
end

"""
    developed_count(system, k)

the number of terms of the placed operator `k` on `system`, see `developed`, as a `Float64`, `Inf`
when it does not develop
"""
function developed_count(system::System, k::IndexedOp{IsOperator})
    ts = developed(system, gathered(system, k))
    return isnothing(ts) ? Inf : float(length(ts))
end

"""
    gate_operator(a)

the operator `k` placed on sites of the channel `a` when it is `Gate(k)`, a gate placed on sites
included, `nothing` otherwise
"""
function gate_operator(a::IndexedOp)
    s = scalararg(a)
    if s isa Gate{Indexed}
        return s.arg
    elseif s isa AtIndex && s.op isa Gate
        return s.op.arg(s.index...)
    end
    return nothing
end

"""
    channel_factors(a)

the factors of the channel or the generator `a`, its coefficient left out, those of the
identity dropped, and each run of gates as the product of their operators, a gate of a product
being the product of the gates: an operator stands for its gate
"""
function channel_factors(a::IndexedOp)
    fs = IndexedOp[]
    for x in prodsubs(a)
        k = gate_operator(x)
        if x isa IdentityOp
            continue
        elseif isnothing(k)
            push!(fs, x)
        elseif !isempty(fs) && last(fs) isa IndexedOp{IsOperator}
            fs[end] = last(fs) * k
        else
            push!(fs, k)
        end
    end
    return fs
end

"""
    super_by_blocks(system, a)

whether the superoperator `a`, placed on sites, is better made of the sides of its operators on
`system`, see `compacted_super`: a gate or a dissipator of an operator of more than two terms or
that does not develop, see `developed`, an evolver of one that does not develop, or a product of
channels whose terms would outnumber those of its factors together, a gate of `k` having the
square of the terms of `k`, see `gate_operator`, and a gate of an operator that does not develop
making it so
"""
function super_by_blocks(system::System, a::IndexedOp)
    s = scalararg(a)
    if s isa Union{Gate{Indexed}, Dissipator{Indexed}}
        return s.arg isa IndexedOp{IsOperator} && developed_count(system, s.arg) > 2
    elseif s isa Evolver{Indexed}
        return isinf(developed_count(system, s.arg))
    elseif s isa ProdOp
        ks = gate_operator.(s.subs)
        counts = [ isnothing(k) ? 1.0 : developed_count(system, k)^2 for k in ks ]
        return any(isinf, counts) || prod(counts) > sum(counts)
    end
    return false
end

"""
    compacted_super(system, a, limits = Limits())

the superoperator `a`, a channel or a generator placed on sites, compacted on `system` and
truncated by `limits`, see `truncated_block`: from its terms, see `lower`, but for what is better
made of the sides of its operators, see `super_by_blocks` and `compacted_op`, multiplied, the
adjoint of a side being the side of the adjoint. The evolver of `K` is ``K\\rho + \\rho
K^\\dagger``, its gate ``K\\rho K^\\dagger``, the dissipator of `L` ``L\\rho L^\\dagger -
(L^\\dagger L\\rho + \\rho L^\\dagger L)/2``, and a product of channels that of their compactions,
a run of gates being the gate of the product of their operators, see `channel_factors`.
"""
function compacted_super(system::System, a::IndexedOp, limits::Limits = Limits())
    check_indices(system, a)
    c = scalarcoef(a)
    summands = addends(a)
    blocks = [ super_by_blocks(system, x) for x in summands ]
    if !any(blocks)
        return from_terms(Mixed, system, a, lower(system, a), limits)
    end
    parts = Tuple{CompactedOp{Mixed}, Number}[]
    rest = summands[.!blocks]
    if !isempty(rest)
        add_part!(parts, compacted_super(system, SumOp(rest)), c)
    end
    for x in summands[blocks]
        y, k = scalararg(x), c * scalarcoef(x)
        if y isa ProdOp
            # a run of gates as the gate of the product of their operators, see
            # `channel_factors`, whose flux can be definite where theirs are not
            sides(K) = product(compacted_op(system, K; side = :left),
                               compacted_op(system, K; side = :right))
            factor(f) = f isa IndexedOp{IsOperator} ? sides(f) : compacted_super(system, f)
            add_part!(parts, blocked_product(channel_factors(y), factor), k)
            continue
        end
        l, r = compacted_op(system, y.arg; side = :left), compacted_op(system, y.arg; side = :right)
        if y isa Evolver
            add_part!(add_part!(parts, l, k), r, k)
            continue
        end
        add_part!(parts, product(l, r), k)
        if y isa Dissipator
            add_part!(parts, product(l', l), -k / 2)
            add_part!(parts, product(r', r), -k / 2)
        end
    end
    return combined(system, parts, limits, a)
end
