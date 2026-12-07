# Prepared states: those written as an exact MPS, GHZ, Dicke, W and AKLT states, the fully
# mixed state of a sector, states from their MPS tensors, dense vector or density matrix,
# superpositions and mixtures; and those built by applying gates to a product state, graph
# states, dimer states, Slater determinants and Fermi seas, with the graphs they are built on.

# a site holding a fermion beside a level of its own, which its annihilation operator leaves
# alone: two states have no fermion, and no single vacuum
struct Doubled <: AbstractSite end

TensorMixedStates.dim(::Doubled) = 4

TensorMixedStates.fermion_parities(::Doubled) = (0, 1, 0, 1)

@def_operators Doubled [ Cd = [0. 1. 0. 0. ; 0. 0. 0. 0. ; 0. 0. 0. 1. ; 0. 0. 0. 0.] ]

TensorMixedStates.fermion_species(::Doubled) = (Cd,)

@testset "GHZ states" begin
    g = ghz_state(System(6, Qubit()), "Up", "Dn")
    @test maxlinkdim(g) == 2
    @test dense_vector(g) ≈ [ k == 1 || k == 64 ? 1 / sqrt(2) : 0 for k in 1:64 ]
    @test expect(g, prod(X(i) for i in 1:6)) ≈ 1
    @test real(expect(ghz_state(System(1, Qubit()), "Up", "Dn"), X(1))) ≈ 1
    @test norm(ghz_state(System(5, Qudit(3)), "0", "1", "2")) ≈ 1
    # electrons of either spin, which conserving their number allows, both product states having
    # the same, but not up and down qubits counted by N
    @test expect(ghz_state(System(4, Electron(conserve = Ntot)), "Up", "Dn"), Sz(1) * Sz(4)) ≈ 0.25
    @test_throws "no definite charge" ghz_state(System(4, Qubit(conserve = N)), "Up", "Dn")
    @test_throws "one local state at least" ghz_state(System(4, Qubit()))
end

@testset "States from the tensors of their MPS and from their dense vector" begin
    # the cluster state, against the graph state of a chain
    A = zeros(2, 2, 2)
    for l in 1:2, s in 1:2
        A[l, s, s] = l == s == 2 ? -1 : 1
    end
    c = mps_state(System(6, Qubit()), [ A[1:1, :, :], fill(A, 4)..., sum(A; dims = 3) ])
    @test maxlinkdim(c) == 2
    @test abs(LA.dot(dense_vector(c), dense_vector(graph_state(System(6, Qubit()), line_graph(6))))) ≈ 1
    @test_throws "3 tensors cannot" mps_state(System(4, Qubit()),
                                              [A[1:1, :, :], A, sum(A; dims = 3)])
    @test_throws "left dimension of 2 where 1" mps_state(System(2, Qubit()), [A, sum(A; dims = 3)])
    @test_throws "right dimension of 2" mps_state(System(2, Qubit()), [A[1:1, :, :], A])
    @test_throws "3 states for a site of dimension 2" mps_state(System(2, Qubit()),
                                                                [zeros(1, 3, 1), zeros(1, 2, 1)])
    # on a charged system, an amplitude of another charge left by rounding is dropped, as
    # dense_state drops it, and a real one refused
    q2 = System(2, Qubit(conserve = N))
    up, dn = reshape([1., 0.], 1, 2, 1), reshape([0., 1.], 1, 2, 1)
    @test dense_vector(mps_state(q2, [reshape([1., 1e-17], 1, 2, 1), dn])) ≈ [0, 1, 0, 0]
    @test_throws "no definite charge" mps_state(q2, [reshape([1., 1e-12], 1, 2, 1), dn])
    @test dense_vector(mps_state(q2, [up, dn])) ≈ [0, 1, 0, 0]
    # a pure state, and one of definite charge on fermions conserving it
    ψ = [ sin(3k) + im * cos(5k) for k in 1:32 ]
    @test dense_vector(dense_state(System(5, Qubit()), ψ)) ≈ ψ / LA.norm(ψ)
    φ = [ count_ones(b) == 2 ? sin(3b) : 0. for b in 0:15 ]
    dc = dense_state(System(4, Fermion(conserve = N)), φ)
    @test sum(expect1(dc, N)) ≈ 2
    @test dense_vector(dc) ≈ φ / LA.norm(φ)
    # and back, the vector of a state, not normalized, on which matrix(op, system) acts
    @test Vector(dense_state(System(5, Qubit()), ψ)) ≈ ψ / LA.norm(ψ)
    @test Vector(2 * dc) ≈ 2φ / LA.norm(φ)
    v = Vector(dc)
    @test v' * matrix(dag(C)(1) * C(3), dc.system) * v ≈ expect(dc, dag(C)(1) * C(3))
    @test_throws "has 25000000 elements, beyond max_dense = 16777216" Vector(
        State{Pure}(System(2, Boson(5000)), "0"))
    @test_throws "has 16 elements, beyond max_dense = 8" Vector(dc; max_dense = 8)
    @test maxlinkdim(dense_state(System(8, Qubit()), kron(fill([1., 1.], 8)...))) == 1
    @test_throws "no definite charge" dense_state(System(4, Fermion(conserve = N)), ones(16))
    @test_throws "cannot be a state of 16" dense_state(System(4, Qubit()), ones(8))
    # a density matrix, against the expectations it gives
    M = [ sin(k + 2l) + im * cos(3k - l) for k in 1:8, l in 1:8 ]
    ρ = M * M' / LA.tr(M * M')
    m = dense_state(System(3, Qubit()), ρ)
    z, x, id = [1 0 ; 0 -1], [0 1 ; 1 0], [1 0 ; 0 1]
    @test expect(m, Z(1) * Z(3)) ≈ real(LA.tr(ρ * kron(z, id, z)))
    @test expect(m, X(2) * Z(3)) ≈ real(LA.tr(ρ * kron(id, x, z)))
    @test purity(m) ≈ real(LA.tr(ρ * ρ))
    # on fermions, a coherence within a sector, under weak and strong conservations: the hop
    # c†₁c₂, written with its string, F on site 1
    ρf = [ 0 0 0 0 ; 0 0.5 0.3im 0 ; 0 -0.3im 0.5 0 ; 0 0 0 0 ]
    cm, fm, im2 = [0. 1. ; 0. 0.], [1. 0. ; 0. -1.], [1. 0. ; 0. 1.]
    hop = kron(cm', im2) * kron(fm, cm)
    for site in (Fermion(conserve = N), Fermion(conserve = TMS.strong(N)))
        mf = dense_state(System(2, site), ρf)
        @test expect(mf, dag(C)(1) * C(2)) ≈ LA.tr(ρf * hop)
    end
    @test_throws "no definite charge" dense_state(System(2, Fermion(conserve = N)), ones(4, 4))
    @test_throws "size (4, 4) cannot" dense_state(System(3, Qubit()), ones(4, 4))
end

@testset "Superpositions and mixtures of product states" begin
    up, dn = [1., 0.], [0., 1.]
    s = superposition(System(4, Qubit()), [1 => ["Up", "Dn", "Up", "Dn"],
                                           -1 => ["Dn", "Up", "Dn", "Up"], 0.5im => "+"])
    ref = kron(up, dn, up, dn) - kron(dn, up, dn, up) + 0.5im * kron(fill([1., 1.] / sqrt(2), 4)...)
    @test abs(LA.dot(dense_vector(s), ref / norm(ref))) ≈ 1
    @test maxlinkdim(s) == 3
    # on charged sites, the terms of the same charge
    sc = superposition(System(4, Fermion(conserve = N)),
                       [1 => ["Occ", "Emp", "Occ", "Emp"], 2 => ["Emp", "Occ", "Emp", "Occ"]])
    @test expect(sc, N(1)) ≈ 0.2
    @test_throws "no definite charge" superposition(System(4, Fermion(conserve = N)),
                                                    [1 => "Occ", 1 => "Emp"])
    # a term of zero coefficient has no channel and no say in the charge
    @test maxlinkdim(superposition(System(4, Qubit()), [1 => "Up", 0 => "Dn"])) == 1
    @test expect(superposition(System(4, Fermion(conserve = N)), [1 => "Occ", 0 => "Emp"]),
                 N(1)) ≈ 1
    # normalized once truncated, as they say: they were normalized before
    terms = [1 => ["Up", "Dn", "Up", "Dn"], 0.8 => ["Dn", "Up", "Dn", "Up"],
             0.3 => ["Up", "Up", "Dn", "Dn"]]
    @test norm(superposition(System(4, Qubit()), terms; limits = Limits(maxdim = 1))) ≈ 1
    @test trace(mixture(System(4, Qubit()), [ abs(c) => s for (c, s) in terms ];
                        limits = Limits(maxdim = 1))) ≈ 1
    @test_throws "a nonzero term" superposition(System(4, Qubit()), [0 => "Up", 0 => "Dn"])
    @test_throws "a nonzero term" mixture(System(4, Qubit()), [0 => "Up"])
    @test_throws "cannot be one of 4 sites" superposition(System(4, Qubit()),
                                                          [1 => "Up", 0 => ["Dn"]])
    alternate = [ k => isodd(k) ? "Up" : "Dn" for k in 1:10 ]
    @test maxlinkdim(superposition(System(8, Qubit()), alternate; limits = Limits(maxdim = 1))) == 1
    # a classical ensemble of two Néel states, and one of mixed local states
    m = mixture(System(4, Qubit()),
                [0.5 => ["Up", "Dn", "Up", "Dn"], 0.5 => ["Dn", "Up", "Dn", "Up"]])
    @test purity(m) ≈ 0.5
    @test expect(m, Z(1) * Z(2)) ≈ -1
    mm = mixture(System(2, Qubit()), [1 => ["FullyMixed", "Up"], 3 => [[0.5 0.5 ; 0.5 0.5], "Dn"]])
    @test expect(mm, Z(2)) ≈ -0.5
    @test expect(mm, X(1)) ≈ 0.75
    @test_throws "real and not negative" mixture(System(2, Qubit()), [-1 => "Up"])
end

@testset "Mixture and FullyMixed descriptions" begin
    strong = TMS.strong
    same(a, b) = norm(a - b) < 1e-12
    sys = System(4, Qubit())
    terms = [0.5 => ["Up", "Dn", "Up", "Dn"], 0.25 => ["Dn", "Up", "Dn", "Up"], 0 => "+"]
    @test same(State{Mixed}(sys, Mixture(terms)), mixture(sys, terms))
    # terms of different charges, which a weak conservation holds
    fsys = System(4, Fermion(conserve = N))
    fterms = [1 => ["Occ", "Emp", "Occ", "Emp"], 2 => ["Emp", "Emp", "Occ", "Occ"], 1 => "Emp"]
    @test same(State{Mixed}(fsys, Mixture(fterms)), mixture(fsys, fterms))
    # a pure state takes a single term of nonzero weight, normalized as the mixed one
    one = [0 => "Dn", 3 => ["Up", "Dn", "Up", "Dn"]]
    ψ = State{Pure}(sys, Mixture(one))
    @test abs(inner(ψ, State{Pure}(sys, ["Up", "Dn", "Up", "Dn"]))) ≈ 1
    @test same(mix(ψ), State{Mixed}(sys, Mixture(one)))
    @test same(mix(State{Pure}(sys, Mixture([2 => [1, 1]]))), State{Mixed}(sys, Mixture([2 => [1, 1]])))
    @test expect(State{Pure}(fsys, Mixture([1 => ["Occ", "Emp", "Occ", "Emp"]])), N(1)) ≈ 1
    # the local states read as the mixed state reads them, and kept as given
    v = Mixture([1 => view(["Up", "Dn", "Up", "Dn"], 1:4)])
    @test same(mix(State{Pure}(sys, v)), State{Mixed}(sys, v))
    given = [1 => "Up"]
    m = Mixture(given)
    given[1] = -1 => "Dn"
    @test expect(State{Pure}(sys, m), Z(1)) ≈ 1
    @test_throws "a single term of nonzero weight" State{Pure}(sys, Mixture(terms))
    @test_throws "a single term of nonzero weight" State{Pure}(sys, Mixture([0 => "Up"]))
    @test_throws "which a pure state cannot take" State{Pure}(sys, Mixture([1 => "FullyMixed"]))
    @test_throws "real and not negative" Mixture([-1 => "Up"])
    @test_throws "purification of a product state" random_state(Mixed, sys, Mixture(terms), 4)
    @test_throws "purification of a product state" random_state(Mixed, sys, FullyMixed(Z => 0), 4)
    for site in (Fermion(), Fermion(conserve = N), Fermion(conserve = strong(N)))
        s = System(6, site)
        @test same(State{Mixed}(s, FullyMixed(N => 2)), fully_mixed(s, N => 2))
        @test_throws "not pure" State{Pure}(s, FullyMixed(N => 2))
    end
    @test same(State{Mixed}(sys, FullyMixed()), State{Mixed}(sys, "FullyMixed"))
    ssys = System(4, Fermion(conserve = strong(N)))
    @test_throws "spreads over several charges of strong(N)" State{Mixed}(ssys, FullyMixed())
    # a single site
    s1 = System(1, Qubit())
    @test same(State{Mixed}(s1, Mixture([1 => "Up", 1 => "Dn"])), State{Mixed}(s1, "FullyMixed"))
    @test same(State{Mixed}(s1, FullyMixed(Z => 1)), State{Mixed}(s1, "Up"))
end

@testset "Dicke and W states" begin
    d = dicke_state(System(5, Qubit()), 2, "Up", "Dn")
    @test maxlinkdim(d) == 3
    @test dense_vector(d) ≈ [ count_ones(b) == 2 ? 1 / sqrt(10) : 0. for b in 0:31 ]
    # every product state of a Dicke state has the same charge
    dc = dicke_state(System(8, Qubit(conserve = N)), 4, "Up", "Dn")
    @test sum(expect1(dc, N)) ≈ 4
    @test expect1(w_state(System(6, Qubit()), "Up", "Dn"), Z) ≈ fill(2 / 3, 6)
    @test expect1(dicke_state(System(3, Qubit()), 0, "Up", "Dn"), Z) ≈ [1, 1, 1]
    @test expect1(dicke_state(System(3, Qubit()), 3, "Up", "Dn"), Z) ≈ [-1, -1, -1]
    @test_throws "do not fit on 3 sites" dicke_state(System(3, Qubit()), 4, "Up", "Dn")
    # a wave packet of one excitation, a site of zero amplitude included
    up, dn = [1., 0.], [0., 1.]
    φ = [1, 2im, 0, -1]
    w = w_state(System(4, Qubit()), "Up", "Dn", φ)
    ref = sum(φ[j] * kron([ k == j ? dn : up for k in 1:4 ]...) for j in 1:4)
    @test dense_vector(w) ≈ ref / LA.norm(ref)
    @test maxlinkdim(w) == 2
    @test sum(expect1(w_state(System(6, Qubit(conserve = N)), "Up", "Dn", 1:6), Z)) ≈ 4
    # a first amplitude zero leaves a link state that no element reaches, whose charge, any,
    # was checked against the elements leaving it, which multiply that zero
    @test expect1(w_state(System(3, Qubit(conserve = N)), "Up", "Dn", [0, 1, 1]), N) ≈ [0, 0.5, 0.5]
    # amplitudes real on some sites and complex on others gave tensors of two element types
    @test expect1(w_state(System(3, Qubit()), "Up", "Dn", Number[1, 1im, 1]), N) ≈ fill(1 / 3, 3)
    @test_throws "a nonzero amplitude" w_state(System(3, Qubit()), "Up", "Dn", zeros(3))
    @test_throws "2 amplitudes for 3 sites" w_state(System(3, Qubit()), "Up", "Dn", [1, 1])
end

@testset "AKLT states" begin
    # an exact ground state whatever the virtual spins at the ends, which set the total Sz
    n = 10
    ss(i) = Sz(i) * Sz(i+1) + (Sp(i) * Sm(i+1) + Sm(i) * Sp(i+1)) / 2
    h = sum(ss(i) + ss(i) * ss(i) / 3 for i in 1:n-1)
    for site in (Spin(1), Spin(1, conserve = Sz)), (l, r, sz) in (("Up", "Up", 0), ("Up", "Dn", 1))
        a = aklt_state(System(n, site); left = l, right = r)
        @test maxlinkdim(a) == 2
        @test expect(a, h) ≈ -2 * (n - 1) / 3
        @test variance(a, h) ≈ 0 atol = 1e-10
        @test sum(expect1(a, Sz)) ≈ sz atol = 1e-12
    end
    # a complex edge beside the real bulk gave tensors of two element types
    @test expect(aklt_state(System(n, Spin(1)); left = [0.6, 0.8im]), h) ≈ -2 * (n - 1) / 3
    @test_throws "a chain of spins one" aklt_state(System(3, Qubit()))
    # the edges are pure states of a spin one half, as Spin(1/2) names them, where "1/2" failed
    # with no method of zero(Any)
    for (l, r) in (("1/2", "-1/2"), ("↑", "↓"), ("X1/2", [0, 1]))
        @test expect(aklt_state(System(n, Spin(1)); left = l, right = r), h) ≈ -2 * (n - 1) / 3
    end
    @test sum(expect1(aklt_state(System(n, Spin(1)); right = "-1/2"), Sz)) ≈ 1 atol = 1e-12
    @test_throws "aklt_state takes pure states for its free spins one half" aklt_state(
        System(n, Spin(1)); left = "FullyMixed")
    @test_throws "state up is not defined" aklt_state(System(n, Spin(1)); left = "up")
end

@testset "The AKLT hamiltonian as a sum of projectors" begin
    # P2 projects two spins one on their total spin 2, which the AKLT state holds on no pair.
    # named takes no site: the projector is read on the sites it is placed on
    n = 6
    P2 = named(Proj(Sx ⊗ Sx + Sy ⊗ Sy + Sz ⊗ Sz => 1), "P2")
    h = sum(P2(i, i + 1) for i in 1:n-1)
    a = aklt_state(System(n, Spin(1)); left = "Up", right = "Up")
    @test real(expect(a, h)) ≈ 0 atol = 1e-12
    # Hermitian as a whole, its terms compacted alone keeping channels: a real value
    @test expect(a, h) isa Real
    e, _ = ground_state(h, random_state(Pure, System(n, Spin(1)), 8); algo = Dmrg(nsweeps = 10),
                        limits = Limits(maxdim = 30))
    @test e ≈ 0 atol = 1e-10
end

@testset "A Hermitian matrix perturbed at the level of rounding stays Hermitian" begin
    # Q + εH, H real symmetric, is exactly Hermitian: its sum minus its adjoint, compacted, left
    # channels of rounding size on bf8a9abc in 5 of these 9 cases, a complex value and a refusal;
    # ε stays a decade below rounding_tol, where the decisions would depend on the draw
    n = 6
    sys = System(n, Spin(1))
    m = matrix(Proj(Sx ⊗ Sx + Sy ⊗ Sy + Sz ⊗ Sz => 1), Spin(1), Spin(1))
    a = aklt_state(sys; left = "Up", right = "Up")
    rng = Xoshiro(20261207)
    for ε in (1e-16, 1e-15, 1e-14), _ in 1:3
        g = randn(rng, size(m)...)
        q = Operator{2}("Q", m + ε * (g + g') / LA.norm(g + g'))
        h = sum(q(i, i + 1) for i in 1:n-1)
        @test expect(a, h) isa Real
        e, _ = ground_state(h, random_state(Pure, sys, 4; rng); algo = Dmrg(nsweeps = 1))
        @test e isa Real
    end
end

@testset "A sum of operators Hermitian as their matrices is Hermitian" begin
    # P2 + εH has singular values split by ε in its split into operators of one site, whose
    # factors are known to rounding only over that gap: the terms of its sum minus its adjoint
    # did not cancel, and expect gave a complex value on bf8a9abc for ε from 1e-10 to 1e-2
    n = 6
    sys = System(n, Spin(1))
    m = matrix(Proj(Sx ⊗ Sx + Sy ⊗ Sy + Sz ⊗ Sz => 1), Spin(1), Spin(1))
    a = aklt_state(sys; left = "Up", right = "Up")
    rng = Xoshiro(20261208)
    for ε in (1e-10, 1e-5, 1e-2)
        g = randn(rng, 9, 9)
        q = Operator{2}("Q", m + ε * (g + g') / LA.norm(g + g'))
        @test expect(a, sum(q(i, i + 1) for i in 1:n-1)) isa Real
        @test expect(a, q(2, 3)) isa Real
        @test expect(a, 0.5 * q(2, 3) - 2 * q(4, 5)) isa Real
        @test expect(a, -im * q(2, 3)) isa Complex
    end
    # not Hermitian as a matrix, or on fermions with a string between its sites
    g = randn(Xoshiro(20261209), ComplexF64, 9, 9)
    @test expect(a, Operator{2}("G", g)(2, 3)) isa Complex
    f = random_state(Pure, System(4, Fermion()), 4; rng = Xoshiro(20261210))
    c = C ⊗ dag(C)
    hop = Operator{2}("Hop", matrix(c + dag(c), Fermion(), Fermion()))
    @test expect(f, hop(1, 4)) isa Real
    @test expect(f, hop(1, 4)) ≈ expect(f, (c + dag(c))(1, 4))
end

@testset "Fully mixed states of a sector" begin
    strong = TMS.strong
    # the projector on the sector over its dimension, whatever the sites conserve
    n, m = 6, 2
    for site in (Fermion(), Fermion(conserve = N), Fermion(conserve = strong(N)))
        ρ = fully_mixed(System(n, site), N => m)
        @test trace(ρ) ≈ 1
        @test purity(ρ) ≈ 1 / binomial(n, m)
        @test expect(ρ, N(2)) ≈ m / n
        @test expect(ρ, N(1) * N(4)) ≈ m * (m - 1) / (n * (n - 1))
        @test maxlinkdim(ρ) == m + 1
    end
    # two quantities, the second a half integer, under a strong conservation: 36 states of four
    # electrons on four sites with no magnetization
    ρ = fully_mixed(System(4, Electron(conserve = (strong(Ntot), 2Sz))), Ntot => 4, Sz => 0)
    @test purity(ρ) ≈ 1 / 36
    @test trace(ρ) ≈ 1
    @test sum(expect1(ρ, Sz)) ≈ 0 atol = 1e-12
    # the canonical thermal state of fermions hopping, which thermalize reaches from it
    n, m, β = 4, 2, 0.9
    h = -sum(dag(C)(i) * C(i+1) + dag(C)(i+1) * C(i) for i in 1:n-1) + 0.4 * N(1)
    c(j) = jw_placed(System(n, Fermion()), j, matrix(C, Fermion()))
    dense = -sum(c(i)' * c(i+1) + c(i+1)' * c(i) for i in 1:n-1) + 0.4 * c(1)' * c(1)
    sector = LA.Diagonal(Float64.(round.(LA.diag(sum(c(i)' * c(i) for i in 1:n))) .== m))
    g = exp(-β * dense) * sector
    for site in (Fermion(conserve = N), Fermion(conserve = strong(N)))
        _, ρ = thermalize(h, β, fully_mixed(System(n, site), N => m); nsteps = 18,
                          limits = Limits(cutoff = 1e-14, maxdim = 64))
        @test real(expect(ρ, h)) ≈ LA.tr(g * dense) / LA.tr(g) atol = 1e-5
    end

    @test_throws "no basis state of the system has N = 5" fully_mixed(System(4, Fermion()), N => 5)
    @test_throws "not diagonal" fully_mixed(System(4, Qubit()), X => 2)
    @test_throws "does not fix the charges" fully_mixed(
        System(4, Electron(conserve = (strong(Ntot), 2Sz))), Sz => 0)
end

@testset "Graph utilities" begin
    @test line_graph(4) == [(1, 2), (2, 3), (3, 4)]
    @test circle_graph(4) == [(1, 2), (2, 3), (3, 4), (4, 1)]
    @test circle_graph(2) == [(1, 2), (2, 1)]
    @test_throws "a ring has two vertices at least" circle_graph(1)
    @test complete_graph(4) == [(1, 2), (1, 3), (1, 4), (2, 3), (2, 4), (3, 4)]
    @test graph_base_size(circle_graph(7)) == 7
    # a graph without edges, which a reduction over nothing refused
    @test graph_base_size(line_graph(1)) == graph_base_size(complete_graph(1)) == 0
    # the snake runs down the columns: 1 4 5 on the first row, 2 3 6 on the second
    @test square_lattice(3, 2) == [(1, 2), (3, 4), (5, 6), (1, 4), (2, 3), (4, 5), (3, 6)]
    @test square_lattice(3) == square_lattice(3, 3)
    for (nx, ny) in [(2, 2), (3, 2), (4, 3), (10, 3), (1, 5), (5, 1)]
        g = square_lattice(nx, ny)
        @test graph_base_size(g) == nx * ny
        @test length(g) == ny * (nx - 1) + nx * (ny - 1)
        @test allunique(g)
        # this is what the snake buys: no bond spans more than 2ny - 1 sites, whatever
        # the length of the lattice along x
        @test maximum(abs(b - a) for (a, b) in g) ≤ max(1, 2ny - 1)
    end

    # periodic conditions: the bonds closing a direction come after the others, twice for a
    # direction of length 2, as in circle_graph. A cylinder keeps the bound on the bonds, and on
    # a torus every site has four neighbours
    @test square_lattice(3, 2; yperiodic = true) ==
          [square_lattice(3, 2) ; [(1, 2), (3, 4), (5, 6)]]
    @test square_lattice(2, 3; xperiodic = true) ==
          [square_lattice(2, 3) ; [(1, 6), (2, 5), (3, 4)]]
    @test square_lattice(3; yperiodic = true) == square_lattice(3, 3; yperiodic = true)
    for (nx, ny) in [(3, 3), (4, 3), (5, 4)]
        cylinder = square_lattice(nx, ny; yperiodic = true)
        @test length(cylinder) == length(square_lattice(nx, ny)) + nx && allunique(cylinder)
        @test maximum(abs(b - a) for (a, b) in cylinder) ≤ 2ny - 1
        torus = square_lattice(nx, ny; xperiodic = true, yperiodic = true)
        @test length(torus) == 2nx * ny && allunique(torus)
        @test all(k -> count(e -> k in e, torus) == 4, 1:nx * ny)
    end
    @test_throws "a ring has two vertices at least" square_lattice(1, 3; xperiodic = true)
    @test_throws "a ring has two vertices at least" square_lattice(3, 1; yperiodic = true)
end

@testset "Graph states" begin
    # the graph state of the complete graph of 4 vertices, pure and mixed: no Pauli of one site
    # has a value, its stabilizers have 1, and so does every Y Y
    ψ = graph_state(System(4, Qubit()), complete_graph(4))
    for s in (ψ, mix(ψ))
        for a in (X, Y, Z)
            @test expect1(s, a) ≈ zeros(4) atol = 1e-12
        end
        @test expect(s, X(1) * Z(2) * Z(3) * Z(4)) ≈ 1
        @test expect2(s, (Y, Y)) ≈ ones(4, 4)
    end
    # beside sites conserving something, its qubits conserving nothing, the sites in no edge
    # taking the states others gives them
    sys = System([Qubit(), Qubit(), Qubit(), Fermion(conserve = N), Fermion(conserve = N)])
    g = graph_state(sys, [(1, 2), (2, 3)]; others = ["Occ", "Emp"])
    @test expect(g, X(1) * Z(2)) ≈ 1
    @test expect(g, Z(1) * X(2) * Z(3)) ≈ 1
    @test expect1(g, N)[4:5] ≈ [1, 0]
    # a qubit in no edge, an isolated vertex, in "+", and a graph of no edge, a product state
    s3 = System(3, Qubit())
    @test expect(graph_state(s3, [(1, 2)]; others = "+"), X(3) * X(1) * Z(2)) ≈ 1
    @test expect(graph_state(s3, Tuple{Int, Int}[]; others = "+"), X(1) * X(2) * X(3)) ≈ 1
    @test_throws "site 3 is in no edge: give its state with others" graph_state(s3, [(1, 2)])
    @test_throws "reaches beyond the 3 sites" graph_state(s3, [(1, 4)])
    # a graph state has no definite charge
    @test_throws "spreads over several charges of N" graph_state(System(2, Qubit(conserve = N)),
                                                                [(1, 2)])
end

@testset "Slater determinants and Fermi seas" begin
    orth(n, m) = Matrix(LA.qr(randn(ComplexF64, n, m)).Q)[:, 1:m]

    # the amplitude of each configuration is the determinant of the orbitals on its sites, in
    # the order of the Jordan-Wigner convention, up to a global phase
    n, m = 6, 3
    Φ = orth(n, m)
    d = zeros(ComplexF64, 2^n)
    for b in 0:2^n-1
        occ = [ (b >> (n - k)) & 1 for k in 1:n ]
        if sum(occ) == m
            d[b + 1] = LA.det(Φ[findall(==(1), occ), :])
        end
    end
    @test abs(LA.dot(d / LA.norm(d), dense_vector(slater_state(System(n, Fermion()), Φ)))) ≈ 1

    # the correlations, on sites conserving the number of fermions, and Wick's theorem
    n, m = 8, 3
    Φ = orth(n, m)
    ψ = slater_state(System(n, Fermion(conserve = N)), Φ)
    Λ = conj(Φ) * transpose(Φ)
    @test expect2(ψ, (dag(C), C)) ≈ Λ atol = 1e-10
    @test [ expect(ψ, N(i) * N(j)) for i in 1:n for j in 1:n if i ≠ j ] ≈
          [ Λ[i, i] * Λ[j, j] - Λ[i, j] * Λ[j, i] for i in 1:n for j in 1:n if i ≠ j ] atol = 1e-10

    # electrons, a matrix of orbitals per spin, under a strong conservation
    up, dn = orth(5, 2), orth(5, 3)
    ψ = slater_state(System(5, Electron(conserve = (TMS.strong(Ntot), 2Sz))), up, dn)
    @test expect2(ψ, (dag(Cup), Cup)) ≈ conj(up) * transpose(up) atol = 1e-10
    @test expect2(ψ, (dag(Cdn), Cdn)) ≈ conj(dn) * transpose(dn) atol = 1e-10

    # the Fermi sea of a hamiltonian written in several ways, with a potential, a constant and a
    # flux through a ring: its energy is the sum of the lowest levels
    n, m = 12, 5
    flux = exp(0.4im)
    H = -sum((dag(C) ⊗ C)(i, i+1) for i in 1:n-1) + sum(C(i) * dag(C)(i+1) for i in 1:n-1) +
        0.3 * N(4) + 2 * Id(1) - flux * dag(C)(n) * C(1) - conj(flux) * dag(C)(1) * C(n)
    h = zeros(ComplexF64, n, n)
    for i in 1:n-1
        h[i, i+1] = h[i+1, i] = -1
    end
    h[4, 4] = 0.3
    h[n, 1], h[1, n] = -flux, -conj(flux)
    ψ = fermi_sea(System(n, Fermion()), H, m)
    @test real(expect(ψ, H)) ≈ 2 + sum(LA.eigvals(LA.Hermitian(h))[1:m]) atol = 1e-9
    @test sum(real(expect1(ψ, N))) ≈ m
    hop(c, k) = -sum(dag(c)(i) * c(i + 1) + dag(c)(i + 1) * c(i) for i in 1:k-1)
    he = hop(Cup, 6) + 0.5 * hop(Cdn, 6)
    ψ = fermi_sea(System(6, Electron(conserve = (Ntot, 2Sz))), he, 3, 1)
    ε = LA.eigvals([ abs(i - j) == 1 ? -1. : 0. for i in 1:6, j in 1:6 ])
    @test real(expect(ψ, he)) ≈ sum(ε[1:3]) + 0.5 * ε[1] atol = 1e-9

    # a level filled in part has no single ground state, which a small term settles
    ring = -sum(dag(C)(i) * C(j) + dag(C)(j) * C(i) for (i, j) in circle_graph(10))
    @test_throws "take 3 or 5" fermi_sea(System(10, Fermion()), ring, 4)
    @test sum(real(expect1(fermi_sea(System(10, Fermion()), ring + 1e-3 * N(1), 4), N))) ≈ 4
    # whatever the units: tolerances of 1e-10 with a floor of 1 refused the ring scaled down,
    # took its levels shifted by 1e8, split by rounding, for distinct, and let a hopping one way
    # only, not hermitian, through
    for h in (1e-12 * ring, ring + 1e8 * sum(N(i) for i in 1:10))
        @test_throws "take 3 or 5" fermi_sea(System(10, Fermion()), h, 4)
        @test sum(real(expect1(fermi_sea(System(10, Fermion()), h, 3), N))) ≈ 3
    end
    @test_throws "not hermitian" fermi_sea(System(4, Fermion()), 1e-12 * dag(C)(1) * C(2), 1)

    # refused: what is not a hamiltonian of free fermions, and arguments that do not fit
    free = hop(C, 4)
    @test_throws "not free" fermi_sea(System(4, Fermion()), free + N(1) * N(2), 2)
    @test_throws "not free" fermi_sea(System(4, Fermion()),
                                      free + C(1) * C(2) + dag(C)(2) * dag(C)(1), 2)
    flip = dag(Cup)(1) * Cdn(1) + dag(Cdn)(1) * Cup(1)
    @test_throws "not free" fermi_sea(System(4, Electron()), hop(Cup, 4) + flip, 1, 1)
    @test_throws "take as many numbers" fermi_sea(System(4, Electron()), hop(Cup, 4), 1)
    @test_throws "not orthonormal" slater_state(System(4, Fermion()), ones(4, 1))
    @test_throws "holds no free fermions" slater_state(System(4, Qubit()), orth(4, 1))
    # the reference state is the vacuum of each site, the state its annihilation operators all
    # send to zero, which 1.x took as the state named "0": a site where it is not unique
    @test_throws "2 states that its fermion species" slater_state(System(2, Doubled()), orth(2, 1))

    # sites holding no fermions take the local state given, and the strings run across them:
    # the determinant on the fermions, the qubit down
    sys = System([Fermion(), Fermion(), Qubit(), Fermion(), Fermion()])
    fs = [1, 2, 4, 5]
    Φ = orth(4, 2)
    ψ = slater_state(sys, Φ; others = "Dn")
    d = zeros(ComplexF64, 2^5)
    for b in 0:2^5-1
        occ = [ (b >> (5 - k)) & 1 for k in 1:5 ]
        if occ[3] == 1 && sum(occ[fs]) == 2
            d[b + 1] = LA.det(Φ[findall(==(1), occ[fs]), :])
        end
    end
    @test abs(LA.dot(d / LA.norm(d), dense_vector(ψ))) ≈ 1
    Λ = conj(Φ) * transpose(Φ)
    @test [ expect(ψ, dag(C)(fs[p]) * C(fs[q])) for p in 1:4, q in 1:4 ] ≈ Λ atol = 1e-10

    # an impurity in a Fermi sea, which a term acting on it or coupling it would make not free
    hf = -sum(dag(C)(i) * C(j) + dag(C)(j) * C(i) for (i, j) in [(1, 2), (2, 4), (4, 5)])
    ψ = fermi_sea(sys, hf, 2; others = "Up")
    hopping = [ abs(i - j) == 1 ? -1. : 0. for i in 1:4, j in 1:4 ]
    @test real(expect(ψ, hf)) ≈ sum(LA.eigvals(hopping)[1:2])
    @test expect(ψ, Z(3)) ≈ 1
    @test_throws "acts on the sites holding none" fermi_sea(sys, hf + Z(3), 2; others = "Up")
    @test_throws "not free" fermi_sea(sys, hf + X(3) * N(1), 2; others = "Up")
    @test_throws "site 3 holds no fermions" fermi_sea(sys, hf, 2)

    # each species on the sites holding it, in the order they first appear
    ψ = slater_state(System([Electron(), Fermion(), Electron(), Fermion()]),
                     orth(2, 1), orth(2, 1), orth(2, 1))
    @test real(expect(ψ, Nup(1) + Nup(3))) ≈ 1
    @test real(expect(ψ, Ndn(1) + Ndn(3))) ≈ 1
    @test real(expect(ψ, N(2) + N(4))) ≈ 1
end

@testset "Dimer states" begin
    # pairs that cross, against the product of the two singlets, |ab> - |ba> with a first
    up, dn = [1., 0.], [0., 1.]
    ref = sum(c1 * c2 * kron(s1, s2, s3, s4) for (s1, s3, c1) in ((up, dn, 1), (dn, up, -1))
                                              for (s2, s4, c2) in ((up, dn, 1), (dn, up, -1))) / 2
    @test dense_vector(dimer_state(System(4, Qubit()), [(1, 3), (2, 4)], "Up", "Dn")) ≈ ref
    # Majumdar-Ghosh, on charged sites
    mg = dimer_state(System(10, Qubit(conserve = N)), [ (i, i + 1) for i in 1:2:9 ], "Up", "Dn")
    @test maxlinkdim(mg) == 2
    @test expect(mg, Z(1) * Z(2)) ≈ -1
    @test expect(mg, Z(2) * Z(3)) ≈ 0 atol = 1e-12
    # the rainbow state, nested pairs
    rb = dimer_state(System(8, Qubit()), [ (i, 9 - i) for i in 1:4 ], "Up", "Dn")
    @test maxlinkdim(rb) == 16
    @test expect(rb, X(1) * X(8)) ≈ -1
    # a site in no pair, and electrons, whose spins make the singlet
    sp = dimer_state(System(5, Spin(1/2)), [(1, 2), (4, 5)], "1/2", "-1/2"; others = "1/2")
    @test expect(sp, Sx(1) * Sx(2) + Sy(1) * Sy(2) + Sz(1) * Sz(2)) ≈ -0.75
    @test expect(sp, Sz(3)) ≈ 0.5
    el = dimer_state(System(4, Electron(conserve = (Ntot, 2Sz))), [(1, 4), (2, 3)], "Up", "Dn")
    @test expect(el, Sz(1) * Sz(4) + (Sp(1) * Sm(4) + Sm(1) * Sp(4)) / 2) ≈ -0.75
    @test_throws "a site is in two pairs" dimer_state(System(4, Qubit()), [(1, 2), (2, 3)],
                                                      "Up", "Dn")
    @test_throws "reach beyond the 4 sites" dimer_state(System(4, Qubit()), [(1, 5)], "Up", "Dn";
                                                        others = "Up")
    @test_throws "site 3 is in no pair" dimer_state(System(3, Qubit()), [(1, 2)], "Up", "Dn")
    @test_throws "needs them orthonormal" dimer_state(System(2, Qubit()), [(1, 2)], "Up", "+")
    @test_throws "needs them orthonormal" dimer_state(System(2, Qubit()), [(1, 2)], [2., 0.],
                                                      [0., 1.])
end
