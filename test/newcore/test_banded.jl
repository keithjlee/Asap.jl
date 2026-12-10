# BandedSolver (src/Analysis/banded.jl): the plain-Julia banded LDLᵀ backend
# of the solver seam. It must reproduce CHOLMOD to rounding on every kind of
# model, stay sticky on the cache like any backend, and work on the pure path.

# largest difference relative to the largest entry (results mix scales, so
# entry-wise relative errors of round-off-sized entries mean nothing)
_reldiff(a, b) = maximum(abs, a .- b; init = 0.0) / max(maximum(abs, b; init = 0.0), floatmin())

function _same_results(r, rref; tol = 1e-9)
    _reldiff(r.u, rref.u) < tol || return false
    _reldiff(r.reactions, rref.reactions) < tol || return false
    fs = reduce(vcat, r.element_forces)
    fref = reduce(vcat, rref.element_forces)
    return _reldiff(fs, fref) < tol
end

@testset "BandedSolver" begin
    @testset "factorization of symmetric sparse matrices" begin
        # a grid Laplacian + diagonal shift, numbered at random: RCM must narrow it
        nx, ny = 12, 9
        idx = reshape(1:nx*ny, nx, ny)
        I_, J_ = Int[], Int[]
        for i in 1:nx, j in 1:ny
            i < nx && (push!(I_, idx[i, j]); push!(J_, idx[i+1, j]))
            j < ny && (push!(I_, idx[i, j]); push!(J_, idx[i, j+1]))
        end
        n = nx * ny
        L = sparse([I_; J_], [J_; I_], -1.0, n, n)
        A = L - spdiagm(0 => vec(sum(L; dims = 2))) + 0.1I
        perm = sortperm([sin(1000.0 * i) for i in 1:n])   # a fixed shuffle (no RNG in the suite)
        As = A[perm, perm]
        F = Asap.BandedLDLt(As)
        @test isperm(F.perm)
        @test F.kd < Asap._half_bandwidth(As, collect(1:n))
        @test F.kd <= ny + 1                          # RCM recovers about the grid width
        b = [sin(i) for i in 1:n]
        @test F \ b ≈ Matrix(As) \ b rtol = 1e-12
        B = [cos(i * j) for i in 1:n, j in 1:3]
        @test F \ B ≈ Matrix(As) \ B rtol = 1e-12

        # only the upper triangle stored: read as Symmetric(K) reads it
        @test Asap.BandedLDLt(sparse(triu(As))) \ b ≈ Matrix(As) \ b rtol = 1e-12

        # indefinite but nonsingular: LDLᵀ without pivoting still solves it
        Ai = As - 4.05I
        @test !isposdef(Matrix(Ai))
        @test Asap.BandedLDLt(Ai) \ b ≈ Matrix(Ai) \ b rtol = 1e-9

        # an exact zero pivot throws, as CHOLMOD's LDLᵀ does
        Z = sparse([1, 2, 1, 2], [1, 1, 2, 2], [0.0, 1.0, 1.0, 1.0])
        @test_throws LinearAlgebra.ZeroPivotException Asap.BandedLDLt(Z)

        # numeric refactorization on the same pattern
        fc = Asap._factorize(BandedSolver(), As)
        A2 = copy(As); nonzeros(A2) .*= 2
        Asap._refactorize!(BandedSolver(), fc, A2)
        @test Asap._backsolve(BandedSolver(), fc, b) ≈ Matrix(A2) \ b rtol = 1e-12

        # disconnected pattern (two components) and a 1×1 system
        D = blockdiag(sparse(A[1:10, 1:10]), sparse(A[11:30, 11:30]))
        @test Asap.BandedLDLt(D) \ ones(30) ≈ Matrix(D) \ ones(30) rtol = 1e-12
        @test Asap.BandedLDLt(sparse(fill(4.0, 1, 1))) \ [2.0] ≈ [0.5]
    end

    steel = Material(200e6, 80.0, 0.3)
    sec = Section(steel, 1e-2, 8e-5, 3e-5, 5e-7)

    function frame_model()
        n1 = Node([0.0, 0, 0], :fixed); n2 = Node([4.0, 0, 3], :free)
        n3 = Node([9.0, 0, 3], :free); n4 = Node([9.0, 0, 0], :free)
        deep = Section(steel, 2e-2, 2e-4, 6e-5, 1e-6)
        beam = FrameElement(n1, n2, sec)
        haunch = VariableElement(n2, n3, AbstractSection{Float64}[deep, sec], [0.4])
        col = FrameElement(n3, n4, sec)
        spr = NodalSpring(n4, [1e5, 1e5, 1e5, 1e4, 1e4, 1e4], :base)
        loads = AbstractLoad{Float64}[
            LineLoad(beam, [0.0, 0.0, -10.0]; case = :dead),
            PointLoad(haunch, 0.3, [0.0, 0.0, -25.0]; case = :live),
            NodeForce(n2, [5.0, 0.0, 0.0]; case = :wind)]
        Model([n1, n2, n3, n4], AbstractElement{Float64}[beam, haunch, col], loads; springs = [spr])
    end

    function wall_model()
        concrete = Material(3.0e7, 2.4, 0.2)
        w = mesh_wall([0.0, 0, 0], [1.0, 0, 0], [0.0, 0, 1], 6.0, 3.0, ShellSection(concrete, 0.2);
            openings = [(2.0, 0.0, 1.0, 2.1)], z_lines = [1.0], size = 0.75)
        top = [w.grid[i, end] for i in eachindex(w.s)]
        floor = RigidDiaphragm(top)
        Model(w.nodes, AbstractElement{Float64}[w.elements...],
            AbstractLoad{Float64}[NodeForce(floor.master, [50.0, 0.0, 0.0])]; diaphragms = [floor])
    end

    models = [
        "grid frame" => () -> GridFrame(20.0, 7, 20.0, 7, sec; support = :xy).model,
        "Warren truss" => () -> Warren2D(9, 1.5, 2.0, sec; load = [0.0, -20.0, 0.0]).model,
        "frame, variable element, spring" => frame_model,
        "shell wall + rigid diaphragm" => wall_model,
        "N-node element from outside Asap" => () -> first(_nnode_models())]

    @testset "solve! on $name" for (name, mk) in models
        ref = solve!(mk())
        m = solve!(mk(); solver = BandedSolver())
        @test m.cache.factorization.solver isa BandedSolver
        @test m.cache.factorization.F isa Asap.BandedLDLt{Float64}
        @test _same_results(m.results, ref.results)
        @test m.results.compliance ≈ ref.results.compliance rtol = 1e-9
    end

    @testset "sticky: later solves refactor the same banded factorization" begin
        m = solve!(frame_model(); solver = BandedSolver())
        fc = m.cache.factorization
        F = fc.F
        m.elements[1].section = Section(steel, 2e-2, 2e-4, 6e-5, 1e-6)
        solve!(m)                                     # no solver named: keeps the banded one
        @test m.cache.factorization === fc
        @test fc.F === F                              # refactored in place
        ref = frame_model()
        ref.elements[1].section = m.elements[1].section
        solve!(ref)
        @test _same_results(m.results, ref.results)

        solve!(m; solver = BandedSolver())            # naming it again changes nothing
        @test m.cache.factorization === fc
        solve!(m; solver = nothing)
        @test m.cache.factorization === fc
    end

    @testset "switching backends" begin
        m = solve!(frame_model())
        fc0 = m.cache.factorization
        @test fc0.solver === nothing                   # CHOLMOD (the default preference)
        solve!(m; solver = BandedSolver())
        @test m.cache.factorization !== fc0
        @test m.cache.factorization.solver isa BandedSolver
        @test _same_results(m.results, solve!(frame_model()).results)
    end

    @testset "solve_cases!" begin
        cref = solve_cases!(frame_model())
        m = frame_model()
        cr = solve_cases!(m; solver = BandedSolver())
        @test cr.cases == cref.cases
        for c in cr.cases
            @test _same_results(cr[c], cref[c])
        end
        @test m.cache.factorization.solver isa BandedSolver
        cr2 = solve_cases!(m)                         # sticky here too
        @test m.cache.factorization.solver isa BandedSolver
        @test _same_results(cr2[:dead], cref[:dead])

        crw = solve_cases!(wall_model(); solver = BandedSolver())   # through the constraint map
        crwref = solve_cases!(wall_model())
        @test _same_results(only(crw.results), only(crwref.results))
    end

    @testset "inside a CachedSolver" begin
        ref = solve!(frame_model())
        m = solve!(frame_model(); solver = CachedSolver(BandedSolver()))
        @test m.cache.factorization.solver isa BandedSolver
        @test _same_results(m.results, ref.results)
    end

    @testset "pure path" begin
        # the portal of test_solvers.jl (nodal loads: Zygote-differentiable)
        n1 = Node([0.0, 0.0, 0.0], :fixed); n2 = Node([0.0, 0.0, 3.0], :free)
        n3 = Node([5.0, 0.0, 3.0], :free); n4 = Node([5.0, 0.0, 0.0], :fixed)
        els = AbstractElement{Float64}[FrameElement(n1, n2, sec), FrameElement(n2, n3, sec),
            FrameElement(n4, n3, sec)]
        m = Model([n1, n2, n3, n4], els, AbstractLoad{Float64}[NodeForce(n2, [5.0, 0.0, -3.0])])
        solve!(m)
        st = extract_state(m)
        u0 = solve(m, st)
        @test _reldiff(solve(m, st; solver = BandedSolver()), u0) < 1e-9
        @test _reldiff(solve(m, st; solver = CachedSolver(BandedSolver())), u0) < 1e-9

        # gradients and tangents through the seam's rules
        δ = zeros(size(st.X)); δ[3, 2] = 1.0
        obj(θ, solver) = compliance(m,
            ModelState{eltype(θ)}(st.X + θ[1] * δ, st.sections, st.EA, nothing); solver = solver)
        g0 = Zygote.gradient(θ -> obj(θ, nothing), [0.1])[1]
        @test Zygote.gradient(θ -> obj(θ, BandedSolver()), [0.1])[1] ≈ g0 rtol = 1e-8
        @test ForwardDiff.gradient(θ -> obj(θ, BandedSolver()), [0.1]) ≈ g0 rtol = 1e-8
    end

    @testset "default_solver preference" begin
        @test Asap.DEFAULT_SOLVER == "cholmod"         # the shipped default
        @test Asap.BANDED_DEFAULT === false
        @test_throws ArgumentError Asap.set_default_solver!("umfpack")
    end
end
