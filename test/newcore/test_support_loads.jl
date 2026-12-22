# Nodal loads applied AT a support go straight into it: the reactions balance
# every applied load, whichever DOFs it acts on. (Before this test they were
# left out of the reaction.)
@testset "Loads applied at a support" begin
    N = AsapNext
    mat = N.Material(200e6, 77e6, 78.0, 0.3)
    sec = N.Section(mat, 1e-2, 8e-5, 3e-5, 5e-6)

    # a two-span line of frames: fixed, pinned, roller (free in X)
    function beam(loads)
        a = N.Node([0.0, 0.0, 0.0], :fixed)
        m = N.Node([2.0, 0.0, 0.0], :free)
        b = N.Node([4.0, 0.0, 0.0], :pinned)
        c = N.Node([9.0, 0.0, 0.0], [true, false, false, false, true, true])
        els = N.AbstractElement{Float64}[N.FrameElement(a, m, sec), N.FrameElement(m, b, sec), N.FrameElement(b, c, sec)]
        nodes = [a, m, b, c]
        return N.Model(nodes, els, N.AbstractLoad{Float64}[f(nodes, els) for f in loads])
    end
    mid(; case=:dead) = (n, e) -> N.NodeForce(n[2], [1.0, 2.0, -10.0]; case=case)
    onb(; case=:dead) = (n, e) -> N.NodeForce(n[3], [3.0, -4.0, -7.0]; case=case)
    moment(; case=:dead) = (n, e) -> N.NodeMoment(n[1], [1.5, -2.5, 3.5]; case=case)
    line(; case=:dead) = (n, e) -> N.LineLoad(e[3], [0.0, 0.0, -2.0]; case=case)

    base = beam([mid(), line()])
    N.solve!(base)
    r0 = base.results

    @testset "the load is added to its own support only" begin
        m = beam([mid(), line(), onb(), moment()])
        N.solve!(m)
        r = m.results
        @test r.u == r0.u
        @test r.element_forces == r0.element_forces
        Δ = r.reactions - r0.reactions
        want = zeros(length(Δ))
        want[13:15] = [-3.0, 4.0, 7.0]        # node 3: minus the applied force
        want[4:6] = [-1.5, 2.5, -3.5]         # node 1: minus the applied moment
        @test Δ ≈ want atol = 1e-10
        # global force balance
        R = sum(N.reaction(r, n)[1:3] for n in m.nodes)
        @test R ≈ -([1.0, 2.0, -10.0] + [3.0, -4.0, -7.0] + [0.0, 0.0, -10.0]) atol = 1e-10
    end

    @testset "a load on a free DOF of a supported node is not touched" begin
        m = beam([(n, e) -> N.NodeForce(n[4], [5.0, 0.0, -6.0])])
        N.solve!(m)
        c = m.nodes[4]
        @test N.reaction(m.results, c)[1] == 0.0                       # free in X: no reaction
        @test N.reaction(m.results, c)[3] ≈ 6.0 rtol = 1e-12
        @test sum(N.reaction(m.results, n)[1] for n in m.nodes) ≈ -5.0 rtol = 1e-10
    end

    @testset "load cases and combinations" begin
        m = beam([mid(), onb(; case=:live), line(; case=:live)])
        cr = N.solve_cases!(m)
        b = m.nodes[3]
        only_mid = beam([mid()]); N.solve!(only_mid)
        @test N.reaction(cr[:dead], b) ≈ N.reaction(only_mid.results, only_mid.nodes[3]) rtol = 1e-10   # no live load in it
        combo = N.combine(cr, N.LoadCombination(:u, [:dead => 1.2, :live => 1.6]))
        @test sum(N.reaction(combo, n)[3] for n in m.nodes) ≈ 1.2 * 10 + 1.6 * (7 + 10) rtol = 1e-10
        N.solve!(m)                                                     # all cases together
        @test sum(N.reaction(m.results, n)[3] for n in m.nodes) ≈ 27.0 rtol = 1e-10
    end

    @testset "truss" begin
        bar = N.Section(mat, 1e-3)
        a = N.Node([0.0, 0.0, 0.0], :pinned)
        b = N.Node([4.0, 0.0, 0.0], :pinned)
        t = N.Node([2.0, 3.0, 0.0], [true, true, false, false, false, false])
        m = N.Model([a, b, t], N.AbstractElement{Float64}[N.TrussElement(a, t, bar), N.TrussElement(b, t, bar)],
            N.AbstractLoad{Float64}[N.NodeForce(t, [0.0, -8.0, 0.0]), N.NodeForce(a, [0.0, -5.0, 0.0])])
        N.solve!(m)
        @test N.reaction(m.results, a)[2] ≈ 4.0 + 5.0 rtol = 1e-12
        @test N.reaction(m.results, b)[2] ≈ 4.0 rtol = 1e-12
    end
end
