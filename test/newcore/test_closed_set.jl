# Closed-set element dispatch (src/Analysis/closed_set.jl): Asap's own element
# types are dispatched by an `isa` chain in the in-place path, other types by
# the generic fallback. The group order (which fixes the assembly order, and
# so the bits of every result) must stay the `string(type)` order it always was.

@testset "closed-set element dispatch" begin
    ks = Asap.known_element_types(Float64)
    @test all(isconcretetype, ks)
    @test issorted(collect(string.(ks)))
    @test Asap.DYNAMIC_ELEMENTS === true            # default: other element types still work

    group_types(m) = [eltype(g.elements) for g in m.cache.groups]
    sorted_by_name(ts) = ts == sort(ts; by=string)

    # Asap's own types, mixed: frames on two section types, a truss, a variable
    # element, quadrilateral and triangular shells
    mat = Material(200.0, 77.0, 1.0, 0.3)
    sec = Section(mat, 10.0, 5.0, 4.0, 3.0)
    rsec = RigiditySection(2000.0, 1000.0, 800.0, 600.0, 1.0)
    n = [Node([0.0, 0, 0], :fixed), Node([3.0, 0, 0], :free), Node([6.0, 0, 0], :free),
         Node([6.0, 3.0, 0], :free), Node([3.0, 3.0, 0], :free), Node([0.0, 3.0, 0], :fixed)]
    shsec = ShellSection(mat, 0.2)
    els = AbstractElement{Float64}[
        TrussElement(n[1], n[5], sec),
        FrameElement(n[1], n[2], sec), FrameElement(n[2], n[3], rsec),
        VariableElement(n[3], n[4], AbstractSection{Float64}[sec, rsec], [0.5]),
        ShellElement((n[2], n[3], n[4], n[5]), shsec),
        ShellElement((n[5], n[6], n[1]), shsec)]
    m = Model(n, els, AbstractLoad{Float64}[NodeForce(n[4], [0.0, 0.0, -1.0])])
    solve!(m)
    gts = group_types(m)
    @test length(gts) == 6
    @test sorted_by_name(gts)
    @test all(isconcretetype, gts)
    @test all(isfinite, m.results.u)

    # an element type from outside Asap takes the generic fallback, and the
    # groups keep the name order across known and other types
    tri, ref = _nnode_models()
    solve!(tri)
    gts = group_types(tri)
    @test any(T -> !(T in ks), gts)
    @test sorted_by_name(gts)

    # EndConditions: the positional element type (trim-safe) equals the keyword form
    @test EndConditions(:fixedfree, Float32) == EndConditions(:fixedfree; T=Float32)
    @test_throws AssertionError EndConditions(:notarelease, Float64)
end
