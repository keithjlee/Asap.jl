# Closed-set element dispatch (src/Analysis/closed_set.jl): Asap's own element
# types are dispatched by an `isa` chain in the in-place path, other types by
# the generic fallback. The group order (which fixes the assembly order, and
# so the bits of every result) must stay the `string(type)` order it always was.

@testset "closed-set element and load dispatch" begin
    ks = Asap.known_element_types(Float64)
    @test all(isconcretetype, ks)
    @test issorted(collect(string.(ks)))
    @test Asap.DYNAMIC_TYPES === true            # default: other element types still work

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

    # loads: Asap's own load and section types are concrete; every load type
    # and element kind goes through the typed load path
    @test all(isconcretetype, Asap.known_load_types(Float64))
    @test all(isconcretetype, Asap.known_section_types(Float64))
    beam, var, quad, tri = els[2], els[4], els[5], els[6]
    m.loads = AbstractLoad{Float64}[
        NodeForce(n[4], [0.0, 0.0, -1.0]; case = :a),
        NodeMoment(n[3], [0.0, 1.0, 0.0]; case = :b),
        LineLoad(beam, [0.0, 0.0, -2.0]; case = :a),
        PointLoad(beam, 0.3, [0.0, 0.0, -1.0]; case = :b),
        PointMoment(beam, 0.6, [0.0, 0.0, 1.0]; case = :b),
        LineLoad(var, [0.0, 0.0, -1.0]; case = :a),          # VariableElement: static part
        SelfWeight(var; g = [0.0, 0.0, -9.81], case = :b),
        AreaLoad(quad, [0.0, 0.0, -3.0]; case = :a),
        AreaLoad(tri, -2.0; case = :b)]
    solve!(m)
    fef = m.cache.fef
    @test fef.elem == [beam.index, beam.index, beam.index]  # frame rows, model order
    @test fef.selem == [quad.index] && fef.telem == [tri.index]
    @test vec(fef.snodes) == [nd.index for nd in quad.nodes]
    @test vec(fef.tnodes) == [nd.index for nd in tri.nodes]
    @test size(fef.scatter) == (length(m.cache.Pf), 36)
    @test any(!iszero, fef.static)                          # the VariableElement loads
    cl = case_loads(m; cases = [:a, :b])
    @test cl.fef.elem == [beam.index, beam.index, beam.index] && cl.fcase == [1, 2, 2]
    @test cl.scase == [1] && cl.tcase == [2]
    @test cl.P[:, 1] + cl.P[:, 2] ≈ m.cache.P
    # the per-case rows concatenate exactly
    ra, _ = Asap._assemble_loads_rows!(m.cache, m, :a)
    rb, _ = Asap._assemble_loads_rows!(m.cache, m, :b)
    r = append!(Asap._FEFRows{Float64}(), ra)
    append!(r, rb)
    @test r.loads == vcat(ra.loads, rb.loads) && r.dofs == vcat(ra.dofs, rb.dofs)
    @test r.tnodes == vcat(ra.tnodes, rb.tnodes)
    Asap.assemble_loads!(m.cache, m)                        # restore
    # member forces through the typed trace: beam statics with every load type
    f = InternalForces(m, beam; resolution = 5)
    @test all(isfinite, f.Mz) && all(isfinite, f.My)
    # an element load on a truss still fails with the same message
    m.loads = AbstractLoad{Float64}[LineLoad(els[1], [0.0, 0.0, -1.0])]
    err = try
        solve!(m; reprocess = true); nothing
    catch e
        e
    end
    @test err isa ErrorException && occursin("cannot carry transverse load", err.msg)

    # EndConditions: the positional element type (trim-safe) equals the keyword form
    @test EndConditions(:fixedfree, Float32) == EndConditions(:fixedfree; T=Float32)
    @test_throws AssertionError EndConditions(:notarelease, Float64)
end
