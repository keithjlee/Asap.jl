#=
The analysis pipeline: process! (once per topology) → solve! (per state).
=#

"""
    process!(model) -> model

Build the model's analysis structure: assign node/element indices, classify
DOFs (free / fixed / inactive), group elements by type, and freeze the
free×free sparsity pattern with its scatter maps (see [`AnalysisCache`](@ref)).
It also sets each triangular shell's per-edge drilling force lumping
(`ShellElement.drilling`): 1 on the edges it shares with a quadrilateral,
α_b = 3/2 elsewhere, so mixed quad/triangle meshes pass the patch test.

Call once per *topology*. Geometry, section, spring-value, and load changes
do NOT require re-processing — they are picked up by the next `solve!`.
Changes that alter connectivity or DOF activity (adding/removing
nodes/elements/springs, changing end conditions between released and
engaged) do.
"""
function process!(model::Model{T}) where {T}
    for (i, n) in enumerate(model.nodes)
        n.index = i
    end
    offset = 6 * length(model.nodes)          # internal blocks follow nodal slots
    ts = known_element_types(T)
    for (i, el) in enumerate(model.elements)
        offset += _esplit(_index_element!, el, ts, i, offset)::Int
    end
    _drilling_lumping!(model.elements)        # triangles beside quadrilaterals
    cache = build_cache(model)
    model.cache = cache
    cm = cache.constraint
    cm === nothing || _refresh_constraint!(cm, model)
    return model
end

# number an element, check its rigidities, and give a VariableElement its
# internal DOF block at `offset`; returns the internal DOFs it took
function _index_element!(el::AbstractElement, i::Int, offset::Int)
    el.index = i
    validate_rigidities(el)
    if el isa VariableElement
        el.internal_offset = offset
        return n_internal_dofs(el)
    end
    return 0
end

"""
    validate_rigidities(el)

Catch zero-rigidity/connection mismatches at `process!` time, before they
become an opaque singular factorization — or worse, a model that solves but
silently carries no bending in a member you meant to be a beam.

The check is exact: a rigidity may be zero ONLY if the matching end
connection is fully released at both ends (spring stiffness 0), so the
element never promises stiffness it cannot deliver:

- `EA == 0` is always an error (a member with no axial rigidity does nothing).
- `EIx == 0` requires both `kz` springs = 0 (local x–y bending released).
- `EIy == 0` requires both `ky` springs = 0 (local x–z bending released).
- `GJ == 0` requires both `kt` springs = 0 (torsion released).

The legitimate axial-only patterns pass untouched: `Section(mat, A)` on a
`TrussElement`, or on a fully released (`:freefree`) frame brace. A
`VariableElement` must have all rigidities positive in every segment —
its interior joints are rigid, so a zero-rigidity segment always creates
an unstiffened internal DOF.
"""
function validate_rigidities(el::FrameElement)
    s = el.section
    EA(s) > 0 || throw(ArgumentError(
        "element $(el.index) (:$(el.id)) has EA = 0 — a member with no axial rigidity carries nothing"))
    e1, e2 = el.ends.e1, el.ends.e2
    _plane_ok(EIx(s), e1.kz, e2.kz) || throw(ArgumentError(
        "element $(el.index) (:$(el.id)) has EIx = 0 but a moment connection in the local x–y plane " *
        "(kz ≠ 0 at an end) — use a TrussElement, release the ends, or give the section Ix"))
    _plane_ok(EIy(s), e1.ky, e2.ky) || throw(ArgumentError(
        "element $(el.index) (:$(el.id)) has EIy = 0 but a moment connection in the local x–z plane " *
        "(ky ≠ 0 at an end) — use a TrussElement, release the ends, or give the section Iy"))
    _plane_ok(GJ(s), e1.kt, e2.kt) || throw(ArgumentError(
        "element $(el.index) (:$(el.id)) has GJ = 0 but a torsional connection (kt ≠ 0 at an end) — " *
        "release torsion or give the section J"))
    return nothing
end

function validate_rigidities(el::TrussElement)
    EA(el.section) > 0 || throw(ArgumentError(
        "element $(el.index) (:$(el.id)) has EA = 0 — a member with no axial rigidity carries nothing"))
    return nothing
end

function validate_rigidities(el::VariableElement)
    for (i, s) in enumerate(el.sections)
        (EA(s) > 0 && EIx(s) > 0 && EIy(s) > 0 && GJ(s) > 0) || throw(ArgumentError(
            "VariableElement $(el.index) (:$(el.id)) segment $i has a zero rigidity — " *
            "interior joints are rigid, so every segment needs EA, EIx, EIy, GJ > 0"))
    end
    return nothing
end

validate_rigidities(::AbstractElement) = nothing

# a zero rigidity is acceptable only when the matching plane is fully released
_plane_ok(rigidity, k1, k2) = rigidity > 0 || (iszero(k1) && iszero(k2))

"""
    solve!(model; reprocess = false, solver = nothing) -> model

Run a linear static analysis: assemble the stiffness matrix and load
vectors in place, factorize (Cholesky, with LDLᵀ fallback for indefinite
spring cases), solve for the free displacements, and post-process element
end forces and support reactions into a fresh [`LinearResults`](@ref)
stored at `model.results`.

Repeated solves reuse the frozen sparsity pattern, all buffers, AND the
factorization's symbolic analysis (numeric-only refactorization). Pass
`reprocess = true` after topology changes.

`solver` selects the linear-solver backend. The default (`nothing`) is the
built-in CHOLMOD path (or [`BandedSolver`](@ref) when the `default_solver`
preference says so) and needs no extra packages. With LinearSolve.jl
loaded, any of its algorithms works — `solve!(model; solver = KrylovJL_CG())`
— and the choice is remembered on the model's cache for subsequent solves.
"""
function solve!(model::Model{T}; reprocess::Bool=false, solver=nothing) where {T}
    (model.cache === nothing || reprocess) && process!(model)
    cache = model.cache::AnalysisCache{T}

    assemble_K!(cache, model)
    assemble_loads!(cache, model)

    part = cache.partition
    F = cache.P[part.free] .- cache.Pf[part.free]

    cm = cache.constraint
    if cm === nothing
        fc = _ensure_factorization!(cache, solver)
        uf = _backsolve_with(solver, fc, F)
    else
        _refresh_constraint!(cm, model)
        _reduce_K!(cm, cache.K)
        fc = _ensure_factorization!(cache, solver; K = cm.Khat)
        uf = cm.C * _backsolve_with(solver, fc, cm.C' * F)
    end

    u = zeros(T, part.n_global)
    u[part.free] = uf

    model.results = _post_process(cache, model, u, dot(uf, F))
    return model
end

"""
    FactorizationCache

Holder for the factorization state behind the solver seam: which `solver`
backend produced it (`nothing` = the built-in CHOLMOD path), the backend
factorization object `F`, and backend-private `meta` (the built-in path
stores whether it fell back to LDLᵀ). Opaque solver state — declared
tangent-free for AD engines, so ANY backend's internals stay invisible to
differentiation.
"""
mutable struct FactorizationCache
    solver::Any
    F::Any
    meta::Any
end

#=
The solver seam. Three functions, dispatched on the solver object:

    _factorize(solver, K)      -> FactorizationCache   (symbolic + numeric)
    _refactorize!(solver, fc, K) -> fc                  (numeric only — the
                                    sparsity pattern is frozen, so repeated
                                    solves reuse the symbolic analysis)
    _backsolve(solver, fc, b)  -> x                     (vector or multi-RHS)

`solver === nothing` is the zero-dependency default (CHOLMOD Cholesky with
LDLᵀ fallback). Extensions add methods for their own solver types — e.g.
`AsapLinearSolveExt` accepts any `LinearSolve.SciMLLinearSolveAlgorithm`:

    using LinearSolve
    solve!(model; solver = KrylovJL_CG())

The chosen solver is remembered on the cache: subsequent `solve!` calls
reuse it (and its symbolic analysis) without re-passing the keyword.
=#
function _factorize(::Nothing, K::SparseMatrixCSC)
    BANDED_DEFAULT && return _factorize(BandedSolver(), K)
    try
        return FactorizationCache(nothing, cholesky(Symmetric(K)), false)
    catch err
        err isa LinearAlgebra.PosDefException || rethrow()
        return FactorizationCache(nothing, ldlt(Symmetric(K)), true)
    end
end

function _refactorize!(::Nothing, fc::FactorizationCache, K::SparseMatrixCSC)
    try
        if fc.meta === true
            ldlt!(fc.F, Symmetric(K))
        else
            cholesky!(fc.F, Symmetric(K))
        end
    catch err
        err isa LinearAlgebra.PosDefException || rethrow()
        newfc = _factorize(nothing, K)
        fc.F = newfc.F
        fc.meta = newfc.meta
    end
    return fc
end

_backsolve(::Nothing, fc::FactorizationCache, b::AbstractVecOrMat) = fc.F \ b

# convenience: the wrapper solves like a factorization (`fc \ b`)
Base.:\(fc::FactorizationCache, b::AbstractVecOrMat) = _backsolve(fc.solver, fc, b)

_factorize(solver, K::SparseMatrixCSC) =
    error("no solver backend for $(typeof(solver)) — load LinearSolve.jl " *
          "(or define the _factorize/_refactorize!/_backsolve seam methods for it)")

"""
    CachedSolver(solver = nothing)

A solver-seam wrapper that reuses ONE factorization for every solve with
the same stiffness values: repeated `_factorize` calls compare `K.nzval`
to the last factorized values — identical values return the stored
factorization outright, changed values (same frozen pattern) trigger a
numeric-only refactorization.

This is what makes derivative evaluation cheap in an optimization loop.
At a design iterate `x`, the objective gradient (reverse: forward solve +
adjoint backsolve), the constraint Jacobian (forward: one tangent system
per ForwardDiff chunk), and any plain re-evaluation all assemble the SAME
K(x) — with a `CachedSolver` they share one factorization instead of
paying one each (a chunked 512-variable ForwardDiff Jacobian alone costs
~43 otherwise).

    p = OptParams(model, vars; solver = Asap.CachedSolver())

CONTRACT: derivative calls must be atomic — the pullback/tangent of one
evaluation must run before the next evaluation at a DIFFERENT design
begins, because refactorization mutates the stored factorization in place
(a reverse-mode pullback holds a reference to it). Every standard driver
(`Zygote.gradient`/`withgradient`/`jacobian`, `ForwardDiff.gradient`/
`jacobian`, DifferentiationInterface prepared operators, optimizer loops
built on these) satisfies this; hand-held `Zygote.pullback` closures
called after later evaluations do not. Use one `CachedSolver` per
model/OptParams — the frozen sparsity pattern is assumed constant.
"""
mutable struct CachedSolver
    solver::Any
    nzval::Vector{Float64}
    fc::Union{FactorizationCache,Nothing}
    hits::Int          # instrumentation: factorizations avoided
    refactorizations::Int
end
CachedSolver(solver = nothing) = CachedSolver(solver, Float64[], nothing, 0, 0)

function _factorize(cs::CachedSolver, K::SparseMatrixCSC)
    if cs.fc !== nothing && length(cs.nzval) == nnz(K)
        if cs.nzval == K.nzval
            cs.hits += 1
            return cs.fc
        end
        _refactorize!(cs.fc.solver, cs.fc, K)
        copyto!(cs.nzval, K.nzval)
        cs.refactorizations += 1
        return cs.fc
    end
    cs.fc = _factorize(cs.solver, K)
    cs.nzval = Vector{Float64}(K.nzval)
    return cs.fc
end

"""
    _ensure_factorization!(cache, solver) -> FactorizationCache

Reuse the cache's factorization when possible: same (or unspecified)
solver → numeric-only refactorization on the frozen pattern; first solve or
a different solver → fresh symbolic + numeric factorization, remembered for
subsequent solves.
"""
function _ensure_factorization!(cache::AnalysisCache, solver; K::SparseMatrixCSC = cache.K)
    fc = cache.factorization
    if fc isa FactorizationCache
        solver === nothing && return _refactorize_own!(fc, K)
        solver === fc.solver && return _refactorize!(solver, fc, K)
    end
    fc = _factorize(solver, K)
    cache.factorization = fc
    return fc
end

#=
Calls on a cached factorization whose backend the call does not name: the
backend is `fc.solver`, which is untyped (any extension may put its own
there). Asap's own backends are tried first by type (an `isa` chain, so a
program that uses only them makes no dynamic call: what `juliac --trim`
needs), then a generic call. CHOLMOD drops out of the chain when the
`default_solver` preference is "banded", so a trimmed program never reaches it.
=#
function _refactorize_own!(fc::FactorizationCache, K::SparseMatrixCSC)
    s = fc.solver
    s isa BandedSolver && return _refactorize!(s, fc, K)
    !BANDED_DEFAULT && s === nothing && return _refactorize!(nothing, fc, K)
    DYNAMIC_TYPES || _solver_set_error()
    return _refactorize!(s, fc, K)
end

function _backsolve_with(solver, fc::FactorizationCache, b::AbstractVecOrMat)
    solver !== nothing && solver === fc.solver && return _backsolve(solver, fc, b)
    s = fc.solver
    s isa BandedSolver && return _backsolve(s, fc, b)
    !BANDED_DEFAULT && s === nothing && return _backsolve(nothing, fc, b)
    DYNAMIC_TYPES || _solver_set_error()
    return _backsolve(s, fc, b)
end

# raw single-shot factorization (pure path / rrule use — no cache, default
# backend): Cholesky when SPD, LDLᵀ otherwise
function _factorize(K::SparseMatrixCSC)
    try
        return cholesky(Symmetric(K))
    catch err
        err isa LinearAlgebra.PosDefException || rethrow()
        return ldlt(Symmetric(K))
    end
end

"""
Recover element end forces and support reactions element-wise — no
full-space stiffness matrix is ever formed. For each element:
`f_global = Kₑ·u_el + Q_global`; the local end-force vector is its
blockwise rotation into element coordinates, and its fixed-DOF entries
accumulate into the reactions. Spring reactions (−k·u) accumulate at
supported spring DOFs.
"""
function _post_process(cache::AnalysisCache{T}, model::Model{T}, u::Vector{T},
    compliance::T) where {T}

    reactions = zeros(T, cache.partition.n_global)
    isfixed = falses(cache.partition.n_global)
    isfixed[cache.partition.fixed] .= true

    forces = Vector{Vector{T}}(undef, length(model.elements))
    foreach_element(_recover_into!, model.elements, forces, reactions, isfixed, cache, u)

    for sp in model.springs
        s = node_dof_start(sp.node)
        @inbounds for i in 1:6
            if sp.stiffness[i] > 0 && isfixed[s+i]
                reactions[s+i] -= sp.stiffness[i] * u[s+i]
            end
        end
    end

    return LinearResults{T}(u, reactions, forces, compliance)
end

_recover_into!(el::AbstractElement, forces, reactions, isfixed, cache, u) =
    (forces[el.index] = _recover_forces!(reactions, isfixed, cache, el, u); nothing)

# generic N-node fallback (element types without a local-frame recovery of
# their own): GLOBAL nodal forces Kₑ·uₑ — 6 per node in `nodes(el)` order.
# Element loads are not supported on such elements (their q_local stays 0).
function _recover_forces!(reactions, isfixed, cache::AnalysisCache{T},
    el::AbstractElement, u::Vector{T}) where {T}
    Ke = element_stiffness(el)
    g = element_global_dofs(el)
    f_global = Ke * u[g]
    @inbounds for i in eachindex(g)
        isfixed[g[i]] && (reactions[g[i]] += f_global[i])
    end
    return Vector{T}(f_global)
end

# primitive elements: one 12-vector of local end forces
function _recover_forces!(reactions, isfixed, cache::AnalysisCache{T},
    el::Union{FrameElement,TrussElement}, u::Vector{T}) where {T}
    x1 = el.nodeStart.position
    x2 = el.nodeEnd.position
    Ke = stiffness(el, x1, x2)
    g = element_global_dofs(el)
    u_el = SVector{12,T}(ntuple(i -> u[g[i]], Val(12)))

    Λ = local_frame(x1, x2, el isa FrameElement ? el.rollangle : zero(T))
    Qg = _rotate12(Λ', SVector{12,T}(cache.q_local[el.index][1]))

    f_global = Ke * u_el + Qg
    @inbounds for i in 1:12
        isfixed[g[i]] && (reactions[g[i]] += f_global[i])
    end
    return Vector{T}(_rotate12(Λ, f_global))
end

# VariableElement: per-segment recovery (each segment behaves like a
# primitive element over its slice of the element's DOF layout); returns
# the concatenated per-segment local end-force vectors (12 per segment)
function _recover_forces!(reactions, isfixed, cache::AnalysisCache{T},
    el::VariableElement, u::Vector{T}) where {T}
    g = element_global_dofs(el)
    Λ = local_frame(el)
    out = zeros(T, 12 * n_segments(el))

    for s in 1:n_segments(el)
        xa, xb = segment_positions(el, s)
        Ks = frame_stiffness(el.sections[s], segment_ends(el, s), xa, xb, el.rollangle)
        slots = segment_slots(el, s)
        u_s = SVector{12,T}(ntuple(i -> u[g[slots[i]]], Val(12)))
        Qg = _rotate12(Λ', SVector{12,T}(cache.q_local[el.index][s]))

        f_global = Ks * u_s + Qg
        @inbounds for i in 1:12
            gi = g[slots[i]]
            isfixed[gi] && (reactions[gi] += f_global[i])
        end
        out[12*(s-1).+(1:12)] = Vector{T}(_rotate12(Λ, f_global))
    end
    return out
end
