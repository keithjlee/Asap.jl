"""
    ElementGroup{E<:AbstractElement}

Elements of one concrete type, gathered so numeric assembly runs
type-stably behind a function barrier (the model's element vector is
heterogeneous by design).

Per element (parallel vectors, indexed within the group):
- `elements::Vector{E}`
- `model_indices`: position of each element in `model.elements`
- `slots`: the element's *active* local DOF slots (from its
  [`dof_signature`](@ref)) — only these are assembled
- `gdofs`: the global DOF index of each active slot
- `nzmap`: for each active `(i, j)` slot pair (column-major over
  `length(slots)²`), the linear index into the frozen `K.nzval` where that
  stiffness entry accumulates, or `0` if the row or column DOF is not free
"""
struct ElementGroup{E<:AbstractElement}
    elements::Vector{E}
    model_indices::Vector{Int}
    slots::Vector{Vector{Int}}
    gdofs::Vector{Vector{Int}}
    nzmap::Vector{Vector{Int}}
    # plain-data mirrors for the differentiable path: reading MUTABLE struct
    # fields inside an AD closure makes Zygote build/accumulate tangents for
    # the entire object graph per access (catastrophic at scale) — the pure
    # path must consume only these
    i1::Vector{Int}                  # start-node indices (first node of `nodes(el)`)
    i2::Vector{Int}                  # end-node indices (last node of `nodes(el)`)
    inodes::Matrix{Int}              # all node indices, N × nel (column e = `nodes(el)` order)
    rollangles::Vector{Float64}              # roll angles (0 for truss)
    endss::Vector{Any}               # EndConditions per element (immutable; unused for truss)
    Cinc::SparseMatrixCSC{Float64,Int}   # group incidence (nel × nnodes): −1 at i1, +1 at i2
    quadedge::Matrix{Bool}           # shells: edge takes the quad drilling lumping (α = 1), N × nel; 0 × nel otherwise
end

# `f(g, args...)` with the group `g` concretely typed (closed-set dispatch over
# `ElementGroup{E}` for E in `ts`, the generic fallback after; see closed_set.jl)
@inline _gsplit(f::F, g::ElementGroup, ts::Tuple, args::Vararg{Any,N}) where {F,N} =
    g isa ElementGroup{first(ts)} ? f(g::ElementGroup{first(ts)}, args...) :
    _gsplit(f, g, Base.tail(ts), args...)
@inline _gsplit(f::F, g::ElementGroup, ::Tuple{}, args::Vararg{Any,N}) where {F,N} =
    DYNAMIC_TYPES ? f(g, args...) : _closed_set_error()

"""
    FEFTable{T}

Plain-data mirror of the element loads applied by the last
[`assemble_loads!`](@ref), consumed by the differentiable pure path
([`assemble_Pf`](@ref)) to re-evaluate fixed-end forces at any design state.
Rebuilt by every `assemble_loads!` call, so it respects the same `case`
selection as `P`.

Only loads on `FrameElement`s are tracked per state. Loads on
`VariableElement`s (whose internal geometry the pure state does not carry)
contribute a constant `static` vector, frozen at the model's stored values.

# Fields
- `loads::Vector{Any}`: the element-load objects (immutable; only their
  intensity/position/direction fields are read, never `load.element`)
- `elem::Vector{Int}`: model element index of each load
- `i1`, `i2::Vector{Int}`: start/end node indices (columns of `state.X`)
- `rollangle::Vector{T}`: the element's roll angle [rad]
- `ends::Vector{Any}`: the element's `EndConditions` (overridden per element
  by `state.ends` when the state carries them)
- `scatter::SparseMatrixCSC{T,Int}`: `n_global × 12·n_loads` 0/1 map from the
  stacked per-load global 12-vectors to global DOFs
- `static::Vector{T}`: full-space FEF contribution of loads NOT tracked per
  state (`VariableElement` loads)
- `sloads`, `selem`, `snodes`, `sscatter`: the SHELL surface loads
  (`AreaLoad`, `SelfWeight` on `ShellElement`s), re-evaluated per state:
  model element index, the 4 node indices (4 × n), and the
  `n_global × 24·n` scatter of their global 24-vectors (quadrilaterals)
- `tloads`, `telem`, `tnodes`, `tscatter`: the same for TRIANGULAR shells
  (3 × n node indices, `n_global × 18·n` scatter)
"""
struct FEFTable{T}
    loads::Vector{Any}
    elem::Vector{Int}
    i1::Vector{Int}
    i2::Vector{Int}
    rollangle::Vector{T}
    ends::Vector{Any}
    scatter::SparseMatrixCSC{T,Int}
    static::Vector{T}
    sloads::Vector{Any}
    selem::Vector{Int}
    snodes::Matrix{Int}
    sscatter::SparseMatrixCSC{T,Int}
    tloads::Vector{Any}
    telem::Vector{Int}
    tnodes::Matrix{Int}
    tscatter::SparseMatrixCSC{T,Int}
end

FEFTable{T}(n_global::Int) where {T} = FEFTable{T}(Any[], Int[], Int[], Int[], T[], Any[],
    spzeros(T, n_global, 0), zeros(T, n_global), Any[], Int[], zeros(Int, 4, 0), spzeros(T, n_global, 0),
    Any[], Int[], zeros(Int, 3, 0), spzeros(T, n_global, 0))

"""
    AnalysisCache{T}

The analysis structure derived from a `Model` by [`process!`](@ref) —
everything the solver needs that depends only on *topology*, built once and
reused across solves:

- `partition::DofPartition`: free/fixed/inactive classification
- `groups::Vector{ElementGroup}`: type-grouped elements with frozen scatter
  maps
- `K::SparseMatrixCSC{T,Int}`: the free×free stiffness matrix with a FROZEN
  sparsity pattern — numeric assembly only rewrites `nonzeros(K)`; no
  full-space matrix is ever formed
- `spring_entries::Vector{Tuple{Int,Int,Int}}`: (nzval position, spring
  index in `model.springs`, component 1:6) triples for nodal springs on free
  DOFs — VALUES are read fresh from the model at every assembly, so
  replacing a spring with a stiffer/softer one is picked up by the next
  `solve!` (adding stiffness on a previously-zero component changes the
  pattern and requires re-processing)
- `P`, `Pf::Vector{T}`: full-space nodal-load and fixed-end-force vectors
- `q_local::Vector{Vector{Vector{T}}}`: per element, per SEGMENT, the
  accumulated LOCAL condensed fixed-end force vector (6 entries per node:
  12 for line elements; primitive elements have one segment) — needed for
  element force recovery
- `factorization`: cached factorization of `K` (set on first solve; numeric
  refactorization reuses the symbolic analysis since the pattern is frozen)
- `constraint`: the rigid-diaphragm transformation ([`ConstraintMap`](@ref
  Asap.ConstraintMap)) or `nothing`; when present every solve works on the
  reduced system `CᵀKC·û = CᵀF`, `u_free = C·û`
- `fef::FEFTable{T}`: the applied element loads as plain data, so the pure
  path can re-evaluate fixed-end forces at any design state
  ([`assemble_Pf`](@ref)); rebuilt by every `assemble_loads!`

Geometry/section/load *values* may change freely between solves; adding or
removing nodes, elements, springs, or changing end conditions in a way that
alters DOF activity requires re-processing (`process!`).
"""
mutable struct AnalysisCache{T}
    partition::DofPartition
    groups::Vector{ElementGroup}
    K::SparseMatrixCSC{T,Int}
    spring_entries::Vector{Tuple{Int,Int,Int}}
    P::Vector{T}
    Pf::Vector{T}
    q_local::Vector{Vector{Vector{T}}}
    factorization::Any
    # pure-path structures (constant per topology):
    scatter::SparseMatrixCSC{T,Int}      # nnz(K) × Σnactive² — nzval = scatter·V + spring_nzvec
    spring_nzvec::Vector{T}              # spring diagonal contributions in nzval layout
    free_embed::SparseMatrixCSC{T,Int}   # n_global × n_free — u = free_embed · u_free
    fef::FEFTable{T}                     # element loads as plain data (rebuilt by assemble_loads!)
    constraint::Union{Nothing,ConstraintMap{T}}   # rigid diaphragms (u_free = C·û), or nothing
end

# active slots of an element (positions 1:12 where the signature is true)
_active_slots(el::AbstractElement) = findall(collect(dof_signature(el)))
_active_slots(el::VariableElement) =
    vcat(findall(collect(_outer_signature(el))), 13:12+n_internal_dofs(el))

"""
    build_cache(model) -> AnalysisCache

The symbolic assembly pass: partition DOFs, group elements by concrete
type, build the free×free sparsity pattern from all active-slot pairs (plus
spring diagonals), freeze it, and invert it into per-element `nzmap`s so
numeric assembly is pure scatter with zero allocation.
"""
function build_cache(model::Model{T}) where {T}
    part = partition_dofs(model)
    g2f = part.global_to_free
    nfree = length(part.free)

    # group elements by concrete type: Asap's own types into a fixed tuple
    # (closed-set dispatch, see closed_set.jl), any other type dynamically
    ts = known_element_types(T)
    known_idxs = map(_ -> Int[], ts)
    other = Dict{DataType,Vector{Int}}()
    for (i, el) in enumerate(model.elements)
        k = _known_index(el, ts)
        if k > 0
            push!(known_idxs[k], i)
        elseif DYNAMIC_TYPES
            push!(get!(other, typeof(el), Int[]), i)
        else
            _closed_set_error()
        end
    end

    # collect the pattern: every free×free active-slot pair of every element
    I_ = Int[]
    J_ = Int[]
    known_protos = map((E, idxs) -> _group_pattern!(I_, J_, E, model, idxs, g2f), ts, known_idxs)
    other_protos = Tuple{DataType,Vector{Int},Vector{Vector{Int}},Vector{Vector{Int}}}[]
    if DYNAMIC_TYPES
        for (E, idxs) in other
            push!(other_protos, (E, idxs, _group_pattern!(I_, J_, E, model, idxs, g2f)...))
        end
    end
    for sp in model.springs
        s = node_dof_start(sp.node)
        for i in 1:6
            f = g2f[s+i]
            if sp.stiffness[i] > 0 && f > 0
                push!(I_, f)
                push!(J_, f)
            end
        end
    end

    K = sparse(I_, J_, zeros(T, length(I_)), nfree, nfree)
    fill!(nonzeros(K), zero(T))

    # invert the pattern: per-element nzval positions (the legacy AsapOptim
    # `all_inz` hack, now a first-class product of symbolic assembly)
    nzpos = _nz_position_lookup(K)
    groups = ElementGroup[]
    map(ts, known_idxs, known_protos) do E, idxs, proto
        isempty(idxs) || push!(groups, _element_group(E, model, idxs, proto[1], proto[2], g2f, nzpos))
        nothing
    end
    if DYNAMIC_TYPES && !isempty(other_protos)
        for (E, idxs, slots_all, gdofs_all) in other_protos
            push!(groups, _element_group(E, model, idxs, slots_all, gdofs_all, g2f, nzpos))
        end
        # groups in the order of their type names, as always (it fixes the
        # assembly order); the known types are already listed in that order
        sort!(groups; by=g -> string(eltype(g.elements)))
    end

    spring_entries = Tuple{Int,Int,Int}[]
    for (si, sp) in enumerate(model.springs)
        s = node_dof_start(sp.node)
        for i in 1:6
            f = g2f[s+i]
            if sp.stiffness[i] > 0 && f > 0
                push!(spring_entries, (nzpos(f, f), si, i))
            end
        end
    end

    # pure-path scatter: column c holds the c-th element-stiffness entry (in
    # group → element → column-major slot-pair order); row = its nzval slot
    sI = Int[]
    sJ = Int[]
    col = 0
    for g in groups, m in g.nzmap
        for pos in m
            col += 1
            if pos > 0
                push!(sI, pos)
                push!(sJ, col)
            end
        end
    end
    scatter = sparse(sI, sJ, ones(T, length(sI)), nnz(K), col)

    spring_nzvec = zeros(T, nnz(K))
    for (pos, si, i) in spring_entries
        spring_nzvec[pos] += T(model.springs[si].stiffness[i])
    end

    free_embed = sparse(part.free, collect(1:length(part.free)),
        ones(T, length(part.free)), part.n_global, length(part.free))

    q_local = Vector{Vector{Vector{T}}}(undef, length(model.elements))
    for (i, el) in enumerate(model.elements)
        q_local[i] = _esplit(_zero_q_local, el, ts, T)::Vector{Vector{T}}
    end

    return AnalysisCache{T}(part, groups, K, spring_entries,
        zeros(T, part.n_global), zeros(T, part.n_global),
        q_local, nothing,
        scatter, spring_nzvec, free_embed, FEFTable{T}(part.n_global),
        build_constraint(model, part, K))
end

# per segment, a zero local fixed-end-force vector (6 entries per node)
_zero_q_local(el::AbstractElement, ::Type{T}) where {T} =
    [zeros(T, 6 * length(nodes(el))) for _ in 1:n_segments(el)]

# symbolic pass 1 for the elements `idxs` (all of type E): their active slots
# and global DOFs, and their free×free slot pairs appended to (I_, J_)
function _group_pattern!(I_::Vector{Int}, J_::Vector{Int}, ::Type{E}, model::Model,
    idxs::Vector{Int}, g2f::Vector{Int}) where {E}
    slots_all = Vector{Vector{Int}}()
    gdofs_all = Vector{Vector{Int}}()
    for i in idxs
        el = model.elements[i]::E
        slots = _active_slots(el)
        g = element_global_dofs(el)[slots]
        push!(slots_all, slots)
        push!(gdofs_all, g)
        for a in eachindex(g), b in eachindex(g)
            fa = g2f[g[a]]
            fb = g2f[g[b]]
            if fa > 0 && fb > 0
                push!(I_, fa)
                push!(J_, fb)
            end
        end
    end
    return slots_all, gdofs_all
end

# symbolic pass 2: the ElementGroup of the elements `idxs` (all of type E),
# with their nzval maps into the frozen pattern and the pure-path mirrors
function _element_group(::Type{E}, model::Model, idxs::Vector{Int},
    slots_all::Vector{Vector{Int}}, gdofs_all::Vector{Vector{Int}},
    g2f::Vector{Int}, nzpos::F) where {E,F}
    nzmaps = Vector{Vector{Int}}()
    for g in gdofs_all
        n = length(g)
        m = Vector{Int}(undef, n * n)
        p = 0
        for b in 1:n, a in 1:n           # column-major over (a, b)
            p += 1
            fa = g2f[g[a]]
            fb = g2f[g[b]]
            m[p] = (fa > 0 && fb > 0) ? nzpos(fa, fb) : 0
        end
        push!(nzmaps, m)
    end
    els = Vector{E}([model.elements[i]::E for i in idxs])
    inodes = _node_index_matrix(els)
    i1 = inodes[1, :]
    i2 = inodes[end, :]
    rollangles = [el isa FrameElement || el isa VariableElement ? Float64(el.rollangle) : 0.0 for el in els]
    endss = Any[el isa FrameElement || el isa VariableElement ? el.ends :
                EndConditions(:fixedfixed) for el in els]
    ne = Base.length(els)
    Cinc = sparse([1:ne; 1:ne], [i1; i2], [fill(-1.0, ne); fill(1.0, ne)],
        ne, Base.length(model.nodes))
    quadedge = E <: ShellElement ? _quadedge_mask(els) : zeros(Bool, 0, ne)
    return ElementGroup{E}(els, idxs, slots_all, gdofs_all, nzmaps, i1, i2, inodes, rollangles, endss, Cinc, quadedge)
end

# per-edge "shares an edge with a quadrilateral" flags (drilling α == 1) of a
# group of shells, one column per element (filled directly: `reduce(hcat, …)`
# carries a size-mismatch message that prints vectors, which trim rejects)
function _quadedge_mask(els::Vector{E}) where {E<:ShellElement}
    m = Matrix{Bool}(undef, length(first(els).drilling), length(els))
    for (j, el) in enumerate(els), i in axes(m, 1)
        m[i, j] = el.drilling[i] == 1.0
    end
    return m
end

# N × nel node-index matrix of a concretely-typed element vector (every
# element of one concrete type has the same node count N)
function _node_index_matrix(els::Vector{E}) where {E<:AbstractElement}
    isempty(els) && return zeros(Int, 0, 0)
    N = length(nodes(first(els)))
    M = Matrix{Int}(undef, N, length(els))
    @inbounds for (e, el) in enumerate(els), (k, n) in enumerate(nodes(el))
        M[k, e] = n.index
    end
    return M
end

# closure looking up the nzval position of entry (i, j) in a CSC matrix
function _nz_position_lookup(K::SparseMatrixCSC)
    colptr = K.colptr
    rowval = K.rowval
    return function (i::Int, j::Int)
        r = searchsorted(view(rowval, colptr[j]:colptr[j+1]-1), i)
        isempty(r) && error("entry ($i, $j) not in the frozen sparsity pattern")
        return colptr[j] + first(r) - 1
    end
end
