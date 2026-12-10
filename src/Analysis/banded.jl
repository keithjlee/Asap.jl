#=
A built-in banded LDLᵀ backend for the solver seam, in plain Julia.

CHOLMOD (the default) is a C library behind a wrapper that a `juliac
--trim=safe` program cannot compile, and that WebAssembly cannot call. This
backend needs neither: it reorders the free DOFs to a small bandwidth
(reverse Cuthill–McKee), stores the lower band of K, and factors it as
L·D·Lᵀ without pivoting, the same factorization CHOLMOD falls back to when K
is not positive definite. The cost is n·kd² for a half-bandwidth kd, so it
suits models whose DOFs order into a narrow band (beams, frames, strips of
shells); CHOLMOD stays the better choice for large two- and
three-dimensional meshes.
=#

"""
    BandedSolver()

The built-in banded LDLᵀ backend of the solver seam, in plain Julia (no C
library). Use it for small or narrow models, and in programs compiled with
`juliac --trim=safe`, which cannot contain CHOLMOD:

    solve!(model; solver = BandedSolver())
    solve_cases!(model; solver = BandedSolver())

The free DOFs are reordered (reverse Cuthill–McKee, or the natural order when
that is narrower) and the band of K is factored as L·D·Lᵀ without pivoting,
which handles indefinite as well as positive-definite K. A zero pivot throws
`LinearAlgebra.ZeroPivotException`, like CHOLMOD's LDLᵀ; a nearly singular K
gives non-finite or huge displacements, as with CHOLMOD. The ordering is
found once per topology; later solves only refactor the values.

To make it the default for every solve that names no solver, set the
`default_solver` preference to `"banded"` ([`set_default_solver!`](@ref)).
"""
struct BandedSolver end

"""
    BandedLDLt{T}

A banded L·D·Lᵀ factorization of a symmetric sparse matrix (see
[`BandedSolver`](@ref)). Column `j` of `AB` holds `D[j]` in row 1 and
`L[j+r, j]` in row `1 + r` (`r = 1:kd`), in the permuted order `perm`.
"""
struct BandedLDLt{T}
    n::Int
    kd::Int                 # half-bandwidth in the permuted order
    perm::Vector{Int}       # permuted position → original index
    iperm::Vector{Int}      # original index → permuted position
    nzmap::Vector{Int}      # K.nzval position → linear index into AB (0: lower triangle, skipped)
    AB::Matrix{T}           # (kd + 1) × n band storage, factored in place
end

function BandedLDLt(K::SparseMatrixCSC{T}) where {T}
    n = LinearAlgebra.checksquare(K)
    perm = _band_ordering(K)
    iperm = invperm(perm)
    kd = _half_bandwidth(K, iperm)
    rows = rowvals(K)
    nzmap = zeros(Int, nnz(K))
    ld = kd + 1
    @inbounds for j in 1:n, p in nzrange(K, j)
        i = rows[p]
        i <= j || continue                      # the upper triangle defines K (as Symmetric(K) reads it)
        a, b = iperm[i], iperm[j]
        lo, hi = min(a, b), max(a, b)           # lower-band entry (hi, lo)
        nzmap[p] = (lo - 1) * ld + (hi - lo + 1)
    end
    F = BandedLDLt{T}(n, kd, perm, iperm, nzmap, zeros(T, ld, n))
    return _banded_factor!(F, K)
end

# half-bandwidth of K's pattern in the order `iperm`
function _half_bandwidth(K::SparseMatrixCSC, iperm::Vector{Int})
    rows = rowvals(K)
    kd = 0
    @inbounds for j in 1:size(K, 2), p in nzrange(K, j)
        kd = max(kd, abs(iperm[rows[p]] - iperm[j]))
    end
    return kd
end

# reverse Cuthill–McKee, kept only when it narrows the band
function _band_ordering(K::SparseMatrixCSC)
    n = size(K, 1)
    natural = collect(1:n)
    n <= 2 && return natural
    rcm = _rcm(K)
    return _half_bandwidth(K, invperm(rcm)) < _half_bandwidth(K, natural) ? rcm : natural
end

"""
    _rcm(K) -> perm

Reverse Cuthill–McKee ordering of the symmetric pattern of `K` (either
triangle may be stored): each connected component is numbered breadth-first
from a pseudo-peripheral node, neighbours in increasing degree, and the whole
order is reversed.
"""
function _rcm(K::SparseMatrixCSC)
    n = size(K, 1)
    xadj, adj = _symmetric_adjacency(K)
    deg = [xadj[v+1] - xadj[v] for v in 1:n]
    visited = falses(n)
    order = Int[]
    sizehint!(order, n)
    level = zeros(Int, n)
    buf = Int[]
    for s0 in sortperm(deg)
        visited[s0] && continue
        s = _pseudo_peripheral(s0, xadj, adj, deg, visited, level)
        head = length(order) + 1
        push!(order, s)
        visited[s] = true
        while head <= length(order)
            v = order[head]
            head += 1
            empty!(buf)
            for q in xadj[v]:(xadj[v+1]-1)
                w = adj[q]
                visited[w] || (visited[w] = true; push!(buf, w))
            end
            sort!(buf; by = w -> deg[w])
            append!(order, buf)
        end
    end
    return reverse!(order)
end

# adjacency (CSR, no self loops) of the symmetrised pattern of K
function _symmetric_adjacency(K::SparseMatrixCSC)
    n = size(K, 1)
    rows = rowvals(K)
    I = Int[]
    J = Int[]
    @inbounds for j in 1:n, p in nzrange(K, j)
        i = rows[p]
        i == j && continue
        push!(I, i, j)
        push!(J, j, i)
    end
    G = sparse(I, J, trues(length(I)), n, n)    # duplicates combine; only the pattern is used
    return G.colptr, rowvals(G)
end

# George–Liu: breadth-first from s, restart from a lowest-degree node of the
# last level while the eccentricity grows; nodes in `visited` are ignored
function _pseudo_peripheral(s::Int, xadj, adj, deg, visited, level)
    ecc = -1
    while true
        last, e = _bfs_last_level(s, xadj, adj, deg, visited, level)
        e <= ecc && return s
        ecc = e
        last == s && return s
        s = last
    end
end

function _bfs_last_level(s::Int, xadj, adj, deg, visited, level)
    queue = [s]
    level[s] = 1
    marked = Int[s]
    head = 1
    while head <= length(queue)
        v = queue[head]
        head += 1
        for q in xadj[v]:(xadj[v+1]-1)
            w = adj[q]
            (visited[w] || level[w] != 0) && continue
            level[w] = level[v] + 1
            push!(queue, w)
            push!(marked, w)
        end
    end
    e = level[queue[end]]
    best = queue[end]
    for v in queue
        level[v] == e && deg[v] < deg[best] && (best = v)
    end
    for v in marked
        level[v] = 0
    end
    return best, e
end

# load K's values into the band and factor in place: right-looking LDLᵀ,
# each column's update of the next kd columns runs down contiguous memory
function _banded_factor!(F::BandedLDLt{T}, K::SparseMatrixCSC) where {T}
    AB, kd, n = F.AB, F.kd, F.n
    fill!(AB, zero(T))
    vals = nonzeros(K)
    @inbounds for p in eachindex(F.nzmap)
        m = F.nzmap[p]
        m == 0 || (AB[m] = vals[p])
    end
    @inbounds for j in 1:n
        d = AB[1, j]
        iszero(d) && throw(LinearAlgebra.ZeroPivotException(F.perm[j]))
        m = min(kd, n - j)
        for r in 1:m                            # l = column j of L below the diagonal
            AB[1+r, j] /= d
        end
        for c in 1:m                            # A[j+c:j+m, j+c] -= l[c:m] · l[c] · d
            t = AB[1+c, j] * d
            @simd for r in c:m
                AB[1+r-c, j+c] -= AB[1+r, j] * t
            end
        end
    end
    return F
end

# solve in place on the permuted right-hand side(s)
function _banded_solve!(F::BandedLDLt, X::AbstractVecOrMat)
    AB, kd, n = F.AB, F.kd, F.n
    @inbounds for k in axes(X, 2)
        for j in 1:n                            # L y = b
            xj = X[j, k]
            for r in 1:min(kd, n - j)
                X[j+r, k] -= AB[1+r, j] * xj
            end
        end
        for j in 1:n                            # D z = y
            X[j, k] /= AB[1, j]
        end
        for j in n:-1:1                         # Lᵀ x = z
            s = X[j, k]
            for r in 1:min(kd, n - j)
                s -= AB[1+r, j] * X[j+r, k]
            end
            X[j, k] = s
        end
    end
    return X
end

function Base.:\(F::BandedLDLt{T}, b::AbstractVector{S}) where {T,S}
    X = Vector{promote_type(T, S)}(b[F.perm])
    _banded_solve!(F, X)
    x = similar(X)
    x[F.perm] = X
    return x
end

function Base.:\(F::BandedLDLt{T}, B::AbstractMatrix{S}) where {T,S}
    X = Matrix{promote_type(T, S)}(B[F.perm, :])
    _banded_solve!(F, X)
    out = similar(X)
    out[F.perm, :] = X
    return out
end

Base.size(F::BandedLDLt) = (F.n, F.n)
Base.size(F::BandedLDLt, i::Integer) = i <= 2 ? F.n : 1

# --- the seam ---

_factorize(s::BandedSolver, K::SparseMatrixCSC) = FactorizationCache(s, BandedLDLt(K), nothing)

function _refactorize!(::BandedSolver, fc::FactorizationCache, K::SparseMatrixCSC{T}) where {T}
    F = fc.F
    if F isa BandedLDLt{T} && length(F.nzmap) == nnz(K)
        _banded_factor!(F, K)
    else
        fc.F = BandedLDLt(K)                    # new number type or pattern
    end
    return fc
end

function _backsolve(::BandedSolver, fc::FactorizationCache, b::AbstractVecOrMat{T}) where {T}
    F = fc.F
    F isa BandedLDLt{T} && return F \ b
    DYNAMIC_TYPES || _solver_set_error()
    return F \ b                                # factor and right-hand side of different number types
end
