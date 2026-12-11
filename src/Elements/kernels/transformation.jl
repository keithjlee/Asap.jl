#=
Geometric transformation kernels.

Pure functions of plain values (positions in, SMatrix out) so the identical
code serves the in-place fast path, the pure AD path, and any scalar type.
=#

"""
    local_frame(x1, x2, rollangle; tol = 1e-6) -> SMatrix{3,3}

Rotation matrix `Λ` from global to element-local coordinates for a line
element from position `x1` to `x2` with roll angle `rollangle`.

The rows of `Λ` are the element's local unit axes expressed in global
coordinates:

- row 1: local x — along the element, from start to end
- row 2: local y — a transverse axis; with `rollangle = π/2` (the constructor
  default) it aligns with "strong-axis bending carries vertical load" for
  typical members
- row 3: local z — completes the right-handed triad

`rollangle` [rad] rotates the local y–z pair about the element axis — the "roll" of
the section. `tol` triggers the special-case frame for members parallel to
the global Y axis, where the general formula degenerates (its denominator
`√(CXx² + CZx²)` → 0).

The math reproduces the legacy `R!` exactly (same branch tolerance, same
special case), so transformation matrices match the pinned characterization
oracles to machine precision.
"""
function local_frame(x1::AbstractVector{<:Real}, x2::AbstractVector{<:Real}, rollangle::Real; tol::Real=1e-6)
    v = SVector{3}(x2) - SVector{3}(x1)
    x = v / norm(v)
    CXx, CYx, CZx = x

    cosroll = cos(rollangle)
    sinroll = sin(rollangle)

    # cross(x, globalY) = (−CZx, 0, CXx); small norm ⇒ member parallel to global Y
    if sqrt(CZx^2 + CXx^2) < tol
        return SMatrix{3,3}(
            0.0, -CYx * cosroll, CYx * sinroll,   # column 1
            CYx, 0.0, 0.0,               # column 2
            0.0, sinroll, cosroll,                 # column 3
        )
    else
        d = sqrt(CXx^2 + CZx^2)
        b1 = (-CXx * CYx * cosroll - CZx * sinroll) / d
        b2 = d * cosroll
        b3 = (-CYx * CZx * cosroll + CXx * sinroll) / d
        c1 = (CXx * CYx * sinroll - CZx * cosroll) / d
        c2 = -d * sinroll
        c3 = (CYx * CZx * sinroll + CXx * cosroll) / d

        return SMatrix{3,3}(
            CXx, b1, c1,   # column 1
            CYx, b2, c2,   # column 2
            CZx, b3, c3,   # column 3
        )
    end
end

"""
    element_length(x1, x2) -> T

Distance between the element's end positions [length].
"""
element_length(x1::AbstractVector{<:Real}, x2::AbstractVector{<:Real}) =
    norm(SVector{3}(x2) - SVector{3}(x1))

"""
    transform_to_global(k_local::SMatrix{12,12}, Λ::SMatrix{3,3}) -> SMatrix{12,12}

Rotate an element stiffness matrix from local to global coordinates:
`K = Rᵀ k R` where `R = blockdiag(Λ, Λ, Λ, Λ)`.

Computed blockwise over the sixteen 3×3 sub-blocks (`K[a,b] = Λᵀ k[a,b] Λ`)
— the same numbers as the dense triple product (bit for bit, `Float64` and
ForwardDiff duals) at a quarter of the arithmetic; pure, stack-allocated and
AD-transparent.
"""
@generated function transform_to_global(k::SMatrix{12,12}, Λ::SMatrix{3,3})
    # (Rᵀ k) R block by block (K[a,b] = Λᵀ k[a,b] Λ), each entry the chain over
    # its three nonzero terms, in the order the dense product accumulates them
    # (its other terms are exact zeros): the same numbers at a quarter of the
    # arithmetic, and no 12×12 product, which StaticArrays forms in an `MMatrix`
    # through pointer stores (one byte at a time in a WebAssembly build).
    # IEEE floats: the dense product's loop fuses every step where the hardware
    # has FMA, so the chain is written with `fma` there (`_fmac`); left to
    # `muladd`, LLVM's vectorizer regroups straight-line code and fuses some
    # steps the other way. Other numbers (ForwardDiff duals) keep `muladd`, and an
    # entry whose first nonzero term is not its first starts as the dense product
    # does, `muladd(x, y, ±0)`, which ForwardDiff rounds differently from `x * y`
    # in the partials.
    ieee = eltype(k) <: Base.IEEEFloat && eltype(Λ) <: Base.IEEEFloat
    f = ieee ? :_fmac : :muladd
    P = Expr(:block)
    for j in 1:12, i in 1:12    # P = Rᵀ k: P[i,j] = Σₚ Λ[p,i′] k[3a+p, j]
        a, i′ = divrem(i - 1, 3)
        first = a == 0 || ieee ? :(Λp[1, $(i′ + 1)] * k[$(3a + 1), $j]) : :(muladd(Λp[1, $(i′ + 1)], k[$(3a + 1), $j], z))
        push!(P.args, :($(Symbol(:p_, i, :_, j)) = $f(Λp[3, $(i′ + 1)], k[$(3a + 3), $j],
            $f(Λp[2, $(i′ + 1)], k[$(3a + 2), $j], $first))))
    end
    K = Any[]
    for j in 1:12, i in 1:12    # K = P R: K[i,j] = Σᵣ P[i, 3b+r] Λ[r,j′]
        b, j′ = divrem(j - 1, 3)
        p(r) = Symbol(:p_, i, :_, 3b + r)
        first = b == 0 || ieee ? :($(p(1)) * Λp[1, $(j′ + 1)]) : :(muladd($(p(1)), Λp[1, $(j′ + 1)], z))
        push!(K, :($f($(p(3)), Λp[3, $(j′ + 1)], $f($(p(2)), Λp[2, $(j′ + 1)], $first))))
    end
    return quote
        # Λ in the element type the Float64 block selectors gave R (exact)
        Λp = SMatrix{3,3,promote_type(Float64, eltype(Λ))}(Λ)
        z = zero(promote_type(eltype(Λp), eltype(k)))
        @inbounds begin
            $P
            SMatrix{12,12}(tuple($(K...)))
        end
    end
end

# x * y + z fused where the hardware has FMA (as LLVM fuses the dense product's
# `muladd` loop there), else `muladd` (unfused in a WebAssembly build, as the
# dense product was there): the same test Base's `fma` makes
@inline _fmac(x::T, y::T, z::T) where {T<:Base.IEEEFloat} =
    Core.Intrinsics.have_fma(T) ? fma(x, y, z) : muladd(x, y, z)
@inline _fmac(x::Real, y::Real, z::Real) = _fmac(promote(x, y, z)...)
