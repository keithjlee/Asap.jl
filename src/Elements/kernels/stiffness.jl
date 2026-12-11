#=
Element stiffness kernels.

One general formulation — the Monforton–Wu fixity-factor beam with end
springs — replaces the five closed-form release matrices of the legacy
library. The classical releases are exact limits (verified against the
pinned legacy matrices in the characterization suite); intermediate spring
values model semi-rigid connections and are differentiable design variables.

All kernels are pure functions of plain values returning SMatrix — shared by
the in-place assembler and the pure AD path.

Local DOF order (12): [u1x u1y u1z θ1x θ1y θ1z u2x u2y u2z θ2x θ2y θ2z]
Bending in the local x–y plane (EIx, the strong axis) couples DOFs
(u_y, θ_z); bending in the local x–z plane (EIy) couples (u_z, θ_y) with
opposite-signed off-diagonal terms — the legacy sign convention, preserved.
=#

"""
    fixity_factor(k, EI, L) -> p ∈ [0, 1]

Monforton–Wu fixity factor for a rotational end spring of stiffness `k`
[force·length/rad] on a member of flexural rigidity `EI` and length `L`:

    p = 1 / (1 + 3EI / (k·L))

`p = 1` is a rigid connection (`k = ∞`), `p = 0` an ideal hinge (`k = 0`).
The infinite and zero cases branch explicitly so automatic differentiation
never propagates through `Inf` (which would produce NaN partials).
"""
function fixity_factor(k::Real, EI::Real, L::Real)
    isinf(k) && return one(promote_type(typeof(EI), typeof(L)))
    iszero(k) && return zero(promote_type(typeof(EI), typeof(L)))
    return 1 / (1 + 3 * EI / (k * L))
end

"""
    series_rigidity(direct, k1, k2) -> k_eff

Effective stiffness of a member stiffness `direct` (e.g. `EA/L` or `GJ/L`)
in series with two end springs `k1`, `k2` — the axial/torsional analogue of
the fixity factor:

    k_eff = 1 / (1/direct + 1/k1 + 1/k2)

Rigid springs (`Inf`) drop out; a zero spring at either end releases the
action entirely (`k_eff = 0`). Zero/infinite cases branch explicitly for AD
safety.
"""
function series_rigidity(direct::T, k1::Real, k2::Real) where {T<:Real}
    (iszero(k1) || iszero(k2)) && return zero(T)
    c = 1 / direct
    isinf(k1) || (c += 1 / k1)
    isinf(k2) || (c += 1 / k2)
    return 1 / c
end

"""
    bending_block(EI, L, p1, p2; flip = false) -> SMatrix{4,4}

Monforton–Wu condensed bending stiffness on the DOF set
`(v₁, θ₁, v₂, θ₂)` — transverse displacement and bending rotation at each
end — for a beam of flexural rigidity `EI`, length `L`, and end fixity
factors `p1`, `p2` (see [`fixity_factor`](@ref)):

    EI / (L³(4 − p₁p₂)) ×
    ⎡ 12(p₁+p₂+p₁p₂)   6L·p₁(2+p₂)    −12(p₁+p₂+p₁p₂)   6L·p₂(2+p₁) ⎤
    ⎢                  12L²·p₁        −6L·p₁(2+p₂)      6L²·p₁p₂    ⎥
    ⎢       (sym)                     12(p₁+p₂+p₁p₂)    −6L·p₂(2+p₁)⎥
    ⎣                                                   12L²·p₂     ⎦

At `p₁ = p₂ = 1` this is the classical `[12, 6L, 4L², 2L²]·EI/L³` block; at
`p = 0` the corresponding rotation decouples exactly as in the legacy
release matrices.

`flip = true` negates the displacement–rotation coupling terms — the sign
convention for bending in the local x–z plane (positive rotation about
local y pairs with negative transverse-z shear coupling), matching the
legacy `Iy` block.
"""
function bending_block(EI::Real, L::Real, p1::Real, p2::Real; flip::Bool=false)
    den = L^3 * (4 - p1 * p2)
    c = EI / den

    k11 = 12 * (p1 + p2 + p1 * p2) * c
    k12 = 6 * L * p1 * (2 + p2) * c
    k14 = 6 * L * p2 * (2 + p1) * c
    k22 = 12 * L^2 * p1 * c
    k24 = 6 * L^2 * p1 * p2 * c
    k44 = 12 * L^2 * p2 * c

    s = flip ? -1 : 1
    k12 *= s
    k14 *= s
    # (2,3) and (3,4) couplings are −k12, −k14 before the flip; sign carried through

    return SMatrix{4,4}(
        k11, k12, -k11, k14,
        k12, k22, -k12, k24,
        -k11, -k12, k11, -k14,
        k14, k24, -k14, k44,
    )
end

"""
    local_stiffness(section, L, ends::EndConditions) -> SMatrix{12,12}

Element stiffness matrix in LOCAL coordinates for a 3D frame element of
length `L` with cross-section `section` and end conditions `ends`.

Composed from four independent actions, each consuming one rigidity
accessor of the section contract:

- axial (`EA`): series combination with the end axial springs
- torsion (`GJ`): series combination with the end torsional springs
- bending in the local x–y plane (`EIx`): Monforton–Wu block with fixity
  factors from the end `kz` rotational springs
- bending in the local x–z plane (`EIy`): Monforton–Wu block (sign-flipped
  couplings) with fixity factors from the end `ky` springs

The five classical releases reproduce the legacy closed-form matrices
exactly (characterization-tested); any other spring values give a
semi-rigid member.
"""
function local_stiffness(section::AbstractSection, L::Real, ends::EndConditions)
    ea = EA(section)
    eix = EIx(section)
    eiy = EIy(section)
    gj = GJ(section)

    ka = series_rigidity(ea / L, ends.e1.kx, ends.e2.kx)
    kt = series_rigidity(gj / L, ends.e1.kt, ends.e2.kt)

    # x–y plane bending (strong axis EIx): rotations about local z
    pz1 = fixity_factor(ends.e1.kz, eix, L)
    pz2 = fixity_factor(ends.e2.kz, eix, L)
    Bz = bending_block(eix, L, pz1, pz2)

    # x–z plane bending (weak axis EIy): rotations about local y, flipped signs
    py1 = fixity_factor(ends.e1.ky, eiy, L)
    py2 = fixity_factor(ends.e2.ky, eiy, L)
    By = bending_block(eiy, L, py1, py2; flip=true)

    # place each action block at its local DOF slots: the entries of the selector
    # embedding `S * B * Sᵀ`, without forming it (see `_embed12`)
    pair = SMatrix{2,2}(1, -1, -1, 1)
    return _embed12(Val(((1, 7), (4, 10), (2, 6, 8, 12), (3, 5, 9, 11))),
        (ka * pair, kt * pair, Bz, By))
end

# _embed12(Val(slots), blocks) -> SMatrix{12,12}
#
# The 12×12 matrix holding each square block `blocks[b]` at the local DOF slots
# `slots[b]` (entry `(p, q)` of the block at `(slots[b][p], slots[b][q])`) and
# zero elsewhere: the sum of the selector embeddings `S_b * blocks[b] * S_bᵀ`, where
# column `p` of `S_b` is the unit vector of slot `slots[b][p]`, with the same values
# and element type (promoted with `Float64`, as the `Float64` selectors promote it).
#
# Each entry of such an embedding is one product with `1.0` plus exact zeros, so
# placing the entries gives the same numbers (up to the sign of a zero) without
# the 12×12 products. Those cost far more arithmetic than the placement, and
# StaticArrays forms a 12×12 product in an `MMatrix` through pointer stores, which a
# WebAssembly build (WasmCodegen) performs one byte at a time. The slots of
# different blocks must be disjoint. Pure (no mutation): AD-transparent.
@generated function _embed12(::Val{slots}, blocks::Tuple) where {slots}
    entries = Any[:z for _ in 1:12, _ in 1:12]
    for (b, idx) in enumerate(slots), (q, j) in enumerate(idx), (p, i) in enumerate(idx)
        entries[i, j] = :(convert(T, blocks[$b][$p, $q]))
    end
    return quote
        # promoted in the function body, not the generator: a generator does not
        # see promotion rules defined after Asap (ForwardDiff's Dual)
        T = promote_type(Float64, map(eltype, blocks)...)
        # the zeros as a product, as the selector products made them: constant
        # zeros become integer stores (`store i64 0`) whose type Enzyme's reverse
        # mode cannot deduce (EnzymeNoTypeError)
        @inbounds z = zero(T) * convert(T, blocks[1][1, 1])
        @inbounds SMatrix{12,12,T,144}(tuple($(entries...)))
    end
end

"""
    truss_stiffness(section, x1, x2) -> SMatrix{6,6}

GLOBAL-coordinate stiffness of an axial-only (truss) element between
positions `x1` and `x2`: `EA/L · [nnᵀ −nnᵀ; −nnᵀ nnᵀ]` where `n` is the
unit vector along the element.

Returned directly in global coordinates on the 6 translational DOFs
(3 per node) — a truss element never touches rotational DOF slots, which is
what keeps those slots inactive (and out of the solve) in truss-only models.
"""
function truss_stiffness(section::AbstractSection, x1::AbstractVector{<:Real}, x2::AbstractVector{<:Real})
    v = SVector{3}(x2) - SVector{3}(x1)
    L = norm(v)
    n = v / L
    B = (EA(section) / L) * (n * n')
    # static block assembly: `[B -B; -B B]` (hvcat) would fall back to a
    # heap-allocated Matrix and break the zero-allocation assembly contract
    return hcat(vcat(B, -B), vcat(-B, B))
end

"""
    frame_stiffness(section, ends, x1, x2, rollangle) -> SMatrix{12,12}

GLOBAL-coordinate stiffness of a 3D frame element: the local
[`local_stiffness`](@ref) rotated through [`local_frame`](@ref) via
[`transform_to_global`](@ref). Pure function of positions and properties —
the single kernel shared by the in-place and AD assembly paths.
"""
function frame_stiffness(section::AbstractSection, ends::EndConditions,
    x1::AbstractVector{<:Real}, x2::AbstractVector{<:Real}, rollangle::Real)
    return _frame_K_plain(_stiffness_rigidities(section), _end_springs(ends),
        _sv3(x1), _sv3(x2), rollangle)
end

# ── plain-data form of the frame kernels ────────────────────────────────────
# The kernels on plain static vectors (rigidities, end springs, positions) —
# the targets of the reverse-mode rules in ext/AsapFrameADExt.jl (a local
# ForwardDiff Jacobian of the SAME kernel instead of a scalar Zygote trace).
# Section and end conditions are rebuilt as a `RigiditySection` /
# `EndConditions` holding the identical accessor values, so the arithmetic —
# and the result, bitwise — is the same as calling the kernel on the
# original structs.

# (EA, EIx, EIy, GJ) [force], [force·length²] — what `local_stiffness` reads
@inline _stiffness_rigidities(s::AbstractSection) = SVector(EA(s), EIx(s), EIy(s), GJ(s))

# the eight end-spring stiffnesses (start kx, kt, ky, kz; end kx, kt, ky, kz)
@inline _end_springs(e::EndConditions) =
    SVector(e.e1.kx, e.e1.kt, e.e1.ky, e.e1.kz, e.e2.kx, e.e2.kt, e.e2.ky, e.e2.kz)
@inline _end_conditions(k::SVector{8}) =
    EndConditions(EndSprings(k[1], k[2], k[3], k[4]), EndSprings(k[5], k[6], k[7], k[8]))

function _frame_K_plain(r::SVector{4}, k::SVector{8}, x1::SVector{3}, x2::SVector{3}, rollangle::Real)
    L = element_length(x1, x2)
    Λ = local_frame(x1, x2, rollangle)
    sec = RigiditySection(r[1], r[2], r[3], r[4], zero(r[1]))
    return transform_to_global(local_stiffness(sec, L, _end_conditions(k)), Λ)
end
