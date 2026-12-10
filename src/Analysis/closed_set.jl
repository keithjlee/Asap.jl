#=
Closed-set element (and load) dispatch for the in-place analysis path.

`model.elements` is a `Vector{AbstractElement{T}}`, so every per-element call
on it is a run-time dispatch. Asap's own element types are a small, fixed set:
`_esplit` checks an element against each of them in turn (a chain of `isa`
tests on concrete types, which the compiler resolves statically) and calls
`f` on the concretely typed element. This keeps the per-element work type
stable (faster `process!`, no boxing) and makes the path compilable by
`juliac --trim` (no dynamic dispatch left on it).

Element and load types defined outside Asap still work: they reach the
generic fallback, a normal dynamic call. A trimmed program cannot contain that call,
so the fallback is switched off at compile time by the package preference
`dynamic_types = false` (set in the app's `LocalPreferences.toml`; see
`set_dynamic_types!`). With it off, an element or load outside the set throws.
=#

"""
    DYNAMIC_TYPES::Bool

Compile-time package preference `dynamic_types` (default `true`). When
`true`, element and load types outside Asap's own sets
([`known_element_types`](@ref)) are analysed through a generic (dynamically
dispatched) path. Set it to
`false` only for programs compiled with `juliac --trim`, which cannot contain
dynamic dispatch: elements and loads outside the sets then throw an
`ArgumentError`.
Change it with [`set_dynamic_types!`](@ref) (takes effect after a restart).
"""
const DYNAMIC_TYPES = @load_preference("dynamic_types", true)::Bool

"""
    set_dynamic_types!(on::Bool)

Write the `dynamic_types` preference to the active project's
`LocalPreferences.toml` (see [`DYNAMIC_TYPES`](@ref)). Restart Julia for it
to take effect. `false` is meant for `juliac --trim` builds only.
"""
function set_dynamic_types!(on::Bool)
    @set_preferences!("dynamic_types" => on)
    @info "Asap: dynamic_types = $on; restart Julia for it to take effect"
    return on
end

"""
    DEFAULT_SOLVER::String

Compile-time package preference `default_solver`: the solver-seam backend
used when a solve names none (`solver = nothing`). `"cholmod"` (the default)
is SuiteSparse's sparse Cholesky, with LDLᵀ when K is not positive definite;
`"banded"` is [`BandedSolver`](@ref), in plain Julia, which a program
compiled with `juliac --trim=safe` needs (it cannot contain CHOLMOD).
Change it with [`set_default_solver!`](@ref) (takes effect after a restart).
"""
const DEFAULT_SOLVER = @load_preference("default_solver", "cholmod")::String
DEFAULT_SOLVER in ("cholmod", "banded") || error(
    "Asap: the default_solver preference must be \"cholmod\" or \"banded\", not \"$DEFAULT_SOLVER\"")
const BANDED_DEFAULT = DEFAULT_SOLVER == "banded"

"""
    set_default_solver!(name::String)

Write the `default_solver` preference (`"cholmod"` or `"banded"`, see
[`DEFAULT_SOLVER`](@ref)) to the active project's `LocalPreferences.toml`.
Restart Julia for it to take effect.
"""
function set_default_solver!(name::String)
    name in ("cholmod", "banded") || throw(ArgumentError("default_solver must be \"cholmod\" or \"banded\""))
    @set_preferences!("default_solver" => name)
    @info "Asap: default_solver = $name; restart Julia for it to take effect"
    return name
end

@noinline _solver_set_error() = throw(ArgumentError(
    "the factorization was made by a solver backend other than Asap's own, and this " *
    "build has the dynamic_types preference off (a trimmed program cannot call other backends)"))

"""
    known_element_types(T) -> Tuple

Asap's own concrete element types for number type `T`, in the order
`string(E)` sorts them (the order `process!` has always grouped elements in,
which fixes the assembly order and so the bits of every result).
"""
known_element_types(::Type{T}) where {T} = (
    FrameElement{T,RigiditySection{T}}, FrameElement{T,Section{T}},
    LinkElement{T},
    ShellElement{T,3,ShellRigiditySection{T}}, ShellElement{T,3,ShellSection{T}},
    ShellElement{T,4,ShellRigiditySection{T}}, ShellElement{T,4,ShellSection{T}},
    TrussElement{T,RigiditySection{T}}, TrussElement{T,Section{T}},
    VariableElement{T})

"""
    known_load_types(T) -> Tuple
    known_section_types(T) -> Tuple

Asap's own concrete load and frame-section types for number type `T`
(closed-set dispatch over `model.loads` and over a `VariableElement`'s
segment sections, like [`known_element_types`](@ref) for elements; the order
does not matter here).
"""
known_section_types(::Type{T}) where {T} = (RigiditySection{T}, Section{T})

known_load_types(::Type{T}) where {T} = (AreaLoad{T}, DistributedLoad{T}, NodeForce{T},
    NodeMoment{T}, PointLoad{T}, PointMoment{T}, SelfWeight{T})

# `f(el, args...)` with `el` concretely typed: an `isa` chain over the known
# types `ts`, then the generic fallback (or, with dynamic elements off, an
# error). `f` must be a function, not a closure that captures a variable the
# caller reassigns (that boxes it); pass such values through `args`.
@inline _esplit(f::F, el, ts::Tuple, args::Vararg{Any,N}) where {F,N} =
    el isa first(ts) ? f(el::first(ts), args...) : _esplit(f, el, Base.tail(ts), args...)
@inline _esplit(f::F, el, ::Tuple{}, args::Vararg{Any,N}) where {F,N} =
    DYNAMIC_TYPES ? f(el, args...) : _closed_set_error()

# 1-based position of el's type in ts, or 0 when it is not one of them
@inline _known_index(el, ts::Tuple, k::Int = 1) =
    el isa first(ts) ? k : _known_index(el, Base.tail(ts), k + 1)
@inline _known_index(el, ::Tuple{}, k::Int = 1) = 0

# (no type name in the message: naming an abstractly typed value is a dynamic
# call, which is what a trimmed build cannot make)
@noinline _closed_set_error() = throw(ArgumentError(
    "an element or load is not one of Asap's own types, and this build " *
    "has the dynamic_types preference off (a trimmed program cannot analyse other types)"))

"""
    foreach_element(f, elements, args...)

Call `f(el, args...)` for each element with `el` concretely typed (closed-set
dispatch, see [`known_element_types`](@ref)). Returns `nothing`.
"""
function foreach_element(f::F, elements::AbstractVector{<:AbstractElement{T}},
    args::Vararg{Any,N}) where {F,T,N}
    ts = known_element_types(T)
    for el in elements
        _esplit(f, el, ts, args...)
    end
    return nothing
end
