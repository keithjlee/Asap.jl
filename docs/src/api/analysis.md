# Analysis and solving

DOF partitioning, the analysis cache, assembly, the in-place solve, and load cases/combinations/envelopes.

```@autodocs
Modules = [Asap]
Pages = ["Analysis/dofs.jl", "Analysis/symbolic.jl", "Analysis/assemble.jl", "Analysis/solve.jl", "Analysis/banded.jl", "Analysis/cases.jl"]
Private = false
```

## Internals

```@docs
Asap.FactorizationCache
Asap.BandedLDLt
```

## Compiled programs (`juliac --trim`)

Two compile-time package preferences, set in a program's `LocalPreferences.toml` (see [Solver backends](@ref)).

```@docs
Asap.DYNAMIC_TYPES
Asap.set_dynamic_types!
Asap.DEFAULT_SOLVER
Asap.set_default_solver!
Asap.known_element_types
Asap.known_section_types
```
