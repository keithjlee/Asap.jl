# Asap v1.0 test suite.
#
# The regression backbone is the Phase 0 characterization data (exact
# numerics pinned from the legacy v0.2.x implementation and from the
# DiffAnalysis_2024 publication environment). Deliberate deviations from
# legacy behavior are asserted explicitly where they occur.

using Asap
using Test
using LinearAlgebra
using SparseArrays
using StaticArrays
using Zygote            # loads ChainRulesCore → activates AsapChainRulesExt
using FiniteDifferences

include("newcore/harness.jl")                               # AsapNext = Asap alias
include(joinpath(@__DIR__, "characterization", "fixtures.jl"))

const CHAR_RELEASES = [:fixedfixed, :fixedfree, :freefixed, :freefree, :joist]

@testset "Asap v1.0" begin
    include("newcore/test_materials.jl")
    include("newcore/test_nodes_ends.jl")
    include("newcore/test_kernels.jl")
    include("newcore/test_elements.jl")
    include("newcore/test_pipeline.jl")
    include("newcore/test_loads.jl")
    include("newcore/test_variable.jl")
    include("newcore/test_ad.jl")
    include("newcore/test_design_loads.jl")
    include("newcore/test_forward.jl")
    include("newcore/test_frame_ad_rules.jl")      # after test_forward: needs ForwardDiff loaded
    include("characterization/test_publication.jl")

    # AsapToolkit oracles: consumed by the Phase 3 recovery tests
    include(joinpath(@__DIR__, "characterization", "fixtures_toolkit.jl"))
    @testset "toolkit fixtures file" begin
        @test TOOLKIT_FIXTURES isa Dict{String,Any}
        @test length(TOOLKIT_FIXTURES) >= 80
    end
    include("newcore/test_recovery.jl")
    include("newcore/test_cases.jl")
    include("newcore/test_support_loads.jl")         # nodal loads applied at a support enter its reaction
    include("newcore/test_generation.jl")
    include("newcore/test_solvers.jl")
    include("newcore/test_fdm.jl")
    include("newcore/test_nnode.jl")
    include("newcore/test_closed_set.jl")          # closed-set dispatch (after test_nnode: uses _nnode_models)
    include("newcore/test_shell_membrane.jl")
    include("newcore/test_shell_plate.jl")
    include("newcore/test_shell_loads_results.jl")
    include("newcore/test_shell_mesh_links.jl")
    include("newcore/test_diaphragm.jl")
    include("newcore/test_shell_ad.jl")
    include("newcore/test_group_ad_rules.jl")      # linear-cost Zygote group rules
    include("newcore/test_shell_parity.jl")
    include("newcore/test_shell_mitc4_bd85.jl")
    include("newcore/test_shell_tri.jl")             # S7: ANDES-OPT + MITC3+ triangle kernels
    include("newcore/test_shell_tri_element.jl")     # S7d: triangles in models
    include("newcore/test_shell_mesh_general.jl")    # S7e/f: general meshes, D-region workflow
    include("newcore/test_shell_tri_ad.jl")          # S7g: triangles on the differentiable path
    include("newcore/test_case_loads.jl")            # load cases on the pure path
end
