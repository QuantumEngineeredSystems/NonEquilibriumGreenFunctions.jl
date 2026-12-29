# Gate on method invalidations triggered by loading `NonEquilibriumGreenFunctions`.
#
# All dependencies are preloaded first so the measurement isolates invalidations caused by
# `NonEquilibriumGreenFunctions` itself, without adding a test dependency on `SnoopCompileCore`.
#
# The sole permitted invalidation is extending `SecondQuantizedAlgebra.is_odd(::FermionAlgebra, ::Op)`,
# which exists only while `FermionAlgebra` lives locally prior to upstreaming into
# `SecondQuantizedAlgebra.jl`. Every other method in the package must trigger zero invalidations.

using Test

const REPO_ROOT = dirname(dirname(@__DIR__))
const REPO_SRC = joinpath(REPO_ROOT, "src", "")
const REPO_EXT = joinpath(REPO_ROOT, "ext", "")
const ALLOWED_METHODS = Set{Tuple{Symbol, String}}(
    [
        (:is_odd, joinpath(REPO_ROOT, "src", "algebra", "fermions.jl")),
    ]
)
const MAX_ALLOWED_BACKEDGES = 64

struct InvalidationGroup
    method::Method
    reason::String
    roots::Vector{Core.MethodInstance}
    backedges::Vector{Core.MethodInstance}
end

function is_package_owned(m::Method)::Bool
    raw = string(m.file)
    isabspath(raw) || return false
    file = normpath(raw)
    return startswith(file, REPO_SRC) || startswith(file, REPO_EXT)
end

function is_allowed_invalidation(m::Method)::Bool
    raw = string(m.file)
    isabspath(raw) || return false
    return (m.name, normpath(raw)) in ALLOWED_METHODS
end

function parse_invalidations(raw::Vector{Any})
    groups = InvalidationGroup[]
    pending_roots = Core.MethodInstance[]
    pending_backedges = Core.MethodInstance[]
    i = 1
    n = length(raw)
    while i <= n
        item = raw[i]
        if i < n
            tag = raw[i + 1]
            if item isa Core.MethodInstance && tag isa Integer
                push!(pending_backedges, item)
                i += 2
                continue
            elseif item isa Core.MethodInstance && tag isa AbstractString
                push!(pending_roots, item)
                i += 2
                continue
            elseif item isa Method && tag isa AbstractString
                if !isempty(pending_roots) || !isempty(pending_backedges)
                    push!(
                        groups,
                        InvalidationGroup(
                            item, String(tag), copy(pending_roots), copy(pending_backedges)
                        ),
                    )
                    empty!(pending_roots)
                    empty!(pending_backedges)
                end
                i += 2
                continue
            elseif tag isa AbstractString
                i += 2
                continue
            end
        end
        i += 1
    end
    return (;
        groups, unattributed_roots = pending_roots, unattributed_backedges = pending_backedges,
    )
end

function preload_dependencies(proj::Dict{String, Any})::Nothing
    for section in ("deps", "weakdeps")
        haskey(proj, section) || continue
        for (name, uuid) in sort!(collect(proj[section]); by = first)
            Base.require(Base.PkgId(Base.UUID(uuid), name))
        end
    end
    return nothing
end

function capture_load_invalidations()::Vector{Any}
    proj = Base.parsed_toml(joinpath(REPO_ROOT, "Project.toml"))
    pkg_id = Base.PkgId(Base.UUID(proj["uuid"]), proj["name"])
    haskey(Base.loaded_modules, pkg_id) && error(
        "NonEquilibriumGreenFunctions is already loaded; run test/quality/invalidations.jl in a fresh Julia session",
    )
    preload_dependencies(proj)
    raw = ccall(:jl_debug_method_invalidation, Any, (Cint,), 1)
    try
        @eval using NonEquilibriumGreenFunctions
    finally
        ccall(:jl_debug_method_invalidation, Any, (Cint,), 0)
    end
    return raw::Vector{Any}
end

const RAW_INVALIDATIONS = capture_load_invalidations()
const PARSED = parse_invalidations(RAW_INVALIDATIONS)

@testset "Load-time method invalidation ceiling" begin
    unexpected_groups = filter(g -> !is_allowed_invalidation(g.method), PARSED.groups)
    total_backedges =
        sum(g -> length(g.backedges), PARSED.groups; init = 0) +
        length(PARSED.unattributed_backedges)

    if !isempty(unexpected_groups) || total_backedges > MAX_ALLOWED_BACKEDGES
        for g in PARSED.groups
            @info "load invalidation group" method = string(g.method) file = string(
                g.method.file
            ) package_owned = is_package_owned(g.method) allowed = is_allowed_invalidation(
                g.method
            ) roots = length(g.roots) backedges = length(g.backedges)
        end
    end

    @test isempty(unexpected_groups)
    @test total_backedges <= MAX_ALLOWED_BACKEDGES
    @test isempty(PARSED.unattributed_backedges)
    @test isempty(PARSED.unattributed_roots)
end
