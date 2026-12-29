using BenchmarkTools: BenchmarkGroup, BenchmarkTools, allocs, gctime, leaves, median, memory
using Dates: format, now
using JSON: JSON

const SUITE_DIRECTORY = dirname(Base.active_project())
include(joinpath(@__DIR__, "compare.jl"))

function parse_run_args(args::Vector{String})
    filter_path = ""
    output_path = ""
    for arg in args
        if startswith(arg, "--filter=")
            filter_path = String(split(arg, '='; limit = 2)[2])
        elseif isempty(output_path)
            output_path = arg
        else
            throw(ArgumentError("Unexpected argument: $arg"))
        end
    end
    return filter_path, output_path
end

function filter_suite!(group::BenchmarkGroup, allowed::Set{String}, prefix::String = "")::Bool
    for key in collect(keys(group))
        name = isempty(prefix) ? string(key) : string(prefix, "/", key)
        val = group[key]
        if val isa BenchmarkGroup
            filter_suite!(val, allowed, name) || delete!(group, key)
        elseif !(name in allowed)
            delete!(group, key)
        end
    end
    return !isempty(group)
end

function benchmark_entries(estimates)
    cpu = Sys.cpu_info()[1].model
    return map(sort(collect(leaves(estimates)); by = first)) do (path, est)
        extra = "gctime=$(gctime(est))\nmemory=$(memory(est))\nallocs=$(allocs(est))\ncpu=$(cpu)"
        return Dict{String, Any}(
            "name" => join(path, "/"),
            "value" => BenchmarkTools.time(est),
            "unit" => "ns",
            "extra" => extra,
        )
    end
end

filter_path, output_path = parse_run_args(copy(ARGS))
allowed_names = isempty(filter_path) ? Set{String}() :
    Set{String}(strip(line) for line in eachline(filter_path) if !isempty(strip(line)))

include(joinpath(SUITE_DIRECTORY, "benchmarks.jl"))
if !isempty(allowed_names)
    filter_suite!(SUITE, allowed_names)
end

estimates = if isempty(SUITE)
    BenchmarkGroup()
else
    BenchmarkTools.tune!(SUITE)
    median(BenchmarkTools.run(SUITE; verbose = false))
end

entries = benchmark_entries(estimates)
if !isempty(allowed_names)
    entries = filter(e -> e["name"] in allowed_names, entries)
end

if !isempty(output_path)
    mkpath(dirname(abspath(output_path)))
    open(output_path, "w") do io
        JSON.print(io, entries, 2)
    end
else
    results_dir = joinpath(SUITE_DIRECTORY, "results")
    mkpath(results_dir)
    previous = sort(filter(f -> endswith(f, ".json"), readdir(results_dir; join = true)))
    stamp = format(now(), "yyyy-mm-dd_HHMMSS")
    out_file = joinpath(results_dir, "$(stamp).json")
    open(out_file, "w") do io
        JSON.print(io, entries, 2)
    end
    if !isempty(previous)
        table, _ = comparison_report(read_entries(last(previous)), read_entries(out_file))
        print(table)
    else
        for e in entries
            println(e["name"], ": ", format_value(e))
        end
    end
end
