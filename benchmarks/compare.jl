using BenchmarkTools: prettytime
using JSON: JSON

function read_entries(path::AbstractString)
    return Dict{String, Any}(entry["name"] => entry for entry in JSON.parsefile(path))
end

function extra_fields(entry)
    fields = Dict{String, String}()
    for line in split(entry["extra"], '\n'; keepempty = false)
        parts = split(line, '='; limit = 2)
        length(parts) == 2 && (fields[parts[1]] = parts[2])
    end
    return fields
end

function value_ns(entry)::Float64
    unit, value = entry["unit"], Float64(entry["value"])
    unit == "ns" && return value
    unit == "s" && return 1.0e9 * value
    return value
end

function format_value(entry)
    unit, value = entry["unit"], entry["value"]
    unit == "ns" && return prettytime(value)
    unit == "s" && return prettytime(1.0e9 * value)
    return string(round(Int, value), " ", unit)
end

function cpu_model(entries)
    isempty(entries) && return "none"
    fields = extra_fields(first(values(entries)))
    return get(fields, "cpu", "unknown")
end

function is_regression_pair(b_entry, h_entry, fail_ratio::Float64, min_delta_ns::Float64)::Bool
    b_ns = value_ns(b_entry)
    h_ns = value_ns(h_entry)
    b_ns > 0.0 || return false
    return (h_ns / b_ns > fail_ratio) && ((h_ns - b_ns) >= min_delta_ns)
end

function flagged_benchmarks(
        base::Dict{String, Any},
        head::Dict{String, Any};
        fail_ratio::Float64 = 1.35,
        min_delta_ns::Float64 = 1000.0,
    )::Vector{String}
    flagged = String[]
    for name in sort(collect(intersect(keys(base), keys(head))))
        if is_regression_pair(base[name], head[name], fail_ratio, min_delta_ns)
            push!(flagged, name)
        end
    end
    return flagged
end

function comparison_report(
        base::Dict{String, Any},
        head::Dict{String, Any};
        fail_ratio::Float64 = 1.35,
        min_delta_ns::Float64 = 1000.0,
        confirm_base::Dict{String, Any} = Dict{String, Any}(),
        confirm_head::Dict{String, Any} = Dict{String, Any}(),
    )
    io = IOBuffer()
    println(io, "CPU: base $(cpu_model(base)), head $(cpu_model(head))\n")
    has_confirm = !isempty(confirm_base) && !isempty(confirm_head)
    if has_confirm
        println(io, "| benchmark | base | head | head / base | confirm | status |")
        println(io, "|:--|--:|--:|--:|--:|:--|")
    else
        println(io, "| benchmark | base | head | head / base | status |")
        println(io, "|:--|--:|--:|--:|:--|")
    end

    confirmed_regressions = String[]
    for name in sort(collect(union(keys(base), keys(head))))
        has_both = haskey(base, name) && haskey(head, name)
        b_str = haskey(base, name) ? format_value(base[name]) : ""
        h_str = haskey(head, name) ? format_value(head[name]) : ""
        r_str = if has_both && value_ns(base[name]) > 0.0
            string(round(value_ns(head[name]) / value_ns(base[name]); digits = 3))
        else
            ""
        end

        flagged1 = has_both && is_regression_pair(base[name], head[name], fail_ratio, min_delta_ns)
        c_str = ""
        status = ""
        if flagged1
            if has_confirm && haskey(confirm_base, name) && haskey(confirm_head, name)
                cb = confirm_base[name]
                ch = confirm_head[name]
                c_str = if value_ns(cb) > 0.0
                    string(round(value_ns(ch) / value_ns(cb); digits = 3))
                else
                    ""
                end
                if is_regression_pair(cb, ch, fail_ratio, min_delta_ns)
                    status = "REGRESSION"
                    push!(confirmed_regressions, name)
                else
                    status = "noise (unconfirmed)"
                end
            else
                status = "REGRESSION"
                push!(confirmed_regressions, name)
            end
        elseif has_both &&
                value_ns(base[name]) > 0.0 &&
                (value_ns(head[name]) / value_ns(base[name]) < inv(fail_ratio)) &&
                ((value_ns(base[name]) - value_ns(head[name])) >= min_delta_ns)
            status = "faster"
        end

        if has_confirm
            println(io, "| $name | $b_str | $h_str | $r_str | $c_str | $status |")
        else
            println(io, "| $name | $b_str | $h_str | $r_str | $status |")
        end
    end

    return String(take!(io)), confirmed_regressions
end

function main_compare(args::Vector{String})
    fail_ratio = 1.35
    min_delta_ns = 1000.0
    write_flagged = ""
    confirm_base_path = ""
    confirm_head_path = ""
    do_check = false
    positional = String[]

    for arg in args
        if startswith(arg, "--fail-ratio=")
            fail_ratio = parse(Float64, split(arg, '='; limit = 2)[2])
        elseif startswith(arg, "--min-delta-ns=")
            min_delta_ns = parse(Float64, split(arg, '='; limit = 2)[2])
        elseif startswith(arg, "--write-flagged=")
            write_flagged = String(split(arg, '='; limit = 2)[2])
        elseif startswith(arg, "--confirm-base=")
            confirm_base_path = String(split(arg, '='; limit = 2)[2])
        elseif startswith(arg, "--confirm-head=")
            confirm_head_path = String(split(arg, '='; limit = 2)[2])
        elseif arg == "--check"
            do_check = true
        else
            push!(positional, arg)
        end
    end

    length(positional) == 2 || error("Expected 2 positional arguments: base.json head.json")
    base = read_entries(positional[1])
    head = read_entries(positional[2])

    if !isempty(write_flagged)
        flagged = flagged_benchmarks(base, head; fail_ratio, min_delta_ns)
        write(write_flagged, isempty(flagged) ? "" : join(flagged, '\n') * "\n")
        return 0
    end

    confirm_base = isempty(confirm_base_path) ? Dict{String, Any}() : read_entries(confirm_base_path)
    confirm_head = isempty(confirm_head_path) ? Dict{String, Any}() : read_entries(confirm_head_path)
    table, regressions = comparison_report(
        base, head; fail_ratio, min_delta_ns, confirm_base, confirm_head
    )
    print(table)
    if do_check && !isempty(regressions)
        println(stderr, "Confirmed warm runtime regressions:")
        for name in regressions
            println(stderr, "  - ", name)
        end
        return 1
    end
    return 0
end

if abspath(PROGRAM_FILE) == @__FILE__
    exit(main_compare(copy(ARGS)))
end
