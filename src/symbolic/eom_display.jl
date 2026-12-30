function format_plain_coeff(coeff::SQA.Coeff)::String
    scalar_expr = coeff * one(SQA.QAdd{SQA.BuiltinAlgebras})
    return string(scalar_expr)
end

function format_plain_inhomogeneous(expr::SQA.QAdd)::String
    iszero(expr) && return "0"
    if length(expr) == 1
        term, _ = first(expr)
        isempty(term.ops) && return string(expr)
    end
    return "⟨$(expr)⟩"
end

function format_plain_rhs_term(coeff::SQA.Coeff, op_str::String, target_str::String)::String
    gf_str = "⟨⟨$(op_str); $(target_str)⟩⟩_ω"
    isone(coeff) && return gf_str
    isequal(coeff, -one(SQA.Coeff)) && return "-$(gf_str)"
    c_str = format_plain_coeff(coeff)
    if occursin(" + ", c_str) || occursin(" - ", c_str)
        return "($(c_str)) * $(gf_str)"
    end
    return "$(c_str) * $(gf_str)"
end

function format_plain_self_energy_term(
        lead::FermionLead,
        se::LeadSelfEnergyTerm,
        target_str::String,
    )::String
    lead_name = reservoir_name(lead)
    se_str = string(term_to_qadd(se.op))
    if se.is_hole
        return "-Σ_$(lead_name)^A(-ω) * ⟨⟨$(se_str); $(target_str)⟩⟩_ω"
    end
    return "Σ_$(lead_name)(ω) * ⟨⟨$(se_str); $(target_str)⟩⟩_ω"
end

function join_plain_pieces(pieces::Vector{String})::String
    buf = IOBuffer()
    for (idx, piece) in enumerate(pieces)
        if idx == 1
            write(buf, piece)
        elseif startswith(piece, "-")
            write(buf, " - ", lstrip(piece[nextind(piece, 1):end]))
        else
            write(buf, " + ", piece)
        end
    end
    return String(take!(buf))
end

function Base.show(io::IO, eqs::GreensEquations)
    rep = hierarchy_report(eqs)
    stat_str = eqs.statistics == 1 ? "+1" : "-1"
    print(
        io,
        "GreensEquations(n_equations=",
        rep.n_equations,
        ", order=",
        rep.order,
        ", statistics=",
        stat_str,
        ", closure=",
        rep.closure_name,
        ", closed=",
        rep.is_closed,
        ")",
    )
    return nothing
end

function Base.show(io::IO, ::MIME"text/plain", eqs::GreensEquations)
    rep = hierarchy_report(eqs)
    stat_label = eqs.statistics == 1 ? "fermionic η = +1" : "bosonic η = -1"
    status_label = if rep.is_closed
        "closed"
    else
        reasons = String[]
        rep.n_open_terms > 0 && push!(reasons, "$(rep.n_open_terms) unclosed operator(s)")
        rep.n_unclosed_bath_terms > 0 &&
            push!(reasons, "$(rep.n_unclosed_bath_terms) unclosed bath coupling(s)")
        "open (" * join(reasons, ", ") * ")"
    end
    println(
        io,
        "GreensEquations ($(rep.n_equations) equations, order = $(rep.order), $(stat_label), closure = $(rep.closure_name), $(status_label))",
    )
    target_str = string(eqs.target)
    for (idx, eq) in enumerate(eqs.equations)
        lhs_str = string(term_to_qadd(eq.lhs_op))
        print(io, "  ω ⟨⟨", lhs_str, "; ", target_str, "⟩⟩_ω = ")
        pieces = String[]
        if !iszero(eq.inhomogeneous) || (isempty(eq.rhs_terms) && isempty(eq.self_energy_terms))
            push!(pieces, format_plain_inhomogeneous(eq.inhomogeneous))
        end
        for (term, coeff) in eq.rhs_terms
            iszero(coeff) && continue
            push!(pieces, format_plain_rhs_term(coeff, string(term_to_qadd(term)), target_str))
        end
        for se in eq.self_energy_terms
            push!(pieces, format_plain_self_energy_term(eqs.leads[se.lead_index], se, target_str))
        end
        print(io, join_plain_pieces(pieces))
        idx < length(eqs.equations) && println(io)
    end
    if !isempty(eqs.open_terms)
        println(io)
        open_str = join(map(t -> string(term_to_qadd(t)), eqs.open_terms), ", ")
        print(io, "  Open terms: ", open_str)
    end
    if !isempty(eqs.unclosed_bath_terms)
        println(io)
        bath_str = join(map(t -> string(term_to_qadd(t)), eqs.unclosed_bath_terms), ", ")
        print(io, "  Unclosed bath terms: ", bath_str)
    end
    return nothing
end

function Base.show(io::IO, rep::HierarchyReport)
    stat_str = rep.statistics == 1 ? "+1" : "-1"
    print(
        io,
        "HierarchyReport(n_equations=",
        rep.n_equations,
        ", n_open_terms=",
        rep.n_open_terms,
        ", n_unclosed_bath_terms=",
        rep.n_unclosed_bath_terms,
        ", is_closed=",
        rep.is_closed,
        ", statistics=",
        stat_str,
        ", order=",
        rep.order,
        ", closure=",
        rep.closure_name,
        ", n_self_energy_terms=",
        rep.n_self_energy_terms,
        ", n_dropped_terms=",
        rep.n_dropped_terms,
        ")",
    )
    return nothing
end

function latex_escape_symbol(sym::Symbol)::String
    return replace(String(sym), '_' => "\\_")
end

function latex_qadd_raw(expr::SQA.QAdd)::String
    iszero(expr) && return "0"
    return String(Latexify.latexraw(expr))
end

function latex_coeff_raw(coeff::SQA.Coeff)::String
    scalar_expr = coeff * one(SQA.QAdd{SQA.BuiltinAlgebras})
    return latex_qadd_raw(scalar_expr)
end

function latex_needs_parens(tex::String)::Bool
    s = strip(tex)
    isempty(s) && return false
    idx = firstindex(s)
    if s[idx] == '-' || s[idx] == '+'
        idx = nextind(s, idx)
    end
    depth = 0
    while idx <= lastindex(s)
        ch = s[idx]
        if ch == '{' || ch == '('
            depth += 1
        elseif ch == '}' || ch == ')'
            depth = max(0, depth - 1)
        elseif depth == 0 && (ch == '+' || ch == '-')
            return true
        end
        idx = nextind(s, idx)
    end
    return false
end

function latex_inhomogeneous(expr::SQA.QAdd)::String
    iszero(expr) && return "0"
    raw = latex_qadd_raw(expr)
    if length(expr) == 1
        term, _ = first(expr)
        isempty(term.ops) && return raw
    end
    return "\\langle $(raw) \\rangle"
end

function latex_zubarev(op_tex::String, target_tex::String)::String
    return "\\langle\\!\\langle $(op_tex); $(target_tex) \\rangle\\!\\rangle_{\\omega}"
end

function latex_rhs_term(coeff::SQA.Coeff, op_tex::String, target_tex::String)::String
    gf_tex = latex_zubarev(op_tex, target_tex)
    isone(coeff) && return gf_tex
    isequal(coeff, -one(SQA.Coeff)) && return "-$(gf_tex)"
    c_tex = latex_coeff_raw(coeff)
    if latex_needs_parens(c_tex)
        return "\\left( $(c_tex) \\right) $(gf_tex)"
    end
    return "$(c_tex) $(gf_tex)"
end

function latex_self_energy_term(
        lead::FermionLead,
        se::LeadSelfEnergyTerm,
        target_tex::String,
    )::String
    lead_tex = latex_escape_symbol(reservoir_name(lead))
    se_tex = latex_qadd_raw(term_to_qadd(se.op))
    if se.is_hole
        return "-\\Sigma_{\\mathrm{$(lead_tex)}}^{A}(-\\omega) $(latex_zubarev(se_tex, target_tex))"
    end
    return "\\Sigma_{\\mathrm{$(lead_tex)}}(\\omega) $(latex_zubarev(se_tex, target_tex))"
end

function greens_equations_latex_body(eqs::GreensEquations)::String
    target_tex = latex_qadd_raw(eqs.target)
    lines = String[]
    for eq in eqs.equations
        lhs_tex = latex_qadd_raw(term_to_qadd(eq.lhs_op))
        pieces = String[]
        if !iszero(eq.inhomogeneous) || (isempty(eq.rhs_terms) && isempty(eq.self_energy_terms))
            push!(pieces, latex_inhomogeneous(eq.inhomogeneous))
        end
        for (term, coeff) in eq.rhs_terms
            iszero(coeff) && continue
            push!(pieces, latex_rhs_term(coeff, latex_qadd_raw(term_to_qadd(term)), target_tex))
        end
        for se in eq.self_energy_terms
            push!(pieces, latex_self_energy_term(eqs.leads[se.lead_index], se, target_tex))
        end
        rhs_buf = IOBuffer()
        for (idx, piece) in enumerate(pieces)
            if idx == 1
                write(rhs_buf, piece)
            elseif startswith(piece, "-")
                write(rhs_buf, " - ", lstrip(piece[nextind(piece, 1):end]))
            else
                write(rhs_buf, " + ", piece)
            end
        end
        push!(lines, "\\omega $(latex_zubarev(lhs_tex, target_tex)) &= $(String(take!(rhs_buf)))")
    end
    return "\\begin{aligned}\n" * join(lines, " \\\\\n") * "\n\\end{aligned}"
end

function Base.show(io::IO, ::MIME"text/latex", eqs::GreensEquations)
    write(io, "\$\$\n", greens_equations_latex_body(eqs), "\n\$\$")
    return nothing
end

Latexify.@latexrecipe function f(eqs::GreensEquations)
    env --> :raw
    return Expr(:latexifymerge, greens_equations_latex_body(eqs))
end
