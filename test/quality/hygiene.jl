# Permanent monorepo hygiene gate:
# 1. Zero `Union{Nothing, ...}` / `Union{..., Nothing}` patterns across all package
#    `src/` and `ext/` trees (`HarmonicBalance`, `QuestBase`, `HarmonicSteadyState`).
# 2. Zero leading-underscore (`_*`) top-level definitions or struct fields across the
#    same trees.

using Test

const REPO_ROOT = normpath(joinpath(@__DIR__, "..", ".."))
const SCAN_DIRS = (
    "src",
    "ext",
    "lib/QuestBase/src",
    "lib/QuestBase/ext",
    "lib/HarmonicSteadyState/src",
    "lib/HarmonicSteadyState/ext",
)
const UNION_NOTHING_REGEX = r"\bUnion\{[^}]*\bNothing\b[^}]*\}"

function collect_julia_files(root::String, dirs)::Vector{String}
    files = String[]
    for rel in dirs
        dir = joinpath(root, rel)
        isdir(dir) || continue
        for (cur, _, names) in walkdir(dir)
            for name in names
                endswith(name, ".jl") && push!(files, joinpath(cur, name))
            end
        end
    end
    sort!(files)
    return files
end

function is_leading_underscore(sym::Symbol)::Bool
    s = String(sym)
    return startswith(s, "_") && s != "_" && sym !== :__init__
end

function extract_defined_symbol(ex)
    if ex isa Symbol
        return ex
    elseif ex isa Expr
        if ex.head == :where || ex.head == :curly || ex.head == :(::) || ex.head == :(<:)
            return extract_defined_symbol(ex.args[1])
        elseif ex.head == :call
            return extract_defined_symbol(ex.args[1])
        elseif ex.head == :.
            rhs = ex.args[end]
            return rhs isa QuoteNode ? rhs.value : extract_defined_symbol(rhs)
        end
    end
    return nothing
end

function check_union_nothing_ast!(violations::Vector{String}, rel::String, ex)::Nothing
    ex isa Expr || return nothing
    if ex.head == :curly && !isempty(ex.args)
        head_sym = ex.args[1]
        is_union =
            head_sym === :Union || (
                head_sym isa Expr &&
                head_sym.head == :. &&
                head_sym.args[end] == QuoteNode(:Union)
            )
        if is_union
            for arg in ex.args[2:end]
                if arg === :Nothing ||
                    (arg isa Expr && arg.head == :. && arg.args[end] == QuoteNode(:Nothing))
                    push!(violations, "$rel: AST contains $(ex)")
                    break
                end
            end
        end
    end
    for arg in ex.args
        check_union_nothing_ast!(violations, rel, arg)
    end
    return nothing
end

function check_struct_fields!(
    violations::Vector{String}, rel::String, struct_name, body
)::Nothing
    body isa Expr && body.head == :block || return nothing
    for stmt in body.args
        stmt isa LineNumberNode && continue
        if stmt isa Symbol
            if is_leading_underscore(stmt)
                push!(violations, "$rel: struct $struct_name field `$stmt`")
            end
        elseif stmt isa Expr
            if stmt.head == :(::) && !isempty(stmt.args) && stmt.args[1] isa Symbol
                fname = stmt.args[1]::Symbol
                if is_leading_underscore(fname)
                    push!(violations, "$rel: struct $struct_name field `$fname`")
                end
            elseif stmt.head == :const && !isempty(stmt.args)
                inner = stmt.args[1]
                fname = if inner isa Symbol
                    inner
                elseif inner isa Expr && inner.head == :(::) && inner.args[1] isa Symbol
                    inner.args[1]
                else
                    nothing
                end
                if fname isa Symbol && is_leading_underscore(fname)
                    push!(violations, "$rel: struct $struct_name field `$fname`")
                end
            end
        end
    end
    return nothing
end

function check_toplevel_defs!(violations::Vector{String}, rel::String, ex)::Nothing
    ex isa Expr || return nothing
    head = ex.head
    if head == :toplevel || head == :block
        for arg in ex.args
            check_toplevel_defs!(violations, rel, arg)
        end
    elseif head == :module
        check_toplevel_defs!(violations, rel, ex.args[end])
    elseif head == :if || head == :elseif
        for arg in ex.args[2:end]
            check_toplevel_defs!(violations, rel, arg)
        end
    elseif head == :macrocall
        for arg in ex.args[2:end]
            arg isa LineNumberNode && continue
            check_toplevel_defs!(violations, rel, arg)
        end
    elseif head == :function
        if !isempty(ex.args)
            sym = extract_defined_symbol(ex.args[1])
            if sym isa Symbol && is_leading_underscore(sym)
                push!(violations, "$rel: function `$sym`")
            end
        end
    elseif head == :(=)
        if length(ex.args) == 2
            lhs = ex.args[1]
            is_short_fn =
                lhs isa Expr && (
                    lhs.head == :call ||
                    (lhs.head == :where && lhs.args[1] isa Expr) ||
                    (lhs.head == :(::) && lhs.args[1] isa Expr && lhs.args[1].head == :call)
                )
            if is_short_fn
                sym = extract_defined_symbol(lhs)
                if sym isa Symbol && is_leading_underscore(sym)
                    push!(violations, "$rel: short-form function `$sym`")
                end
            end
        end
    elseif head == :struct
        if length(ex.args) >= 3
            sym = extract_defined_symbol(ex.args[2])
            if sym isa Symbol && is_leading_underscore(sym)
                push!(violations, "$rel: struct `$sym`")
            end
            check_struct_fields!(violations, rel, sym, ex.args[3])
        end
    elseif head == :abstract || head == :primitive
        if !isempty(ex.args)
            sym = extract_defined_symbol(ex.args[1])
            if sym isa Symbol && is_leading_underscore(sym)
                push!(violations, "$rel: $(head) type `$sym`")
            end
        end
    elseif head == :const
        if !isempty(ex.args)
            inner = ex.args[1]
            if inner isa Expr && inner.head == :(=)
                lhs = inner.args[1]
                sym = lhs isa Symbol ? lhs : extract_defined_symbol(lhs)
                if sym isa Symbol && is_leading_underscore(sym)
                    push!(violations, "$rel: const `$sym`")
                end
            elseif inner isa Symbol && is_leading_underscore(inner)
                push!(violations, "$rel: const `$inner`")
            end
        end
    elseif head == :macro
        if !isempty(ex.args)
            sym = extract_defined_symbol(ex.args[1])
            if sym isa Symbol && is_leading_underscore(sym)
                push!(violations, "$rel: macro `$sym`")
            end
        end
    end
    return nothing
end

@testset "Codebase Hygiene" begin
    files = collect_julia_files(REPO_ROOT, SCAN_DIRS)
    @test !isempty(files)

    union_nothing_violations = String[]
    underscore_violations = String[]

    for path in files
        rel = relpath(path, REPO_ROOT)
        src = read(path, String)
        if occursin(UNION_NOTHING_REGEX, src)
            for (lineno, line) in enumerate(eachline(IOBuffer(src)))
                if occursin(UNION_NOTHING_REGEX, line)
                    push!(union_nothing_violations, "$rel:$lineno: $(strip(line))")
                end
            end
        end
        ast = Meta.parseall(src; filename=rel)
        check_union_nothing_ast!(union_nothing_violations, rel, ast)
        check_toplevel_defs!(underscore_violations, rel, ast)
    end

    if !isempty(union_nothing_violations)
        @error "Found Union{Nothing, ...} violations" violations = union_nothing_violations
    end
    if !isempty(underscore_violations)
        @error "Found leading-underscore definitions or struct fields" violations =
            underscore_violations
    end

    @test isempty(union_nothing_violations)
    @test isempty(underscore_violations)
end
