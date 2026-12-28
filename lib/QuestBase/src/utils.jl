"An `n`×`n` placeholder Jacobian of `NaN`s, sharing one symbolic constant."
placeholder_jacobian(n::Int) = fill(Num(NaN), n, n)

flatten(a) = collect(Iterators.flatten(a))

macro eqtest(expr)
    @assert expr.head == :call && expr.args[1] in [:(==), :(!=)]
    return esc(
        if expr.args[1] == :(==)
            :(@test isequal($(expr.args[2]), $(expr.args[3])))
        else
            :(@test !isequal($(expr.args[2]), $(expr.args[3])))
        end,
    )
end

has_nan(x::Matrix{Num}) = any(el -> is_symbolic_nan(unwrap(el)), x)
is_symbolic_nan(x) = isnan(x)
function is_symbolic_nan(x::BasicSymbolic)
    SymbolicUtils.isconst(x) || return false
    v = unwrap_const(x)
    return (v isa Float64 && isnan(v)) ||
           (v isa Float32 && isnan(v)) ||
           (v isa BigFloat && isnan(v)) ||
           (v isa ComplexF64 && isnan(v))
end
