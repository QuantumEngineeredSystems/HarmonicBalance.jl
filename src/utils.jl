"An `n`×`n` placeholder Jacobian of `NaN`s, sharing one symbolic constant."
dummy_symbolic_Jacobian(n::Int) = fill(Num(NaN), n, n)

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

macro eqsym(expr)
    @assert expr.head == :call && expr.args[1] in [:(==), :(!=)]
    return esc(
        if expr.args[1] == :(==)
            :(isequal($(expr.args[2]), $(expr.args[3])))
        else
            :(!isequal($(expr.args[2]), $(expr.args[3])))
        end,
    )
end

function is_identity(A::Matrix{Num})
    nr, nc = size(A)
    nr == nc || return false
    @inbounds for j in 1:nc, i in 1:nr
        expected = i == j ? 1 : 0
        isequal(A[i, j], expected) || return false
    end
    return true
end
hasnan(x::Matrix{Num}) = any(el -> my_isnan(unwrap(el)), x)
my_isnan(x) = isnan(x)
function my_isnan(x::BasicSymbolic)
    SymbolicUtils.isconst(x) || return false
    v = unwrap_const(x)
    return (v isa Float64 && isnan(v)) ||
           (v isa Float32 && isnan(v)) ||
           (v isa BigFloat && isnan(v)) ||
           (v isa ComplexF64 && isnan(v))
end
