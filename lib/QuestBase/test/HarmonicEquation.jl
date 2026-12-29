# test/test_HarmonicEquation.jl
using Test
using Symbolics
using SymbolicUtils
using QuestBase
using QuestBase:
    DifferentialEquation,
    HarmonicVariable,
    CosineQuadrature,
    SineQuadrature,
    HarmonicEquation,
    harmonic_parameters,
    get_variables,
    get_independent_variables,
    rearrange_standard,
    substitute_all,
    is_rearranged,
    remove_brackets,
    declare_variables,
    placeholder_jacobian,
    InferParameters,
    NoSource,
    @eqtest,
    get_all_terms,
    get_independent,
    source,
    source_type

# Setup common test variables
@variables t, T
@variables x(t) y(t) u(T) v(T)
D = Differential(T)

# Create simple test equation
eq1 = D(u) ~ u + v
eq2 = D(v) ~ -u + v
nat_eq = DifferentialEquation([eq1, eq2], [x, y])

# Create test harmonic variables
hv1 = HarmonicVariable(u, "test", CosineQuadrature, Num(1.0), x)
hv2 = HarmonicVariable(v, "test", SineQuadrature, Num(1.0), y)

# Test constructor
@testset "Construction" begin
    heq1 = HarmonicEquation([eq1, eq2], [hv1, hv2], nat_eq)
    heq2 = HarmonicEquation([eq1, eq2], [hv1, hv2], Num[], nat_eq)
    for heq in [heq1, heq2]
        @test heq.equations == [eq1, eq2]
        @test heq.variables == [hv1, hv2]
        @test source(heq) == nat_eq
        @test source_type(heq) == DifferentialEquation
        @test heq isa HarmonicEquation{DifferentialEquation}
        @test heq.parameters == Num[]
        @test heq.jacobian isa Matrix{Num}
    end

    ansatz = QuestBase.harmonic_ansatz([hv1, hv2])
    heq3 = HarmonicEquation(
        [eq1, eq2],
        [hv1, hv2],
        Num[],
        Num[1 1; 1 1],
        Num[1 0; 0 1],
        ansatz,
        QuestBase.unprobed_ansatz(ansatz, 2),
        DifferentialEquation(),
    )
    @test isempty(source(heq3).harmonics)

    # the source system is not restricted to a DifferentialEquation
    heq4 = HarmonicEquation(
        [eq1, eq2],
        [hv1, hv2],
        Num[],
        Num[1 1; 1 1],
        Num[1 0; 0 1],
        ansatz,
        QuestBase.unprobed_ansatz(ansatz, 2),
        "meanfield",
    )
    @test source(heq4) == "meanfield"
    @test source_type(heq4) == String
end

@testset "Parameter handling" begin
    parvar = @variables p q
    eq_with_params = D(u) ~ p * v + q * v
    heq = HarmonicEquation([eq_with_params, eq2], [hv1, hv2], nat_eq)
    params = harmonic_parameters(heq)
    @test Set(Symbolics.unwrap.(params)) == Set(Symbolics.unwrap.(parvar))
end

@testset "Variable handling" begin
    heq = HarmonicEquation([eq1, eq2], [hv1, hv2], nat_eq)
    vars = get_variables(heq)
    @test length(vars) == 2
    @eqtest [T] == get_independent_variables(heq)
end

@testset "Equation manipulation" begin
    heq = HarmonicEquation([eq1, eq2], [hv1, hv2], nat_eq)

    # Test rearrange
    rearranged = rearrange_standard(heq)
    @test is_rearranged(rearranged)
    @test QuestBase.rearrange_standard!(heq) === heq
    @eqtest heq.equations == rearranged.equations

    # Test substitute_all
    @variables a
    rules = Dict(u => a)
    subbed = substitute_all(heq, rules)
    @test !isequal(subbed.equations, heq.equations)
end

@testset "copy" begin
    heq = HarmonicEquation([eq1, eq2], [hv1, hv2], nat_eq)
    copied = copy(heq)
    @eqtest copied.equations == heq.equations
    @test isequal(get_variables(copied), get_variables(heq))

    # mutating the copy leaves the original untouched
    copied.equations[1] = D(u) ~ 0
    copied.variables[1].name = "changed"
    push!(copied.parameters, Num(0))
    copied.jacobian[1, 1] = Num(0)
    QuestBase.add_harmonic!(source(copied), x, T)
    @eqtest heq.equations[1] == eq1
    @test heq.variables[1].name == "test"
    @test length(heq.parameters) == length(copied.parameters) - 1
    @test !isequal(heq.jacobian[1, 1], 0)
    @test !any(h -> isequal(h, T), source(heq).harmonics[x])
end

@testset "Utility functions" begin
    heq = HarmonicEquation([eq1, eq2], [hv1, hv2], nat_eq)

    # Test remove_brackets
    no_brackets = remove_brackets(heq)

    list = get_all_terms.(Symbolics.expand_derivatives.(no_brackets))
    list = unique(filter(x -> !(x isa Real), Symbolics.unwrap.(reduce(vcat, list))))
    @test all(map(x -> !hasproperty(x, :arguments), list))

    # Test declare_variables
    declared = declare_variables(heq)
    list = get_all_terms.(Symbolics.expand_derivatives.(declared))
    list = unique(filter(x -> !(x isa Real), Symbolics.unwrap.(reduce(vcat, list))))
    @test all(map(x -> !hasproperty(x, :arguments), list))
end

@testset "probe follows rearrange" begin
    # 2u̇ + v = f₁ and 3v̇ - u = f₂, solved for the derivatives: u̇ = (f₁ - v)/2, v̇ = (f₂ + u)/3
    eqs = [2D(u) + v ~ 0, 3D(v) - u ~ 0]
    ansatz = QuestBase.harmonic_ansatz([hv1, hv2])
    ansatz_probe = QuestBase.unprobed_ansatz(ansatz, 2)
    heq = HarmonicEquation(
        eqs, [hv1, hv2], Num[], Num[1 1; 1 1], Num[1 0; 0 1], ansatz, ansatz_probe, nat_eq
    )
    @test size(HarmonicEquation(eqs, [hv1, hv2], nat_eq).probe) == (2, 0)
    rearranged = rearrange_standard(heq)
    @test isequal(Symbolics.simplify.(rearranged.probe), Num[-1//2 0; 0 -1//3])
    @test isequal(heq.probe, Num[1 0; 0 1]) # the original is untouched
    # a substitution reaches the probe too
    @variables m
    heq_m = HarmonicEquation(
        eqs, [hv1, hv2], Num[], Num[1 1; 1 1], Num[m 0; 0 1], ansatz, ansatz_probe, nat_eq
    )
    @test isequal(substitute_all(heq_m, m => 2).probe, Num[2 0; 0 1])
end

@testset "ansatz" begin
    # the harmonic ansatz of each natural variable, x = u cos(t) and y = v sin(t)
    heq = HarmonicEquation([eq1, eq2], [hv1, hv2], nat_eq)
    @test isequal(only(heq.ansatz[x]).cosine, u)
    @test isequal(only(heq.ansatz[y]).sine, v)
    @test iszero(only(heq.ansatz[y]).cosine)
    # a substitution reaches the ansatz, and leaves the original untouched
    @variables w
    @test isequal(only(substitute_all(heq, u => w).ansatz[x]).cosine, w)
    @test isequal(only(heq.ansatz[x]).cosine, u)
end

@testset "keyword constructor and complex_variables" begin
    @variables α
    eqs = [D(u) + α * u ~ v, D(v) ~ -u]
    heq_auto = HarmonicEquation(eqs, [hv1, hv2]; source=nat_eq)
    @test length(heq_auto.parameters) == 1 && isequal(only(heq_auto.parameters), α)
    @test QuestBase.source(heq_auto) === nat_eq
    @test isempty(QuestBase.complex_variables(heq_auto))

    heq_empty_pars = HarmonicEquation(
        eqs,
        [hv1, hv2];
        source=NoSource(),
        parameters=Num[],
        probe=Num[1 0; 0 1],
        last_order=Num[u],
    )
    @test isempty(heq_empty_pars.parameters)
    @test QuestBase.source(heq_empty_pars) === NoSource()
    @test source_type(heq_empty_pars) == NoSource
    @test size(heq_empty_pars.ansatz_probe[x]) == (1, 2)
    @test length(heq_empty_pars.last_order) == 1
    @test isempty(QuestBase.complex_variables(heq_empty_pars))
    @test isempty(QuestBase.complex_variables(NoSource()))

    heq_explicit_infer = HarmonicEquation(
        eqs, [hv1, hv2]; source=NoSource(), parameters=InferParameters()
    )
    @test length(heq_explicit_infer.parameters) == 1 &&
        isequal(only(heq_explicit_infer.parameters), α)
end
