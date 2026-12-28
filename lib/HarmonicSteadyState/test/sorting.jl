
using HarmonicSteadyState, HarmonicBalance, Test

@variables ω₀ γ λ α ω t x(t)

natural_equation = d(d(x, t), t) + γ * d(x, t) + (ω₀^2 - λ * cos(2 * ω * t)) * x + α * x^3
diff_eq = DifferentialEquation(natural_equation, x)

add_harmonic!(diff_eq, x, ω);

harmonic_eq = get_harmonic_equations(diff_eq)

fixed = (ω₀ => 1.0, γ => 0.002, α => 1.0)
varied = (ω => range(0.99, 1.01, 10), λ => range(1e-6, 0.03, 10))

@testset "hilbert" begin
    result_2D = get_steady_states(harmonic_eq, WarmUp(; show_progress=false), varied, fixed)
    result_2D_hilbert = get_steady_states(
        harmonic_eq, WarmUp(; show_progress=false), varied, fixed; sorting=HilbertSorting()
    )
    is_zero_solution(v) = all(round.(v) .≈ 0.0 + 0.0 * im)
    maps = map(zip(result_2D.solutions, result_2D_hilbert.solutions)) do (sol, sol_hilbert)
        is_zero_solution.(sol) == is_zero_solution.(sol_hilbert)
    end
    @test all(maps)
end

@testset "KDTree large-branch sorting (1D and 2D, with NaN padding)" begin
    using Random: MersenneTwister, randperm
    rng = MersenneTwister(123)
    B = 80 # exceeds _KDTREE_SORT_THRESHOLD
    nvars = 4
    base = [randn(rng, ComplexF64, nvars) for _ in 1:B]

    # 1D smooth sweep with NaN-padded dead branches
    sols_1d = Vector{Vector{Vector{ComplexF64}}}(undef, 5)
    sols_1d[1] = copy(base)
    for i in 2:5
        nxt = [base[b] .+ 0.01 * i .* randn(rng, ComplexF64, nvars) for b in 1:B]
        nxt[end] = fill(ComplexF64(NaN), nvars)
        sols_1d[i] = nxt[randperm(rng, B)]
    end
    sorted_1d = HarmonicSteadyState.sort_solutions(
        sols_1d, NearestSorting(); show_progress=false
    )
    @test length(sorted_1d) == 5
    @test all(s -> length(s) == B, sorted_1d)
    # Every finite branch stays close to its previous node
    for i in 2:5, b in 1:B
        if all(isfinite, sorted_1d[i][b]) && all(isfinite, sorted_1d[i - 1][b])
            @test sum(abs2, sorted_1d[i][b] .- sorted_1d[i - 1][b]) < 0.2
        end
    end

    # 2D smooth grid with NaN padding
    sols_2d = Matrix{Vector{Vector{ComplexF64}}}(undef, 4, 4)
    for i in 1:4, j in 1:4
        nxt = [base[b] .+ 0.01 * (i + j) .* randn(rng, ComplexF64, nvars) for b in 1:B]
        if i == 4 && j == 4
            nxt[end] = fill(ComplexF64(NaN), nvars)
        end
        sols_2d[i, j] = nxt[randperm(rng, B)]
    end
    sorted_2d = HarmonicSteadyState.sort_solutions(
        sols_2d, NearestSorting(); show_progress=false
    )
    @test size(sorted_2d) == (4, 4)
    @test all(s -> length(s) == B, sorted_2d)
end

# ∨ compare sorting solutions
