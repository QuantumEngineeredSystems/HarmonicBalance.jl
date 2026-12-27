using HarmonicBalance, HarmonicSteadyState
using HarmonicSteadyState: HomotopyContinuationProblem, OrderedDict
using HarmonicSteadyState: sort_solutions
using HarmonicSteadyState.HomotopyContinuation: SerialExecutor

function benchmark_kpo!(SUITE)
    @variables ω₀ γ λ F η α ω t x(t)

    natural_equation =
        d(d(x, t), t) +
        γ * d(x, t) +
        (ω₀^2 - λ * cos(2 * ω * t)) * x +
        α * x^3 +
        η * d(x, t) * x^2
    forces = F * cos(ω * t)
    diff_eq = DifferentialEquation(natural_equation + forces, x)
    add_harmonic!(diff_eq, x, ω)

    harmonic_eq = get_harmonic_equations(diff_eq)

    SUITE["Construction"]["Harmonic Equation"]["One Frequency"] = @benchmarkable begin
        get_harmonic_equations($diff_eq)
    end seconds = 10

    krylov_eq = get_krylov_equations(diff_eq; order=1)
    krylov_eq2 = get_krylov_equations(diff_eq; order=2)

    SUITE["Construction"]["Krylov Equation"]["Order 1"] = @benchmarkable begin
        get_krylov_equations($diff_eq; order=1)
    end seconds = 10
    SUITE["Construction"]["Krylov Equation"]["Order 2"] = @benchmarkable begin
        get_krylov_equations($diff_eq; order=2)
    end seconds = 10
    SUITE["Construction"]["Krylov Equation"]["Order 3"] = @benchmarkable begin
        get_krylov_equations($diff_eq; order=3)
    end seconds = 10

    fixed = OrderedDict(ω₀ => 1.0, γ => 1e-2, λ => 5e-2, F => 1e-3, α => 1.0, η => 0.3)
    varied = OrderedDict(ω => range(0.9, 1.1, 100))

    problem = HomotopyContinuationProblem(harmonic_eq, varied, fixed)
    SUITE["Construction"]["Problem"]["HomotopyContinuationProblem"] = @benchmarkable begin
        HomotopyContinuationProblem($harmonic_eq, $varied, $fixed)
    end seconds = 10

    executor = SerialExecutor()
    sorting = NoSorting()
    classification = NoClassification()

    method = WarmUp(; executor, show_progress=false)
    result = get_steady_states(problem, method; sorting, classification)

    SUITE["Steady states"]["Homotopy Problem"]["Warm up method"] = @benchmarkable begin
        get_steady_states(
            $problem, $method; sorting=NoSorting(), classification=NoClassification()
        )
    end seconds = 10

    method = Pointwise(TotalDegree(); executor, show_progress=false)
    result = get_steady_states(problem, method; sorting, classification)

    SUITE["Steady states"]["Homotopy Problem"]["Total degree homotopy"] = @benchmarkable begin
        get_steady_states(
            $problem, $method; sorting=NoSorting(), classification=NoClassification()
        )
    end seconds = 10

    method = Pointwise(Polyhedral(); executor, show_progress=false)
    result = get_steady_states(problem, method; sorting, classification)

    SUITE["Steady states"]["Homotopy Problem"]["Polyhedral homotopy"] = @benchmarkable begin
        get_steady_states(
            $problem, $method; sorting=NoSorting(), classification=NoClassification()
        )
    end seconds = 10

    solutions_not_sorted = result.solutions
    sort_solutions(solutions_not_sorted, NearestSorting(); show_progress=false)
    sort_solutions(solutions_not_sorted, HilbertSorting(); show_progress=false)

    SUITE["Sorting"]["One dimensional"]["Nearest-neighbor sorting"] = @benchmarkable begin
        sort_solutions($solutions_not_sorted, NearestSorting(); show_progress=false)
    end seconds = 10

    SUITE["Sorting"]["One dimensional"]["Hilbert sorting"] = @benchmarkable begin
        sort_solutions($solutions_not_sorted, HilbertSorting(); show_progress=false)
    end seconds = 10

    classify_solutions!(deepcopy(result), DefaultClassification())
    SUITE["Classification"]["One Dimensional"]["Default classifications"] = @benchmarkable begin
        classify_solutions!(x, DefaultClassification())
    end setup = (x = deepcopy($result)) evals = 1 seconds = 10

    method = WarmUp(; executor, show_progress=false)
    result = get_steady_states(problem, method)

    Ω_range = range(0.95, 1.05, 100)
    get_noise_spectrum(result, x, 3, LabFrame(); Ω_range)
    get_noise_spectrum(result, x, 3, HarmonicFrame(); Ω_range)

    SUITE["Linear response"]["Lab frame"]["Noise spectrum"] = @benchmarkable begin
        get_noise_spectrum($result, $x, 3, LabFrame(); Ω_range=($(Ω_range)))
    end seconds = 10

    SUITE["Linear response"]["Harmonic frame"]["Noise spectrum"] = @benchmarkable begin
        get_noise_spectrum($result, $x, 3, HarmonicFrame(); Ω_range=($(Ω_range)))
    end seconds = 10

    return nothing
end
