module SciMLBaseExt

using SciMLBase: ODESolution
using QuestBase: HarmonicEquation
using HarmonicSteadyState: HarmonicSteadyState, transform_solutions

function HarmonicSteadyState.transform_solutions(
    soln::ODESolution, f::String, harm_eq::HarmonicEquation
)
    return transform_solutions(soln.u, f, harm_eq)
end

function HarmonicSteadyState.transform_solutions(
    s::ODESolution, funcs::Vector{String}, harm_eq::HarmonicEquation
)
    return [transform_solutions(s, f, harm_eq) for f in funcs]
end

end
