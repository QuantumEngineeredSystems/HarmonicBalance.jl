```@meta
EditURL = "../../../examples/forward_transmission.jl"
```

# Linear response and transmission/reflection coeffictients for magnon three-wave mixing

````@example forward_transmission
using HarmonicSteadyState, QuantumCumulants, Plots
````

Consider a model of nonlinear magnon-magnon coupling, as described in [this](https://arxiv.org/abs/2506.11527) paper. The model describes  a three-wave mixing interaction between a strongly driven ``k=0`` FMR mode and two parametricallly excited propagating modes with opposite momentum ``\pm k`` and at half frequency. In this notebook, we will show how the mean-field approximation can be used to calculate steady states, and to calculate the ``S_{21}`` transmission coefficient.

````@example forward_transmission
hm = FockSpace(:magnon)
hc = FockSpace(:polariton)
h = hm ⊗ hc  # Hilbertspace

@qnumbers m::Destroy(h, 1) c::Destroy(h, 2) # Operators

@variables Δ::Real Vk::Real Ωd::Real γm::Real γk::Real # Parameters
param = [Δ, Vk, Ωd, γm, γk]

H_RWA_sym = (
    Δ * m' * m + Δ / 2 * c' * c + Vk * m * c' * c' + Vk * m' * c * c + (Ωd * m + Ωd * m')
)
ops = [m, m', c, c'] # Operators for meanfield evolution

eqs_RWA = meanfield(ops, H_RWA_sym, [m, c]; rates=[γm, γk], order=1)
eqs_completed_RWA = complete(eqs_RWA) # Meanfield equations using QuantumCumulants.jl
````

We can use this meanfield equations to construct a `HarmonicEquation` object in HarmonicSteadyState.jl. In the construction, additional information is computed, such as the Jacobian of the equations, which is used to determine the stability if the the steady states.

````@example forward_transmission
harmonic_eq = HarmonicEquation(eqs_completed_RWA, param)
````

Let's sweep the power of the drive ``\Omega_d``, with ``\Delta=0``, and solve for the steady state. The steady-state solutions show that the FMR mode saturates after a threshold power, followed by the coherent excitation of the parametrically induced counter-propagating modes.

````@example forward_transmission
drive_range = range(0, 1.8, 100)
fixed = (Δ => 0, Vk => 0.0002, γm => 0.1, γk => 0.01)
varied = (Ωd => drive_range)
result = get_steady_states(harmonic_eq, Pointwise(TotalDegree()), varied, fixed)

plot(plot(result; y="sqrt(mᵣ^2 + mᵢ^2)"), plot(result; y="sqrt(cᵣ^2 + cᵢ^2)"))
````

# Linear response and S21

To find the response of the driven system to a second, weak probe, we use the method described [here](https://quantumengineeredsystems.github.io/HarmonicBalance.jl/stable/background/stability_response#linresp_background). Here, we calculate the response in the same rotating frame as the Hamiltonian. The linear response is related to the scattering parameter ``S_{21}`` by

```math
S_{21}(\omega)=1-\sqrt{\kappa_{ext}} \chi(\omega),
```

where ``\kappa_{ext}`` is the coupling of the system to the measurement apparatus.

The result below shows the characteristic splitting of the magnon resonance above the power threshold, which matches the experiment.

We probe the magnon `m` in the frame of the Hamiltonian, and follow branch 1 below the
threshold and branch 3 above it.

````@example forward_transmission
Ω_range = range(-0.1, 0.1, 500)
branches = [stable ? 1 : 3 for stable in get_class(result, 1, "stable")]
χ = get_susceptibility(result, m, branches, HarmonicFrame(); Ω_range)
κ_ext = 0.05
S21 = 1 .- χ * κ_ext / 2
S21_log = 20 .* log10.(abs.(S21)) # expressed in dB

heatmap(Ω_range, drive_range, transpose(S21_log); c=:matter, cbar_title="S21 (dB)")
ylabel!("Ω_d")
xlabel!("Probe detuning")
````

---

*This page was generated using [Literate.jl](https://github.com/fredrikekre/Literate.jl).*

