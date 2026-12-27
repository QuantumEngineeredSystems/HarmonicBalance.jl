# # First-order and complex systems

# The equations of motion need not be those of second-order resonators. Each variable has an
# equation of its own order, real or complex, and rotating it into the frame of a harmonic is
# a choice: `add_harmonic!` rotates a variable, and a variable without harmonics is averaged
# as it is.

using HarmonicBalance, HarmonicSteadyState, Plots

# ## A driven Kerr cavity
# A complex variable is declared as `a(t)::Complex`. Its harmonic ansatz is
# ``a = (u + i v) e^{-i\omega t}``.

@variables t ω0 κ K F ω
@variables a(t)::Complex
kerr = d(a, t) ~ -im * ω0 * a - κ / 2 * a - im * K * conj(a) * a * a - im * F * cos(ω * t)
diff_eq = DifferentialEquation(kerr, a)
add_harmonic!(diff_eq, a, ω)
harmonic_eq = get_harmonic_equations(diff_eq)

# The drive `F cos(ωt)` holds a counter-rotating half, which harmonic balance projects out.
# Krylov-Bogoliubov keeps it beyond first order, in the ansatz of `a`.

krylov_eq = get_krylov_equations(diff_eq; order=2)
fixed = (ω0 => 1.0, κ => 0.1, K => 0.05, F => 0.1)
result = get_steady_states(
    krylov_eq, WarmUp(; show_progress=false), ω => range(0.9, 1.2, 100), fixed
)
plot(result; y="u1^2 + v1^2")

# The lab-frame trajectory of a complex variable is complex.

times = range(0, 4π, 200)
trace = HarmonicSteadyState.to_lab_frame(result, a, times; index=50, branch=1)
plot(times, [real.(trace) imag.(trace)]; label=["Re a" "Im a"], xlabel="t")

# ## Optomechanics: a complex cavity and a real mechanical mode
# The cavity rotates at the drive, the mechanical mode does not: harmonic balance takes its
# zero harmonic, the static displacement of the mirror, and keeps its full equation of motion,
# so its stability is exact.

@variables g Ωm γ x(t)
optomechanics = [
    d(a, t) ~ -im * (ω0 - g * x) * a - κ / 2 * a - im * F * exp(-im * ω * t),
    d(x, t, 2) + γ * d(x, t) + Ωm^2 * x ~ g * conj(a) * a,
]
diff_eq = DifferentialEquation(optomechanics, [a, x])
add_harmonic!(diff_eq, a, ω)
harmonic_eq = get_harmonic_equations(diff_eq)

#

fixed = (ω0 => 1.0, κ => 0.1, F => 0.05, g => 0.1, Ωm => 0.3, γ => 0.01)
result = get_steady_states(
    harmonic_eq, WarmUp(; show_progress=false), ω => range(0.8, 1.5, 200), fixed
)
plot(result; y="u1^2 + v1^2")

# The radiation pressure shifts the cavity and makes it bistable below its resonance. On the
# blue sideband, ``\omega \approx \omega_0 + \Omega_m``, it amplifies the mechanical motion
# and the steady state turns unstable.

# ## The Kapitza pendulum
# A fast oscillation of the pivot stiffens the pendulum. Without a harmonic, Krylov-Bogoliubov
# averages the equation as it is: the high-frequency expansion. The effective restoring force
# ``-(g + A^2 \omega^2 / 2) x`` appears at third order.

@variables A
kapitza = DifferentialEquation(d(x, t, 2) ~ -(g + A * ω^2 * cos(ω * t)) * x, x)
get_krylov_equations(kapitza; order=3)
