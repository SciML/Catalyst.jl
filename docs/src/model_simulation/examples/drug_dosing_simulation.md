# [Simulating Drug Dosing](@id drug_dosing_example)
```@raw html
<details><summary><strong>Environment setup and package installation</strong></summary>
```
The following code sets up an environment for running the code on this page.
```julia
using Pkg
Pkg.activate(; temp = true) # Creates a temporary environment, which is deleted when the Julia session ends.
Pkg.add("Catalyst")
Pkg.add("OrdinaryDiffEq")
Pkg.add("Plots")
```
```@raw html
</details>
```
  \

This tutorial will show how [events](@ref events) can be used to simulate drug dosing. We will use a one-compartment [pharmacokinetic](https://en.wikipedia.org/wiki/Pharmacokinetics) model, for which closed-form solutions are available. These let us check that each simulation is correct. Amounts are in mg, volumes in L, and time in hours. The parameter values are illustrative and do not describe a specific drug.

## [A single oral dose](@id drug_dosing_example_single)
After an oral dose, the drug first reaches the gut ($G$), from which it is absorbed to a central compartment ($A$) at the rate $kₐ$. It is then eliminated from the central compartment. The elimination rate is $CL/V$, where $CL$ is the clearance and $V$ is the volume of distribution. We use an [observable](@ref dsl_advanced_options_observables) to track the drug concentration, $C = A/V$.
```@example drug_dosing
using Catalyst, OrdinaryDiffEq, Plots
oral_model = @reaction_network begin
    @observables C ~ A / V
    kₐ, G --> A
    CL / V, A --> 0
end
nothing # hide
```
Only a fraction of an oral dose, the bioavailability ($F$), reaches the circulation. Hence, we give a single dose at time $0$ by setting the initial amount in the gut to $F$ times the dose:
```@example drug_dosing
dose, F, kₐ, CL, V = 100.0, 0.8, 1.0, 5.0, 50.0
u0 = [:G => F * dose, :A => 0.0]
ps = [:kₐ => kₐ, :CL => CL, :V => V]
oprob = ODEProblem(oral_model, u0, (0.0, 48.0), ps)
sol = solve(oprob, Tsit5(); abstol = 1e-9, reltol = 1e-9)
plot(sol; idxs = :C, label = "Simulation", xguide = "Time (h)", yguide = "Concentration (mg/L)")
```
The concentration has a known solution (the [Bateman equation](https://en.wikipedia.org/wiki/Bateman_equation)), which we can compare with the simulation:
```@example drug_dosing
k = CL / V
bateman(t) = F * dose * kₐ / (V * (kₐ - k)) * (exp(-k * t) - exp(-kₐ * t))
plot!(bateman, 0.0, 48.0; label = "Bateman equation", linestyle = :dash)
```
The peak concentration is reached at $t_{max} = \ln(kₐ/k)/(kₐ - k)$. Here, the simulated and exact peak concentrations are:
```@example drug_dosing
tmax = log(kₐ / k) / (kₐ - k)
(tmax = tmax, simulated = sol(tmax; idxs = :C), exact = bateman(tmax))
```

## [Repeated oral doses](@id drug_dosing_example_repeated)
Most drugs are given repeatedly. We model this with a [periodic event](@ref periodic_event_simulation_example), which adds a new dose to the gut every 12 hours. The first dose is still given by the initial condition.
```@example drug_dosing
repeated_model = @reaction_network begin
    @parameters F dose
    @observables C ~ A / V
    @discrete_events begin
        12.0 => [G => G + F * dose]
    end
    kₐ, G --> A
    CL / V, A --> 0
end
ps = [:kₐ => kₐ, :CL => CL, :V => V, :F => F, :dose => dose]
oprob = ODEProblem(repeated_model, u0, (0.0, 120.0), ps)
sol = solve(oprob, Tsit5(); abstol = 1e-9, reltol = 1e-9)
plot(sol; idxs = :C, label = "Simulation", xguide = "Time (h)", yguide = "Concentration (mg/L)")
```
The drug accumulates until the amount absorbed and the amount eliminated during each dosing interval ($τ$) are equal. At this steady state, the average concentration is $F \cdot dose/(CL \cdot τ)$. We can compare this to the average over the last dosing interval:
```@example drug_dosing
τ = 12.0
C_avg = F * dose / (CL * τ)
hline!([C_avg]; label = "Steady state average", linestyle = :dash)
```
```@example drug_dosing
ts = range(108.0, 120.0; length = 1001)[1:(end - 1)]
(last_interval_sample_mean = sum(sol(ts; idxs = :C).u) / length(ts), steady_state_mean = C_avg)
```

## [An intravenous infusion](@id drug_dosing_example_infusion)
During an intravenous infusion, the drug enters the central compartment at a constant rate, $R$. We model this as a zeroth-order reaction, and use an event to set its rate to $0$ when the infusion ends.
```@example drug_dosing
infusion_model = @reaction_network begin
    @parameters t_end
    @observables C ~ A / V
    @discrete_events begin
        (t == t_end) => [R => 0.0]
    end
    R, 0 --> A
    CL / V, A --> 0
end
R, t_end = 25.0, 4.0
ps = [:CL => CL, :V => V, :R => R, :t_end => t_end]
oprob = ODEProblem(infusion_model, [:A => 0.0], (0.0, 24.0), ps)
sol = solve(oprob, Tsit5(); tstops = [t_end], abstol = 1e-9, reltol = 1e-9)
plot(sol; idxs = :C, label = "Simulation", xguide = "Time (h)", yguide = "Concentration (mg/L)")
```
Here, we use `tstops` to ensure that the solver stops exactly when the infusion ends, as otherwise the event might [not be triggered](@ref events). The highest concentration is reached at this time, and is $(R/CL)(1 - e^{-k \cdot t_{end}})$:
```@example drug_dosing
C_end = R / CL * (1 - exp(-k * t_end))
(simulated = sol(t_end; idxs = :C), exact = C_end)
```
After the infusion ends, the concentration decays exponentially from this peak. At $t = 24$ hours, it is $C_{end} \cdot e^{-k(24 - t_{end})}$:
```@example drug_dosing
(simulated = sol(24.0; idxs = :C), exact = C_end * exp(-k * (24.0 - t_end)))
```
