# [Surface Plasmon Resonance Model Example](@id surface_plasmon_resonance_model_Example)

In this [surface plasmon resonance](https://en.wikipedia.org/wiki/Surface_plasmon_resonance) example, we use the Catalyst DSL to model reversible binding between an antigen and an immobilised receptor. We then use simulated measurements to estimate the association rate constant $k_{\mathrm{on}}$, the dissociation rate constant $k_{\mathrm{off}}$, and the signal scale $s$. See [parameter fitting for ODEs](@ref optimization_parameter_fitting) for an introduction to the fitting workflow.

The species $A$ and $B$ represent free and bound receptors, respectively. In each experiment, we hold the antigen concentration $\alpha$ constant during association. At `switch_time`, a discrete event sets $\alpha$ to zero to represent the washout. The solver stops at that time so it can apply the event before continuing through the dissociation phase.

```@example spr_ex
using Catalyst, OrdinaryDiffEq, OptimizationBase, OptimizationOptimJL, Plots, Random
using SciMLBase: successful_retcode

spr = @reaction_network begin
    @parameters switch_time
    @discretes α(t)
    @discrete_events (t == switch_time) => [α => 0.0]
    (α * k_on, k_off), A <--> B
end

switch_time = 2.0
tspan = (0.0, 4.0)
concentrations = [0.1, 0.2, 0.3, 0.4]
sample_times = range(tspan[1], tspan[2]; length = 1001)
u0 = [:A => 10.0, :B => 0.0]
prob = ODEProblem(
    spr, u0, tspan,
    [:k_on => 100.0, :k_off => 10.0, :α => first(concentrations), :switch_time => switch_time]
)
nothing # hide
```

We simulate the amount of bound receptor at each concentration and add multiplicative noise to generate synthetic measurements. The signal scale used to generate the measurements is $s = 1$.

```@example spr_ex
function bound_receptors(k_on, k_off, concentration, times)
    experiment = remake(
        prob; tspan = (first(times), last(times)),
        p = [:k_on => k_on, :k_off => k_off, :α => concentration]
    )
    sol = solve(
        experiment, Tsit5(); saveat = times, tstops = [switch_time],
        reltol = 1.0e-8, abstol = 1.0e-10
    )
    @assert successful_retcode(sol)
    return sol(times; idxs = :B).u
end

rng = Xoshiro(42)
traces = [bound_receptors(100.0, 10.0, α, sample_times) for α in concentrations]
measurements = [trace .* (0.95 .+ 0.1 .* rand(rng, length(trace))) for trace in traces]

plt = plot(; xlabel = "Time", ylabel = "Signal", legend = :topright)
for (i, α) in enumerate(concentrations)
    plot!(plt, sample_times, traces[i]; color = i, label = "α = $α")
    scatter!(plt, sample_times, measurements[i]; color = i, label = false, markersize = 2)
end
Catalyst.PNG(plot(plt; fmt = :png, dpi = 200)) # hide
```

We fit all concentrations at once by minimising the mean squared difference between the measurements and the predicted signal $sB(t)$. Averaging keeps the scale of the gradient independent of the number of measurements. BFGS uses forward-mode automatic differentiation to compute the gradient. We optimise the logarithms of the parameters so that the rates and signal scale stay positive.

```@example spr_ex
function fit_parameters(initial_guess, end_time)
    last_sample = searchsortedlast(sample_times, end_time)
    times = sample_times[1:last_sample]
    function loss(log_parameters, _)
        k_on, k_off, scale = exp.(log_parameters)
        squared_error = sum(zip(concentrations, measurements)) do (α, measured)
            signal = scale .* bound_receptors(k_on, k_off, α, times)
            return sum(abs2, signal .- view(measured, 1:last_sample))
        end
        return squared_error / (length(concentrations) * length(times))
    end

    opt_function = OptimizationFunction(loss, AutoForwardDiff())
    opt_problem = OptimizationProblem(opt_function, log.(initial_guess))
    fit = solve(opt_problem, OptimizationOptimJL.BFGS())
    @assert successful_retcode(fit)
    return exp.(fit.u)
end

association_fit = fit_parameters([70.0, 8.0, 0.8], switch_time)
full_fit = fit_parameters(association_fit, last(tspan))
(; k_on = full_fit[1], k_off = full_fit[2], scale = full_fit[3])
```

The first fit uses the association measurements through the switch time. The second uses that estimate as its starting point and fits the full time series, including the dissociation measurements. We compare the resulting curves with the synthetic measurements for each concentration.

```@example spr_ex
k_on, k_off, scale = full_fit
plt = plot(; xlabel = "Time", ylabel = "Signal", legend = :topright)
for (i, α) in enumerate(concentrations)
    signal = scale .* bound_receptors(k_on, k_off, α, sample_times)
    scatter!(plt, sample_times, measurements[i]; color = i, label = false, markersize = 2)
    plot!(plt, sample_times, signal; color = i, label = "α = $α", linestyle = :dash, linewidth = 2)
end
Catalyst.PNG(plot(plt; fmt = :png, dpi = 200)) # hide
```
