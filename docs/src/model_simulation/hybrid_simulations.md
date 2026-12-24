# [Hybrid simulations](@id hybrid_simulations)
```@raw html
<details><summary><strong>Environment setup and package installation</strong></summary>
```
The following code sets up an environment for running the code on this page.
```julia
using Pkg
Pkg.activate(; temp = true) # Creates a temporary environment, which is deleted when the Julia session ends.
Pkg.add("Catalyst")
Pkg.add("JumpProcesses")
Pkg.add("DiffEqNoiseProcess")
Pkg.add("OrdinaryDiffEq")
Pkg.add("Plots")
Pkg.add("StochasticDiffEq")
```
```@raw html
</details>
```
```@raw html
<details><summary><strong>Quick-start example</strong></summary>
```
The following code provides a brief example of a hybrid simulation (ODE/jump).
```julia
using Catalyst, JumpProcesses, OrdinaryDiffEq, Plots

# A gene switching between inactive (Gi) and active (Ga) states.
# When active, it produces protein X. Gene switching is simulated as a jump process;
# protein dynamics are simulated as an ODE.
rn = @reaction_network begin
    @default_physical_scale ODE
    kOn, Gi --> Ga, [Jump]
    kOff, Ga --> Gi, [Jump]
    p, Ga --> Ga + X
    d, X --> 0
end

# Create a HybridProblem and solve with an ODE solver.
u0 = [:X => 100.0, :Ga => 0.0, :Gi => 1.0]
ps = [:p => 50.0, :d => 0.25, :kOn => 5.0, :kOff => 5.0]
hprob = HybridProblem(rn, u0, (0.0, 10.0), ps)
sol = solve(hprob, Tsit5())
plot(
    plot(sol; idxs = [:Ga, :Gi]),
    plot(sol; idxs = [:X]);
    layout = (2, 1), size = (600,600)
)
```
```@raw html
</details>
```
  \

We have previously described how Catalyst supports [ODE, SDE, and Jump simulations](@ref simulation_intro_theory), each offering a different trade-off between accuracy and performance. Consider a gene switching between an ON and OFF state that, when active, produces a protein at high copy numbers. The discrete, noisy gene-switching events are best captured by a jump process, but simulating the high-copy-number protein dynamics as jumps is prohibitively expensive — the ODE approximation is far more efficient there. Such systems benefit from *hybrid simulations*, where different reactions are resolved at different scales simultaneously.

Catalyst, in conjunction with the [JumpProcesses.jl](https://github.com/SciML/JumpProcesses.jl) package, supports hybrid simulations mixing ODE, SDE, and jump dynamics. Here, each reaction is individually tagged with the *physical scale* at which it should be simulated, by giving the scale's name as [reaction metadata](@ref dsl_advanced_options_reaction_metadata):
- `[ODE]`: the reaction is simulated through an ODE (the reaction rate equation).
- `[SDE]`: the reaction is simulated through an SDE (the chemical Langevin equation).
- `[Jump]`: the reaction is simulated as a jump process (stochastic chemical kinetics).

These are short for `[physical_scale = PhysicalScale.ODE]`, `[physical_scale = PhysicalScale.SDE]`, and `[physical_scale = PhysicalScale.Jump]`. The DSL's physical scale options (including a default scale for a model's reactions) are described in full [here](@ref dsl_advanced_options_physical_scales).

## [Basic example](@id hybrid_simulations_basic)

Consider a gene that switches between an inactive ($Gi$) and active ($Ga$) state, producing a protein ($X$) when active; the protein degrades linearly. We simulate the gene switching as jumps, and the protein's production and degradation through an ODE.
```@example hybrid_simulations_basic
using Catalyst
rn = @reaction_network begin
    kOn, Gi --> Ga, [Jump]
    kOff, Ga --> Gi, [Jump]
    p, Ga --> Ga + X, [ODE]
    d, X --> 0, [ODE]
end
```
Next, we simulate the model by constructing a `HybridProblem`. ODE/jump systems require both `OrdinaryDiffEq` and `JumpProcesses`, and are solved with an ODE solver (here `Tsit5`).
```@example hybrid_simulations_basic
using JumpProcesses, OrdinaryDiffEq, Plots
u0 = [:X => 100.0, :Ga => 0.0, :Gi => 1.0]
ps = [:p => 50.0, :d => 0.25, :kOn => 5.0, :kOff => 5.0]
hprob = HybridProblem(rn, u0, (0.0, 10.0), ps)
sol = solve(hprob, Tsit5())
nothing # hide
```
We plot the two species groups in separate panels so that their very different copy-number scales are both visible.
```@example hybrid_simulations_basic
using Plots
plot(
    plot(sol; idxs = [:Ga, :Gi]),
    plot(sol; idxs = [:X]);
    layout = (2, 1), size = (600,600)
)
```

## [Setting a default physical scale](@id hybrid_simulations_default_scale)
When most reactions should use one scale, and only a few need another, the `@default_physical_scale` option saves tagging every reaction: it sets the scale of all reactions that don't give one. For example, suppose we extend the model with a dimerization step that should also be resolved as an ODE. Rather than tagging every ODE reaction, we make ODE the default and tag only the jump reactions:
```@example hybrid_simulations_basic
rn = @reaction_network begin
    @default_physical_scale ODE
    kOn, Gi --> Ga, [Jump]
    kOff, Ga --> Gi, [Jump]
    p, Ga --> Ga + X
    d, X --> 0
    (kB,kD), 2X <--> X2
end
```
Simulation then proceeds as before:
```@example hybrid_simulations_basic
u0 = [:X => 75.0, :X2 => 50.0, :Ga => 0.0, :Gi => 1.0]
ps = [:p => 50.0, :d => 0.25, :kOn => 5.0, :kOff => 5.0, :kB => 0.1, :kD => 5.0]
hprob = HybridProblem(rn, u0, (0.0, 10.0), ps)
sol = solve(hprob, Tsit5())
plot(
    plot(sol; idxs = [:Ga, :Gi]),
    plot(sol; idxs = [:X, :X2]);
    layout = (2, 1), size = (600,600)
)
```
In a model without `@default_physical_scale`, reactions that don't give a scale have the scale `PhysicalScale.Auto`, and are simulated as jumps by `HybridProblem` (so the `[Jump]` tags in the basic example could have been left out). Their scale can instead be set when the problem is created, through `HybridProblem`'s `default_scale` keyword argument. This is useful for models declared without `@default_physical_scale`, e.g. ones created [programmatically](@ref hybrid_simulations_programmatic) or loaded from a file. The previous simulation can thus also be set up as
```@example hybrid_simulations_basic
rn_auto = @reaction_network begin
    kOn, Gi --> Ga, [Jump]
    kOff, Ga --> Gi, [Jump]
    p, Ga --> Ga + X
    d, X --> 0
    (kB,kD), 2X <--> X2
end
hprob = HybridProblem(rn_auto, u0, (0.0, 10.0), ps; default_scale = PhysicalScale.ODE)
nothing # hide
```
The two defaults differ in when they apply: `@default_physical_scale` sets the reactions' scales when the network is created (making them part of the model), while `default_scale` only applies, when a problem is created, to the reactions whose scale is still `Auto`.

## [Hybrid simulations using SDEs](@id hybrid_simulations_sdes)
SDEs can be mixed into a hybrid simulation using the `[SDE]` scale. The model below has gene switching resolved as jumps, protein production ($X$) resolved as an SDE (CLE approximation), and the remaining reactions resolved as ODEs (the default scale). Here, we also bundle the two gene-switching reactions into a single bidirectional reaction.
```@example hybrid_simulations_basic
rn = @reaction_network begin
    @default_physical_scale ODE
    (kOn,kOff), Gi <--> Ga, ([Jump], [Jump])
    p, Ga --> Ga + X, [SDE]
    d, X --> 0
    (kB,kD), 2X <--> X2
end
```
For bidirectional reactions, the physical scale must be given once for each direction, just as the rate is given twice.

When a simulation contains SDE reactions, both [StochasticDiffEq](https://github.com/SciML/StochasticDiffEq.jl) and [DiffEqNoiseProcess](https://github.com/SciML/DiffEqNoiseProcess.jl) must be loaded, and an SDE solver must be used (here we use `SRIW1`).
```@example hybrid_simulations_basic
using StochasticDiffEq, DiffEqNoiseProcess
u0 = [:X => 75.0, :X2 => 50.0, :Ga => 0.0, :Gi => 1.0]
ps = [:p => 50.0, :d => 0.25, :kOn => 5.0, :kOff => 5.0, :kB => 0.1, :kD => 5.0]
hprob = HybridProblem(rn, u0, (0.0, 10.0), ps)
sol = solve(hprob, SRIW1())
plot(
    plot(sol; idxs = [:Ga, :Gi]),
    plot(sol; idxs = [:X, :X2]);
    layout = (2, 1), size = (600,600)
)
```

## [Hybrid simulations for programmatic models](@id hybrid_simulations_programmatic)
Hybrid simulations can also be carried out for models declared [programmatically](@ref programmatic_CRN_construction). The `physical_scale` metadata is passed to the `Reaction` constructor via the `metadata` keyword argument (the short forms, such as `[Jump]`, and `@default_physical_scale` are DSL syntax only; `HybridProblem`'s `default_scale` argument can be used instead of the latter). The first model from the basic example can be created programmatically as follows:
```@example hybrid_simulations_programmatic
using Catalyst
t = default_t()
@species Gi(t) Ga(t) X(t)
@parameters kOn kOff p d
rxs = [
    Reaction(kOn, [Gi], [Ga]; metadata = [:physical_scale => PhysicalScale.Jump]),
    Reaction(kOff, [Ga], [Gi]; metadata = [:physical_scale => PhysicalScale.Jump]),
    Reaction(p, [Ga], [Ga, X]; metadata = [:physical_scale => PhysicalScale.ODE]),
    Reaction(d, [X], []; metadata = [:physical_scale => PhysicalScale.ODE])
]
@named rn = ReactionSystem(rxs, t)
rn = complete(rn)
```