# [The Catalyst DSL - Introduction](@id dsl_description)
```@raw html
<details><summary><strong>Environment setup and package installation</strong></summary>
```
The following code sets up an environment for running the code on this page.
```julia
using Pkg
Pkg.activate(; temp = true) # Creates a temporary environment, which is deleted when the Julia session ends.
Pkg.add("Catalyst")
Pkg.add("Latexify")
```
```@raw html
</details>
```
  \
  
In the [introduction to Catalyst](@ref introduction_to_catalyst) we described how the `@reaction_network` [macro](https://docs.julialang.org/en/v1/manual/metaprogramming/#man-macros) can be used to create chemical reaction network (CRN) models. This macro enables a so-called [domain-specific language](https://en.wikipedia.org/wiki/Domain-specific_language) (DSL) for creating CRN models. This tutorial will give a basic introduction on how to create Catalyst models using this macro (from now onwards called "*the Catalyst DSL*"). A [follow-up tutorial](@ref dsl_advanced_options) will describe some of the DSL's more advanced features.

The Catalyst DSL generates a [`ReactionSystem`](@ref) (the [julia structure](https://docs.julialang.org/en/v1/manual/types/#Composite-Types) Catalyst uses to represent CRN models). These can be created through alternative methods (e.g. [programmatically](@ref programmatic_CRN_construction) or [compositionally](@ref compositional_modeling)). [Previous](@ref introduction_to_catalyst) and [following](@ref simulation_intro) tutorials describe how to simulate models once they have been created using the DSL. This tutorial will solely focus on model creation.

Before we begin, we will first load the Catalyst package (which is required to run the code).
```@example dsl_basics_intro
using Catalyst
```

### [Quick-start summary](@id dsl_description_quick_start)
The DSL is initiated through the `@reaction_network` macro, which is followed by one line for each reaction. Each reaction consists of a *rate*, followed lists first of the substrates and next of the products. E.g. a [Michaelis-Menten enzyme kinetics system](@ref basic_CRN_library_mm) can be written as
```@example dsl_basics_intro
rn = @reaction_network begin
    (kB,kD), S + E <--> SE
    kP, SE --> P + E
end
```
Here, `<-->` is used to create a bi-directional reaction (with forward rate `kP` and backward rate `kD`). Next, the model (stored in the variable `rn`) can be used as input to various types of [simulations](@ref simulation_intro).

## [Basic syntax](@id dsl_description_basic_syntax)
The basic syntax of the DSL is
```@example dsl_basics
using Catalyst # hide
rn = @reaction_network begin
    2.0, X --> Y
    1.0, Y --> X
end
```
Here, you start with `@reaction_network begin`, next list all of the model's reactions, and finish with `end`. Each reaction consists of
- A *rate*.
- A (potentially empty) set of *substrates*.
- A (potentially empty) set of *products*.

Each reaction line declares, in order, the rate, the substrate(s), and the product(s). The rate is separated from the substrate(s) by a `,`, and the substrate(s) from the production by a `-->` (other arrows, however, are [also possible](@ref dsl_description_symbols_arrows)). In the above example, our model consists of two reactions. In the first one, `X` (the single substrate) becomes `Y` (the single product) at rate `2.0`. In the second reaction, `Y` becomes `X` at rate `1.0`.

Finally, `rn = ` is used to store the model in the variable `rn` (a normal Julia variable, which does not need to be called `rn`).

## [Defining parameters and species in the DSL](@id dsl_description_parameters_basics)
Typically, the rates are not constants, but rather parameters (which values can be set e.g. at [the beginning of each simulation](@ref simulation_intro_ODEs)). To set parametric rates, simply use whichever symbol you wish to represent your parameter with. E.g. to set the above rates to `a` and `b`, we use:
```@example dsl_basics
rn = @reaction_network begin
    a, X --> Y
    b, Y --> X
end
```

Here we have used single-character symbols to designate all species and parameters. Multi-character symbols, however, are also permitted. E.g. we could call the rates `kX` and `kY`:
```@example dsl_basics
rn = @reaction_network begin
    kX, X --> Y
    kY, Y --> X
end
```
Generally, anything that is a [permitted Julia variable name](https://docs.julialang.org/en/v1/manual/variables/#man-allowed-variable-names) can be used to designate a species or parameter in Catalyst.

## [Different types of reactions](@id dsl_description_reactions)

### [Reactions with multiple substrates or products](@id dsl_description_reactions_multiples)
Previously, our reactions have had a single substrate and a single product. However, reactions with multiple substrates and/or products are possible. Here, all the substrates (or products) are listed and separated by a `+`. E.g. to create a model where `X` and `Y` bind (at rate `kB`) to form `XY` (which then can dissociate, at rate `kD`, to form `XY`) we use:
```@example dsl_basics
rn = @reaction_network begin
    kB, X + Y --> XY
    kD, XY --> X + Y
end
```
Reactions can have any number of substrates and products, and their names do not need to have any relationship to each other, as demonstrated by the following mock model:
```@example dsl_basics
rn = @reaction_network begin
    k, X + Y + Z --> A + B + C + D
end
```

### [Reactions with degradation or production](@id dsl_description_reactions_degradation_and_production)
Some reactions have no products, in which case the substrate(s) are degraded (i.e. removed from the system). To denote this, set the reaction's right-hand side to `0`. Similarly, some reactions have no substrates, in which case the product(s) are produced (i.e. added to the system). This is denoted by setting the left-hand side to `0`. E.g. to create a model where a single species `X` is both created (in the first reaction) and degraded (in a second reaction), we use:
```@example dsl_basics
rn = @reaction_network begin
    p, 0 --> X
    d, X --> 0
end
```

### [Reactions with non-unitary stoichiometries](@id dsl_description_reactions_stoichiometries)
Reactions may include multiple copies of the same reactant (i.e. a substrate or a product). To specify this, the reactant is preceded by a number indicating its number of copies (also called the reactant's *stoichiometry*). E.g. to create a model where two copies of `X` dimerise to form `X2` (which then dissociate back to two `X` copies) we use:
```@example dsl_basics
rn = @reaction_network begin
    kB, 2X --> X2
    kD, X2 --> 2X
end
```
Reactants whose stoichiometries are not defined are assumed to have stoichiometry `1`. Any integer number can be used, furthermore, [decimal numbers and parameters can also be used as stoichiometries](@ref dsl_description_stoichiometries). A discussion of non-unitary (i.e. not equal to `1`) stoichiometries affecting the created model can be found [here](@ref introduction_to_catalyst_ratelaws).

Stoichiometries can be combined with `()` to define them for multiple reactants. Here, the following (mock) model declares the same reaction twice, both with and without this notation:
```@example dsl_basics
rn = @reaction_network begin
    k, 2X + 3(Y + 2Z) --> 5(V + W)
    k, 2X + 3Y + 6Z --> 5V + 5W
end
```

## [Bundling of similar reactions](@id dsl_description_reaction_bundling)

### [Bi-directional (or reversible) reactions](@id dsl_description_reaction_bundling_reversible)
As is the case for the following two-state model:
```@example dsl_basics
rn_bidir = @reaction_network begin
    k1, X1 --> X2
    k2, X2 --> X1
end
```
it is common that reactions occur in both directions (so-called *bi-directional* reactions). Here, it is possible to bundle the reactions into a single line by using the `<-->` arrow. When we do this, the rate term must include two separate rates (one for each direction, these are enclosed by a `()` and separated by a `,`). I.e. the two-state model can be declared using:
```@example dsl_basics
rn_bidir = @reaction_network begin
    (k1,k2), X1 <--> X2
end
```
Here, the first rate (`k1`) denotes the *forward rate* and the second rate (`k2`) the *backwards rate*.

Catalyst also permits writing pure backwards reactions. These use identical syntax to forward reactions, but with the `<--` arrow:
```@example dsl_basics
rn_ytox = @reaction_network begin
    k, X <-- Y
end
```
Here, the substrate(s) are on the right-hand side and the product(s) are on the left-hand side. Hence, the above model can be written identically using:
```@example dsl_basics
rn_ytox = @reaction_network begin
    k, Y --> X
end
```
Generally, using forward reactions is clearer than backwards ones, with the latter typically never being used.

### [Bundling similar reactions on a single line](@id dsl_description_reaction_bundling_similar)
There exist additional situations where models contain similar reactions (e.g. systems where all system components degrade at identical rates). Reactions which share either rates, substrates, or products can be bundled into a single line. Here, the parts which are different for the reactions are written using `(,)` (containing one separate expression for each reaction). E.g., let us consider the following model where species `X` and `Y` both degrade at the rate `d`:
```@example dsl_basics
rn_deg = @reaction_network begin
    d, X --> 0
    d, Y --> 0
end
```
These share both their rates (`d`) and products (`0`), however, the substrates are different (`X` and `Y`). Hence, the reactions can be bundled into a single line using the common rate and product expression while providing separate substrate expressions:
```@example dsl_basics
rn_deg = @reaction_network begin
    d, (X,Y) --> 0
end
```
This declaration of the model is identical to the previous one. Reactions can share any subset of the rate, substrate, and product expression (the cases where they share all or none, however, do not make sense to use). I.e. if the two reactions also have different degradation rates:
```@example dsl_basics
rn_deg2 = @reaction_network begin
    dX, X --> 0
    dY, Y --> 0
end
```
This can be represented using:
```@example dsl_basics
rn_deg2 = @reaction_network begin
    (dX,dY), (X,Y) --> 0
end
```

It is possible to use bundling for any number of reactions. E.g. in the following model we bundle the conversion of a species $X$ between its various forms (where all reactions use the same rate $k$):
```@example dsl_basics
rn = @reaction_network begin
    k, (X0,X1,X2,X3) --> (X1,X2,X3,X4)
end
```

It is possible to combine bundling with bi-directional reactions. In this case, the rate is first split into the forward and backwards rates. These may then (or may not) indicate several rates. We exemplify this using the two following two (identical) networks, created with and without bundling.
```@example dsl_basics
rn_sp = @reaction_network begin
    kf, S --> P1
    kf, S --> P2
    kb_1, P1 --> S
    kb_2, P2 --> S
end
```
```@example dsl_basics
rn_sp = @reaction_network begin
    (kf, (kb_1, kb_2)), S <--> (P1,P2)
end
```

Like when we designated stoichiometries, reaction bundling can be applied very generally to create some truly complicated reactions:
```@example dsl_basics
rn = @reaction_network begin
    ((pX, pY, pZ),d), (0, Y0, Z0) <--> (X, Y, Z1+Z2)
end
```
However, like for the above model, bundling reactions too zealously can reduce (rather than improve) a model's readability.

The one exception to reaction bundling is that we do not permit the user to provide multiple rates but only set one set each for the substrates and products. I.e.
```julia
rn_erroneous = @reaction_network begin
    (k1,k2), X --> Y
end
```
is not permitted (due to this notation's similarity to a bidirectional reaction). However, if multiples are provided for substrates and/or products, like `(k1,k2), (X1,X2) --> Y`, then bundling works.


## [Non-constant reaction rates](@id dsl_description_nonconstant_rates)
So far we have assumed that all reaction rates are constant (being either a number of a parameter). Non-constant rates that depend on one (or several) species are also possible. More generally, the rate can be any valid expression of parameters and species.

Let us consider a model with an activator (`A`, which degraded at a constant rate) and a protein (`P`). The production rate of `P` depends both on `A` and a parameter (`kP`). We model this through:
```@example dsl_basics
rn_ap = @reaction_network begin
    d, A --> 0
    kP*A, 0 --> P
end
```
Here, `P`'s production rate will be reduced as `A` decays. We can [print the ODE this model produces with `Latexify`](@ref visualisation_latex):
```@example dsl_basics
using Latexify
latexify(rn_ap; form = :ode)
latexify(rn_ap; form = :ode, math_delimiters = true) # hide
```

In this case, we can generate an equivalent model by instead adding `A` as both a substrate and a product to `P`'s production reaction:
```@example dsl_basics
rn_ap_alt = @reaction_network begin
    d, A --> 0
    kp, A --> A + P
end
```
We can confirm that this generates the same ODE:
```@example dsl_basics
latexify(rn_ap_alt; form = :ode)
latexify(rn_ap_alt; form = :ode, math_delimiters = true) # hide
```
Here, while these models will generate identical ODE, SDE, and jump simulations, the chemical reaction network models themselves are not equivalent. Generally, as pointed out in the two notes below, using the second form is preferable.
!!! warning
    While `rn_ap` and `rn_ap_alt` will generate equivalent simulations, for jump simulations, the first model will have reduced performance as it generates a less performant representation of the system in JumpProcesses. It is generally recommended to write pure mass action reactions such that there is just a single constant within the rate constant expression for optimal performance of jump process simulations.

!!! danger
    Catalyst automatically infers whether quantities appearing in the DSL are species or parameters (as described [here](@ref dsl_advanced_options_declaring_species_and_parameters)). Generally, anything that does not appear as a reactant is inferred to be a parameter. This means that if you want to model a reaction activated by a species (e.g. `kp*A, 0 --> P`), but that species does not occur as a reactant, it will be interpreted as a parameter. This can be handled by [manually declaring the system species](@ref dsl_advanced_options_declaring_species_and_parameters).

Above we used a simple example where the rate was the product of a species and a parameter. However, any valid Julia expression of parameters, species, and values can be used. E.g the following is a valid model:
```@example dsl_basics
rn = @reaction_network begin
    2.0 + X^2, 0 --> X + Y
    k1 + k2^k3, X --> ∅
    pi * X/(sqrt(2) + Y), Y → ∅
end
```

### [Using functions in rates](@id dsl_description_nonconstant_rates_functions)
It is possible for the rate to contain Julia functions. These can either be functions from Julia's standard library:
```@example dsl_basics
rn = @reaction_network begin
    d, A --> 0
    kp*sqrt(A), 0 --> P
end
```
or ones defined by the user:
```@example dsl_basics
custom_function(p1, p2, X) = (p1 + X) / (p2 + X)
rn = @reaction_network begin
    d, A --> 0
    custom_function(k1,k2,E), 0 --> P
end
```

### [Pre-defined functions](@id dsl_description_nonconstant_rates_available_functions)
Two functions frequently used within systems biology are the [*Michaelis-Menten*](https://en.wikipedia.org/wiki/Michaelis%E2%80%93Menten_kinetics) and [*Hill*](https://en.wikipedia.org/wiki/Hill_equation_(biochemistry)) functions. These are pre-defined in Catalyst and can be called using `mm(X,v,K)` and `hill(X,v,K,n)`. E.g. a self-activation loop where `X` activates its own production through a Hill function can be created using:
```@example dsl_basics
rn = @reaction_network begin
    hill(X,v,K,n), 0 --> P
    d, X --> 0
end
```

Catalyst comes with the following predefined functions:
- The Michaelis-Menten function: $mm(X,v,K) = v * X/(X + K)$.
- The repressive Michaelis-Menten function: $mmr(X,v,K) = v * K/(X + K)$.
- The Hill function: $hill(X,v,K,n) = v * (X^n)/(X^n + K^n)$.
- The repressive Hill function: $hillr(X,v,K,n) = v * (K^n)/(X^n + K^n)$.
- The activating/repressive Hill function: $hillar(X,Y,v,K,n) = v * (X^n)/(X^n + Y^n + K^n)$.

For nonnegative concentrations and positive exponents, the Hill functions scale the inputs
to avoid overflow and underflow. For example, `hill(1e40, 1, 1e40, 10)` returns `0.5`
even though `1e40^10` overflows in `Float64`.

Numerical problem constructors such as `ODEProblem(rn, ...)` preserve Hill calls by default
and expand `mm` and `mmr`. Set `expand_catalyst_funs = true` to expand all five functions
into the formulas above, or `false` to keep all five calls. Symbolic model constructors
such as `ode_model(rn)` expand all five by default. If you build a model before creating
a numerical problem, use `ode_model(rn; expand_catalyst_funs = false)` to retain the
scaled evaluation.

### [Registration of non-algebraic functions](@id dsl_description_nonconstant_rates_function_registration)
Previously we showed how user-defined functions [can be used in rates directly](@ref dsl_description_nonconstant_rates_available_functions). For functions containing more complicated syntax (e.g. `for` loops or `if` statements), we must add an additional step: registering it using the `@register_symbolic` macro. Below we define a non-standard function of one variable. Next, we register it using `@register_symbolic`, after which we can use it within the DSL.
```@example dsl_basics
weirdfunc(x) = round(x) + 2.0
@register_symbolic weirdfunc(X)
rn = @reaction_network begin
    weirdfunc(X), 0 --> X
    d, X --> 0
end
```

### [Time-dependant rates](@id dsl_description_nonconstant_rates_time)
Previously we have assumed that the rates are independent of the time variable, $t$. However, time-dependent reactions are also possible. Here, simply use `t` to represent the time variable. E.g., to create a production/degradation model where the production rate decays as time progresses, we can use:
```@example dsl_basics
rn = @reaction_network begin
    kp/(1 + t), 0 --> P
    d, P --> 0
end
```

Like previously, `t` can be part of any valid expression. E.g. to create a reaction with a cyclic rate (e.g. to represent a [circadian system](https://en.wikipedia.org/wiki/Circadian_rhythm)) we can use:
```@example dsl_basics
rn = @reaction_network begin
    A*(sin(2π*f*t - ϕ)+1)/2, 0 --> P
    d, P --> 0
end
```

!!! warning
    Models with explicit time-dependent rates require additional steps to correctly
    convert to stochastic chemical kinetics jump process representations. See
    [here](https://github.com/SciML/Catalyst.jl/issues/636#issuecomment-1500311639)
    for guidance on manually creating such representations. Enabling
    Catalyst to handle this seamlessly is work in progress.

## [Non-standard stoichiometries](@id dsl_description_stoichiometries)

### [Non-integer stoichiometries](@id dsl_description_stoichiometries_decimal)
Previously all stoichiometric constants have been integer numbers, however, decimal numbers are also permitted. Here we create a birth-death model where each production reaction produces 1.5 units of `X`:
```@example dsl_basics
rn = @reaction_network begin
    p, 0 --> 1.5X
    d, X --> 0
end
```
It is also possible to have non-integer stoichiometric coefficients for substrates. However, in this case the `combinatoric_ratelaw = false` option must be used. We note that non-integer stoichiometric coefficients do not make sense in most fields, however, this feature is available for use for models where it does make sense.

### [Parametric stoichiometries](@id dsl_description_stoichiometries_parameters)
It is possible for stoichiometric coefficients to be parameters. E.g. here we create a generic polymerisation system where `n` copies of `X` bind to form `Xn`:
```@example dsl_basics
rn = @reaction_network begin
    @parameters n::Int64 
    (kB,kD), n*X <--> Xn
end
```
Now we can designate the value of `n` through a parameter when we e.g. create an `ODEProblem`:
```@example dsl_basics
u0 = [:X => 5.0, :Xn => 1.0]
ps = [:kB => 1.0, :kD => 0.1, :n => 4]
oprob = ODEProblem(rn, u0, (0.0, 1.0), ps)
nothing # hide
```

!!! note
    Using non-integer stoichiometric coefficients is possible. However, this requires both using the `combinatoric_ratelaw = false` option, and also explicitly designating the stoichiometric parameter as a `Float64` using the approach described [here](@ref dsl_advanced_options_parameter_types).

## [Using special symbols](@id dsl_description_symbols)
Julia permits any Unicode characters to be used in variable names, thus Catalyst can use these as well. Below we describe some cases where this can be useful. No functionality is, however, tied to this.

### [Using ∅ in degradation/production reactions](@id dsl_description_symbols_empty_set)
Previously, we described how `0` could be used to [create degradation or production reactions](@ref dsl_description_reactions_degradation_and_production). Catalyst permits the user to instead use the `∅` symbol. E.g. the production/degradation system can alternatively be written as:
```@example dsl_basics
rn_pd = @reaction_network begin
    p, ∅ --> X
    d, X --> ∅
end
```

### [Using special arrow symbols](@id dsl_description_symbols_arrows)
Catalyst uses `-->`, `<-->`, and `<--` to denote forward, bi-directional, and backwards reactions, respectively. Several unicode representations of these arrows are available. Here,
- `>`, `→`, `↣`, `↦`, `⇾`, `⟶`, `⟼`, `⥟`, `⥟`, `⇀`, and `⇁` can be used to represent forward reactions.
- `↔`, `⟷`, `⇄`, `⇆`, `⇌`, `⇋`, , and `⇔` can be used to represent bi-directional reactions.
- `<`, `←`, `↢`, `↤`, `⇽`, `⟵`, `⟻`, `⥚`, `⥞`, `↼`, , and `↽` can be used to represent backwards reactions.

E.g. the production/degradation system can alternatively be written as:
```@example dsl_basics
rn_pd = @reaction_network begin
    p, ∅ → X
    d, X → ∅
end
```

### [Using special symbols to denote species or parameters](@id dsl_description_symbols_special)
A range of possible characters are available which can be incorporated into species and parameter names. This includes, but is not limited to:
- Greek letters (e.g `α`, `σ`, `τ`, and `Ω`).
- Superscript and subscript characters (to create e.g. `k₁`, `k₂`, `Xₐ`, and `Xᴾ`).
- Non-latin, non-greek, letters (e.g. `ä`, `Д`, `س`, and `א`).
- Other symbols (e.g. `£`, `ℂ`, `▲`, and `♠`).

An example of how this can be used to create a neat-looking model can be found in [Schwall et al. (2021)](https://www.embopress.org/doi/full/10.15252/msb.20209832) where it was used to model a sigma factor V circuit in the bacteria *Bacillus subtilis*:
```@example dsl_basics
σᵛ_model = @reaction_network begin
    v₀ + hill(σᵛ,v,K,n), ∅ → σᵛ + A
    kdeg, (σᵛ, A, Aσᵛ) → ∅
    (kB,kD), A + σᵛ ↔ Aσᵛ
    L, Aσᵛ → σᵛ
end
nothing # hide
```

This functionality can also be used to create less serious models:
```@example dsl_basics
rn = @reaction_network begin
    🍦, 😢 --> 😃
end
```

It should be noted that the following symbols are *not permitted* to be used as species or parameter names:
- `pi` and `π` (used in Julia to denote [`3.1415926535897...`](https://en.wikipedia.org/wiki/Pi)).
- `ℯ` (used in Julia to denote [Euler's constant](https://en.wikipedia.org/wiki/Euler%27s_constant)).
- `t` (used to denote the [time variable](@ref dsl_description_nonconstant_rates_time)).
- `∅` ([used for production/degradation reactions](@ref dsl_description_symbols_empty_set)).
- `im` (used in Julia to represent [complex numbers](https://docs.julialang.org/en/v1/manual/complex-and-rational-numbers/#Complex-Numbers)).
- `nothing` (used in Julia to denote [nothing](https://docs.julialang.org/en/v1/base/constants/#Core.nothing)).
- `Γ` (used by Catalyst to represent [conserved quantities](@ref conservation_laws)).
