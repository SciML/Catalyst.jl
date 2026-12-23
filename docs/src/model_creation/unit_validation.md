# [Unit validation](@id unit_validation)
```@raw html
<details><summary><strong>Environment setup and package installation</strong></summary>
```
The following code sets up an environment for running the code on this page.
```julia
using Pkg
Pkg.activate(; temp = true)
Pkg.add("Catalyst")
Pkg.add("DynamicQuantities")
Pkg.add("OrdinaryDiffEq")
```
```@raw html
</details>
```
Catalyst can check that a model's units are consistent. Units are attached to the independent variable, species and parameters as metadata, and Catalyst then checks that every species has the same units and that every rate law has units of (species units)/(time units). This catches mistakes such as a rate constant with the wrong units, which would otherwise only show up as wrong simulation results.

Units are written with the `us"..."` string macro from [DynamicQuantities.jl](https://github.com/SymbolicML/DynamicQuantities.jl). These are symbolic units, which keep units such as `mg` or `μM` as written. Concrete units created with `u"..."` are converted to SI base units and are not supported.

## [Declaring units](@id unit_validation_declaring)
As an example we use a one-compartment pharmacokinetic model of an oral dose. The drug moves from the gut (`Depot`) into the body (`Central`) with absorption rate constant `ka`, and is eliminated with clearance `CL` from a volume of distribution `V`. Both species are amounts in mg and time is in hours. The `@unit_checks true` option makes Catalyst validate the units when the model is created.
```@example unit1
using Catalyst, DynamicQuantities
pk_model = @reaction_network begin
    @unit_checks true
    @ivs t [unit = us"hr"]
    @species begin
        Depot(t), [unit = us"mg"]
        Central(t), [unit = us"mg"]
    end
    @parameters begin
        ka, [unit = us"hr^(-1)"]
        CL, [unit = us"L/hr"]
        V, [unit = us"L"]
    end
    ka, Depot --> Central
    CL / V, Central --> 0
end
```
The rate of the absorption reaction is `ka * Depot`, with units of mg/hr, and the rate of the elimination reaction is `CL / V * Central`, also with units of mg/hr, so the model is created without error.

Units only describe the model. Simulations use the numbers they are given, which are taken to be in the declared units (here mg, hr, L and L/hr), and no conversion is made.
```@example unit1
using OrdinaryDiffEq
u0 = [:Depot => 100.0, :Central => 0.0]
ps = [:ka => 1.0, :CL => 5.0, :V => 25.0]
oprob = ODEProblem(pk_model, u0, 24.0, ps)
sol = solve(oprob)
sol(2.0; idxs = :Central)
```

## [Finding unit errors](@id unit_validation_errors)
A common mistake is to use the clearance itself as the elimination rate constant. Here, `CL, Central --> 0` gives a rate of `CL * Central`, with units of mg L/hr instead of mg/hr. With `@unit_checks true` this throws a `UnitValidationError` that names the reaction and both units.
```@example unit1
try
    @reaction_network begin
        @unit_checks true
        @ivs t [unit = us"hr"]
        @species Depot(t) [unit = us"mg"] Central(t) [unit = us"mg"]
        @parameters ka [unit = us"hr^(-1)"] CL [unit = us"L/hr"] V [unit = us"L"]
        ka, Depot --> Central
        CL, Central --> 0
    end
catch e
    showerror(stdout, e)
end
```

Unit checks are off by default, and a model can also be checked after it is created. `Catalyst.validate_units` returns `true` or `false` and gives a warning for each problem found, while `Catalyst.assert_valid_units` throws a `UnitValidationError` instead.
```@example unit1
pk_wrong = @reaction_network begin
    @ivs t [unit = us"hr"]
    @species Depot(t) [unit = us"mg"] Central(t) [unit = us"mg"]
    @parameters ka [unit = us"hr^(-1)"] CL [unit = us"L/hr"] V [unit = us"L"]
    ka, Depot --> Central
    CL, Central --> 0
end
Catalyst.validate_units(pk_wrong)
```

`Catalyst.unit_validation_report` returns the problems as data, which is useful when checking models in code. Each issue has a `kind`, the `context` where it was found, and the expected and found units.
```@example unit1
report = Catalyst.unit_validation_report(pk_wrong)
issue = only(report.issues)
(issue.kind, issue.context, issue.lhs_unit, issue.rhs_unit)
```

## [All species need the same units](@id unit_validation_species)
Catalyst requires every species to have the same units. A model can therefore not mix amounts and concentrations, for example by giving the depot in mg and the central compartment in mg/L. Here both the species units and the elimination rate are reported.
```@example unit1
pk_mixed = @reaction_network begin
    @ivs t [unit = us"hr"]
    @species Depot(t) [unit = us"mg"] C(t) [unit = us"mg/L"]
    @parameters ka [unit = us"hr^(-1)"] ke [unit = us"hr^(-1)"]
    ka, Depot --> C
    ke, C --> 0
end
Catalyst.validate_units(pk_mixed)
```
Such models should be written with all species as amounts (as in the model above, where a concentration can be computed as `Central / V`) or all species as concentrations.

## [Higher-order reactions](@id unit_validation_higher_order)
For reactions with several substrates, the rate constant needs units that cancel the extra species units. For a drug `D` binding a receptor `R` with concentrations in μM and time in seconds, the binding rate constant `kon` has units of 1/(μM s), while the unbinding rate constant `koff` has units of 1/s.
```@example unit1
binding_model = @reaction_network begin
    @unit_checks true
    @ivs t [unit = us"s"]
    @species D(t) [unit = us"μM"] R(t) [unit = us"μM"] DR(t) [unit = us"μM"]
    @parameters kon [unit = us"μM^(-1)*s^(-1)"] koff [unit = us"s^(-1)"]
    (kon, koff), D + R <--> DR
end
```
Giving `kon` units of 1/s would make the binding rate `kon * D * R` have units of μM²/s, and this model would be rejected.
