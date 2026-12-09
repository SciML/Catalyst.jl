#! format: off

### Prepares Tests ###

# Fetch packages.
using Catalyst, ModelingToolkitBase, OrdinaryDiffEq, Statistics, StochasticDiffEq, Plots, Test
using Catalyst: symmap_to_varmap
using SciMLBase
using Symbolics: unwrap

# Sets stable rng number.
using StableRNGs
rng = StableRNG(12345)
seed = rand(rng, 1:100)

# Sets the default `t` to use.
t = default_t()
D = default_time_deriv()

# Fetch test functions.
include("../test_functions.jl")

### Tests `@parameters`, `@species`, and `@variables` Options ###

# Test creating networks with/without options.
let
    @reaction_network begin (k1, k2), A <--> B end
    @reaction_network begin
        @parameters k1 k2
        (k1, k2), A <--> B
    end
    @reaction_network begin
        @parameters k1 k2
        @species A(t) B(t)
        (k1, k2), A <--> B
    end
    @reaction_network begin
        @species A(t) B(t)
        (k1, k2), A <--> B
    end

    @reaction_network begin
        @parameters begin
            k1
            k2
        end
        (k1, k2), A <--> B
    end
    @reaction_network begin
        @species begin
            A(t)
            B(t)
        end
        (k1, k2), A <--> B
    end
    @reaction_network begin
        @parameters begin
            k1
            k2
        end
        @species begin
            A(t)
            B(t)
        end
        (k1, k2), A <--> B
    end

    n1 = @reaction_network rnname begin (k1, k2), A <--> B end
    n2 = @reaction_network rnname begin
        @parameters k1 k2
        (k1, k2), A <--> B
    end
    n3 = @reaction_network rnname begin
        @species A(t) B(t)
        (k1, k2), A <--> B
    end
    n4 = @reaction_network rnname begin
        @parameters k1 k2
        @species A(t) B(t)
        (k1, k2), A <--> B
    end
    n5 = @reaction_network rnname begin
        (k1, k2), A <--> B
        @parameters k1 k2
    end
    n6 = @reaction_network rnname begin
        (k1, k2), A <--> B
        @species A(t) B(t)
    end
    n7 = @reaction_network rnname begin
        (k1, k2), A <--> B
        @parameters k1 k2
        @species A(t) B(t)
    end
    n8 = @reaction_network rnname begin
        @parameters begin
            k1
            k2
        end
        (k1, k2), A <--> B
    end
    n9 = @reaction_network rnname begin
        @species begin
            A(t)
            B(t)
        end
        (k1, k2), A <--> B
    end
    n10 = @reaction_network rnname begin
        @parameters begin
            k1
            k2
        end
        @species begin
            A(t)
            B(t)
        end
        (k1, k2), A <--> B
    end
    @test all(rn -> Catalyst.isequivalent(n1, rn), (n2, n3, n4, n5, n6, n7, n8, n9, n10))
end

# Tests that when either @species or @parameters is given, the other is inferred properly.
let
    rn1 = @reaction_network begin
        k*X, A + B --> 0
    end
    @test issetequal(species(rn1), @species A(t) B(t))
    @test issetequal(parameters(rn1), @parameters k X)

    rn2 = @reaction_network begin
        @species A(t) B(t) X(t)
        k*X, A + B --> 0
    end
    @test issetequal(species(rn2), @species A(t) B(t) X(t))
    @test issetequal(parameters(rn2), @parameters k)

    rn3 = @reaction_network begin
        @parameters k
        k*X, A + B --> 0
    end
    @test issetequal(species(rn3), @species A(t) B(t))
    @test issetequal(parameters(rn3), @parameters k X)

    rn4 = @reaction_network begin
        @species A(t) B(t) X(t)
        @parameters k
        k*X, A + B --> 0
    end
    @test issetequal(species(rn4), @species A(t) B(t) X(t))
    @test issetequal(parameters(rn4), @parameters k)

    rn5 = @reaction_network begin
        @parameters k B [isconstantspecies=true]
        k*X, A + B --> 0
    end
    @test issetequal(species(rn5), @species A(t))
    @test issetequal(parameters(rn5), @parameters k B X)
end

# Tests that parameters declared in an `@parameters begin ... end` block can be combined with
# parameters that are only inferred from the reactions, keeping the declared values as the
# system's initial conditions (https://github.com/SciML/Catalyst.jl/issues/1331).
let
    rn1 = @reaction_network begin
        @parameters begin
            long_name = 25.0
            b = 0
            c = 0
        end
        a, A --> B
        b, B --> A
    end
    rn2 = @reaction_network begin
        @parameters begin
            a = 25.0
            b = 0
            c = 0
        end
        long_name, A --> B
        b, B --> A
    end
    rn3 = @reaction_network begin
        @parameters begin
            long_name
            b
            c
        end
        a, A --> B
        b, B --> A
    end
    for rn in (rn1, rn2, rn3)
        @test issetequal(parameters(rn), @parameters a b c long_name)
    end
    ics1 = ModelingToolkitBase.initial_conditions(rn1)
    @test Symbolics.value(ics1[unwrap(rn1.long_name)]) == 25.0
    @test !haskey(ics1, unwrap(rn1.a))
    ics2 = ModelingToolkitBase.initial_conditions(rn2)
    @test Symbolics.value(ics2[unwrap(rn2.a)]) == 25.0
    @test !haskey(ics2, unwrap(rn2.long_name))
    ics3 = ModelingToolkitBase.initial_conditions(rn3)
    @test !any(p -> haskey(ics3, p), parameters(rn3))
end

# Test inferring with stoichiometry symbols and interpolation.
let
    @parameters k::Int64 g::Int64 h::Int64 gg X y [isconstantspecies = true]
    t = Catalyst.DEFAULT_IV
    @species A(t) B(t) BB(t) C(t)

    rni = @reaction_network inferred begin
        $k*X, $y + g*A + h*($gg)*B + $BB * C --> k*C
    end
    @test issetequal(species(rni), [A, B, BB, C])
    @test issetequal(parameters(rni), [k, g, h, gg, X, y])

    rnii = @reaction_network inferred begin
        @species BB(t)
        @parameters y [isconstantspecies = true]
        k*X, y + g*A + h*($gg)*B + BB * C --> k*C
    end
    @test Catalyst.isequivalent(rnii, rni)
end

# Tests that when some species or parameters are left out, the others are set properly.
let
    rn6 = @reaction_network begin
        @species A(t)
        k*X, A + B --> 0
    end
    @test issetequal(species(rn6), @species A(t) B(t))
    @test issetequal(parameters(rn6), @parameters k X)

    rn7 = @reaction_network begin
        @species A(t) X(t)
        k*X, A + B --> 0
    end
    @test issetequal(species(rn7), @species A(t) X(t) B(t))
    @test issetequal(parameters(rn7), @parameters k)

    rn7 = @reaction_network begin
        @parameters B [isconstantspecies=true]
        k*X, A + B --> 0
    end
    @test issetequal(species(rn7), @species A(t))
    @test issetequal(parameters(rn7), @parameters B k X)

    rn8 = @reaction_network begin
        @parameters B [isconstantspecies=true] k
        k*X, A + B --> 0
    end
    @test issetequal(species(rn8), @species A(t))
    @test issetequal(parameters(rn8), @parameters B k X)

    rn9 = @reaction_network begin
        @parameters k1 X1
        @species A1(t) B1(t)
        k1*X1, A1 + B1 --> 0
        k2*X2, A2 + B2 --> 0
    end
    @test issetequal(species(rn9), @species A1(t) B1(t) A2(t) B2(t))
    @test issetequal(parameters(rn9), @parameters k1 X1 k2 X2)

    rn10 = @reaction_network begin
        @parameters k1 X2 B2 [isconstantspecies=true]
        @species A1(t) X1(t)
        k1*X1, A1 + B1 --> 0
        k2*X2, A2 + B2 --> 0
    end
    @test issetequal(species(rn10), @species A1(t) X1(t) B1(t) A2(t))
    @test issetequal(parameters(rn10), @parameters k1 X2 B2 k2)

    rn11 = @reaction_network begin
        @parameters k1 k2
        @species X1(t)
        k1*X1, A1 + B1 --> 0
        k2*X2, A2 + B2 --> 0
    end
    @test issetequal(species(rn11), @species X1(t) A1(t) A2(t) B1(t) B2(t))
    @test issetequal(parameters(rn11), @parameters k1 k2 X2)
end

# Checks that some created networks are identical.
let
    rn12 = @reaction_network rnname begin (k1, k2), A <--> B end
    rn13 = @reaction_network rnname begin
        @parameters k1 k2
        (k1, k2), A <--> B
    end
    rn14 = @reaction_network rnname begin
        @species A(t) B(t)
        (k1, k2), A <--> B
    end
    rn15 = @reaction_network rnname begin
        @parameters k1 k2
        @species A(t) B(t)
        (k1, k2), A <--> B
    end
    @test all(rn -> Catalyst.isequivalent(rn12, rn), (rn13, rn14, rn15))
end

# Checks that the rights things are put in vectors.
let
    rn18 = @reaction_network rnname begin
        @parameters p d1 d2
        @species A(t) B(t)
        p, 0 --> A
        1, A --> B
        (d1, d2), (A, B) --> 0
    end
    rn19 = @reaction_network rnname begin
        p, 0 --> A
        1, A --> B
        (d1, d2), (A, B) --> 0
    end
    @test Catalyst.isequivalent(rn18, rn19)

    @parameters p d1 d2
    @species A(t) B(t)
    @test isequal(parameters(rn18)[1], p)
    @test isequal(parameters(rn18)[2], d1)
    @test isequal(parameters(rn18)[3], d2)
    @test isequal(species(rn18)[1], A)
    @test isequal(species(rn18)[2], B)

    rn20 = @reaction_network rnname begin
        @species X(t)
        @parameters S::Int64
        mm(X,v,K), 0 --> Y
        (k1,k2), 2Y <--> Y2
        d*Y, S*(Y2+Y) --> 0
    end
    rn21 = @reaction_network rnname begin
        @species X(t) Y(t) Y2(t)
        @parameters v K k1 k2 d S::Int64
        mm(X,v,K), 0 --> Y
        (k1,k2), 2Y <--> Y2
        d*Y, S*(Y2+Y) --> 0
    end
    rn22 = @reaction_network rnname begin
        @species X(t) Y2(t)
        @parameters d k1
        mm(X,v,K), 0 --> Y
        (k1,k2), 2Y <--> Y2
        d*Y, S*(Y2+Y) --> 0
    end
    @test all(rn -> Catalyst.isequivalent(rn20, rn), (rn21, rn22))
    @parameters v K k1 k2 d S::Int64
    @species X(t) Y(t) Y2(t)
    @test issetequal(parameters(rn22),[v K k1 k2 d S])
    @test issetequal(species(rn22), [X Y Y2])
end

# Tests that initial values in declarations work.
let
    rn26 = @reaction_network rnname begin
        @parameters p=1.0 d1 d2=5
        @species A(t) B(t)=4
        p, 0 --> A
        1, A --> B
        (d1, d2), (A, B) --> 0
    end

    rn27 = @network_component rnname begin
    @parameters p1=1.0 p2=2.0 k1=4.0 k2=5.0 v=8.0 K=9.0 n=3 d=10.0
    @species X(t)=4.0 Y(t)=3.0 X2Y(t)=2.0 Z(t)=1.0
        (p1,p2), 0 --> (X,Y)
        k1, 2X + Y --> X2Y
        k2, 2X + Y --> X2Y
        hill(X2Y,v,K,n), 0 --> Z
        d, (X,Y,X2Y,Z) --> 0
    end
    u0_27 = []
    p_27 = []

    rn28 = @network_component rnname begin
    @parameters p1=1.0 p2 k1=4.0 k2 v=8.0 K n=3 d
    @species X(t)=4.0 Y(t) X2Y(t) Z(t)=1.0
        (p1,p2), 0 --> (X,Y)
        k1, 2X + Y --> X2Y
        k2, 2X + Y --> X2Y
        hill(X2Y,v,K,n), 0 --> Z
        d, (X,Y,X2Y,Z) --> 0
    end
    u0_28 = symmap_to_varmap(rn28, [:p2=>2.0, :k2=>5.0, :K=>9.0, :d=>10.0])
    p_28 = symmap_to_varmap(rn28, [:Y=>3.0, :X2Y=>2.0])
    defs28 = Dict(Iterators.flatten((u0_28, p_28)))

    rn29 = @reaction_network rnname begin
    @parameters p1 p2 k1 k2 v K n d
    @species X(t) Y(t) X2Y(t) Z(t)
        (p1,p2), 0 --> (X,Y)
        k1, 2X + Y --> X2Y
        k2, 2X + Y --> X2Y
        hill(X2Y,v,K,n), 0 --> Z
        d, (X,Y,X2Y,Z) --> 0
    end
    u0_29 = symmap_to_varmap(rn29, [:p1=>1.0, :p2=>2.0, :k1=>4.0, :k2=>5.0, :v=>8.0, :K=>9.0, :n=>3, :d=>10.0])
    p_29 = symmap_to_varmap(rn29, [:X=>4.0, :Y=>3.0, :X2Y=>2.0, :Z=>1.0])
    defs29 = Dict(Iterators.flatten((u0_29, p_29)))

    # Checks that the correct default initial conditions are stored. Added a conversion function
    # to account for MTK having changed the type of `initial_conditions(sys)`.
    function switch_dict_typrs(d)
        d_new = Dict{Symbolics.SymbolicT, Symbolics.SymbolicT}()
        foreach(k -> d_new[ModelingToolkitBase.unwrap(k)] = d[k], keys(d))
        return d_new
    end
    @test isequal(ModelingToolkitBase.initial_conditions(rn27), switch_dict_typrs(defs29)) # `initial_conditions` (old default) now stores things in a new funny type.
    @test isequal(merge(ModelingToolkitBase.initial_conditions(rn28), switch_dict_typrs(defs28)), ModelingToolkitBase.initial_conditions(rn27)) # `initial_conditions` (old default) now stores things in a new funny type.
end

# Tests that parameter type designation works.
let
    # Creates a model.
    rn = @reaction_network begin
        @parameters begin
            k1
            l1
            k2::Float64 = 2.0
            l2::Float64
            k3::Int64 = 2, [description="A parameter"]
            l3::Int64
            k4::Float32, [description="Another parameter"]
            l4::Float32
            k5::Rational{Int64}
            l5::Rational{Int64}
        end
        (k1,l1), X1 <--> Y1
        (k2,l2), X2 <--> Y2
        (k3,l3), X3 <--> Y3
        (k4,l4), X4 <--> Y4
        (k5,l5), X5 <--> Y5
    end

    # Checks parameter types.
    @test SymbolicUtils.symtype(rn.k1) == Real
    @test SymbolicUtils.symtype(rn.l1) == Real
    @test SymbolicUtils.symtype(rn.k2) == Float64
    @test SymbolicUtils.symtype(rn.l2) == Float64
    @test SymbolicUtils.symtype(rn.k3) == Int64
    @test SymbolicUtils.symtype(rn.l3) == Int64
    @test SymbolicUtils.symtype(rn.k4) == Float32
    @test SymbolicUtils.symtype(rn.l4) == Float32
    @test SymbolicUtils.symtype(rn.k5) == Rational{Int64}
    @test SymbolicUtils.symtype(rn.l5) == Rational{Int64}

    # Checks that other parameter properties are assigned properly.
    @test !ModelingToolkitBase.hasdefault(unwrap(rn.k1))
    @test ModelingToolkitBase.getdefault(unwrap(rn.k2)) == 2.0
    @test ModelingToolkitBase.getdefault(unwrap(rn.k3)) == 2
    @test ModelingToolkitBase.getdescription(unwrap(rn.k3)) == "A parameter"
    @test ModelingToolkitBase.getdescription(unwrap(rn.k4)) == "Another parameter"
    @test !ModelingToolkitBase.hasdescription(unwrap(rn.k5))
end

# Test @variables in DSL.
let
    rn = @reaction_network tester begin
        @parameters k1
        @variables V1(t) V2(t) V3(t)
        @species B1(t) B2(t)
        (k1*k2 + V3), V1*A + 2*B1 --> V2*C + B2
    end

    @parameters k1 k2
    @variables V1(t) V2(t) V3(t)
    @species A(t) B1(t) B2(t) C(t)
    rx = Reaction(k1*k2 + V3, [A, B1], [C, B2], [V1, 2], [V2, 1])
    @named tester = ReactionSystem([rx], t)
    @test Catalyst.isequivalent(complete(tester), rn)

    sts = (A, B1, B2, C, V1, V2, V3)
    spcs = (A, B1, B2, C)
    @test issetequal(unknowns(rn), sts)
    @test issetequal(species(rn), spcs)
end

# Tests error when disallowed name is used for variable.
let
    @test_throws Exception @eval @reaction_network begin
        @variables π(t)
    end
    @test_throws Exception @eval @reaction_network begin
        @variables Γ(t)
    end
    @test_throws Exception @eval @reaction_network begin
        @variables ∅(t)
    end
    @test_throws Exception @eval @reaction_network begin
        @ivs s
        @variables t(s)
    end
end

# Tests that explicitly declaring a single symbol as several things does not work.
# Several of these are broken, but note sure how to test broken-ness on `@test_throws false Exception @eval`.
let
    # Species + parameter.
    @test_throws Exception @eval @reaction_network begin
        @species X(t)
        @parameters X
    end

    # Species + variable.
    @test_throws Exception @eval @reaction_network begin
        @species X(t)
        @variables X(t)
    end

    # Variable + parameter.
    @test_throws Exception @eval @reaction_network begin
        @variables X(t)
        @parameters X
    end

    # Species + differential.
    @test_throws Exception @eval @reaction_network begin
        @species X(t)
        @differentials X = Differential(t)
    end

    # Parameter + differential.
    @test_throws Exception @eval @reaction_network begin
        @parameters X
        @differentials X = Differential(t)
    end

    # Variable + differential.
    @test_throws Exception @eval @reaction_network begin
        @variables X(t)
        @differentials X = Differential(t)
    end

    # Parameter + observable (species/variable + observable is OK, as this e.g. provide additional observables information).
    @test_throws Exception @eval @reaction_network begin
        @species Y(t)
        @parameters X
        @observables X ~ Y
    end

    # Species + compound.
    @test_throws Exception @eval @reaction_network begin
        @species X(t) O(t)
        @compounds begin X(t) ~ 2O end
    end

    # Parameter + compound.
   @test_throws Exception @eval @reaction_network begin
        @species O(t)
        @parameters X
        @compounds begin X(t) ~ 2O end
    end

    # Variable + compound.
    @test_throws Exception @eval @reaction_network begin
        @species O(t)
        @variables X(t)
        @compounds begin X(t) ~ 2O end
    end
end

### Test Independent Variable Designations ###

# @torkel this test is currently broken due to suspected MTK bug - see comment below.
# Test ivs in DSL.
# Note: Currently broken due to MTK v11 bug in collect_vars! (ModelingToolkitBase/src/utils.jl:837-858)
# which incorrectly converts variables like C(x) to C(s) when x is a spatial iv, causing duplicate names.
let
    @test_broken (rn = @reaction_network ivstest begin
        @ivs s x
        @parameters k2
        @variables D(x) E(s) F(s,x)
        @species A(s,x) B(s) C(x)
        k*k2*D, E*A +B --> F*C + C2
    end) isa ReactionSystem

    # Commented out until MTK bug is fixed - these tests depend on rn being created above.
    # @parameters k k2
    # @parameters s x
    # @variables D(x) E(s) F(s,x)
    # @species A(s,x) B(s) C(x) C2(s,x)
    # rx = Reaction(k*k2*D, [A, B], [C, C2], [E, 1], [F, 1])
    # @named ivstest = ReactionSystem([rx], s; spatial_ivs = [x])

    # @test Catalyst.isequivalent(complete(ivstest), rn)
    # @test issetequal(unknowns(rn), [D, E, F, A, B, C, C2])
    # @test issetequal(species(rn), [A, B, C, C2])
    # @test isequal(ModelingToolkitBase.get_iv(rn), s)
    # @test issetequal(Catalyst.get_sivs(rn), [x])
end

### Test Symbolic Variable Inference ###

# Basic checks that that symbolic variables not explicitly declared are correctly inferred.
let
    # Case 1 (a reaction only).
    rn1 = @reaction_network begin
        (p1/(S1+p2) + S2), S1 --> S2
    end
    @test issetequal(species(rn1), [rn1.S1, rn1.S2])
    @test issetequal(parameters(rn1), [rn1.p1, rn1.p2])

    # Case 2 (reactions and equations).
    rn2 = @reaction_network begin
        @equations V1 + log(V2 + S1) ~ V2^2
        (p1/V1 + S1 + log(S2 + V2 + p2)), S1 --> S2
    end
    @test issetequal(species(rn2), [rn2.S1, rn2.S2])
    @test issetequal(nonspecies(rn2), [rn2.V1, rn2.V2])
    @test issetequal(parameters(rn2), [rn2.p1, rn2.p2])

    # Case 3 (reaction and equations with a differential).
    rn3 = @reaction_network begin
        @equations begin
            D(V1) ~ S1 + V1
            V2 + S2 ~ V1^2 + V2^2
        end
        (p1/V1 + S1 + log(S2 + V2 + p2)), S1 --> S2
    end
    @test issetequal(species(rn3), [rn3.S1, rn3.S2])
    @test issetequal(nonspecies(rn3), [rn3.V1, rn3.V2])
    @test issetequal(parameters(rn3), [rn3.p1, rn3.p2])

    # Case 4 (reactions and equations with a pre-declared parameter).
    rn4 = @reaction_network begin
        @parameters p1
        @equations V1 + sin(p1 + S1) ~ S2*V2
        (p1+p2+V1+V2+S1+S2), S1 --> S2
    end
    @test issetequal(species(rn4), [rn2.S1, rn2.S2])
    @test issetequal(nonspecies(rn4), [rn2.V1, rn2.V2])
    @test issetequal(parameters(rn4), [rn2.p1, rn2.p2])

    # Case 5 (algebraic equation containing D, which is pre-declared as a species).
    rn5 = @reaction_network begin
        @species D(t)
        @equations D * (S1 + V1 + V2) ~ S2
        (p1 + p2*(D + V1 + V2 + S2 + S2)), S1 --> S2 + D
    end
    @test issetequal(species(rn5), [rn5.S1, rn5.S2, rn5.D])
    @test issetequal(nonspecies(rn5), [rn5.V1, rn5.V2])
    @test issetequal(parameters(rn5), [rn5.p1, rn5.p2])

    # Case 6 (algebraic equation containing D, which is pre-declared as a parameter).
    rn6 = @reaction_network begin
        @parameters D
        @equations D * (S1 + V1 + V2) ~ S2
        (p1 + p2*(D + V1 + V2 + S2 + S2)), S1 --> S2
    end
    @test issetequal(species(rn6), [rn6.S1, rn6.S2])
    @test issetequal(nonspecies(rn6), [rn6.V1, rn6.V2])
    @test issetequal(parameters(rn6), [rn6.p1, rn6.p2, rn6.D])

    # Case 7 (algebraic equation containing D, which is pre-declared as a variable).
    rn7 = @reaction_network begin
        @variables D(t)
        @equations D * (S1 + V1 + V2) ~ S2
        (p1 + p2*(D + V1 + V2 + S2 + S2)), S1 --> S2
    end
    @test issetequal(species(rn7), [rn7.S1, rn7.S2])
    @test issetequal(nonspecies(rn7), [rn7.V1, rn7.V2, rn7.D])
    @test issetequal(parameters(rn7), [rn7.p1, rn7.p2])

    # Case 8 (reactions, equations, and a custom differential).
    rn8 = @reaction_network begin
        @differentials Δ = Differential(t)
        @equations Δ(V1) + Δ(V2) + log(V2 + S1) ~  S2
        (p1/V1 + S1 + log(S2 + V2 + p2)), S1 --> S2
    end
    @test issetequal(species(rn8), [rn8.S1, rn8.S2])
    @test issetequal(nonspecies(rn8), [rn8.V1, rn8.V2])
    @test issetequal(parameters(rn8), [rn8.p1, rn8.p2])
end

# Checks that various cases where symbolic variables cannot (or shouldn't) be inferred generate errors.
let
    # Species/variables/parameter named after default differential used as function call.
    # In the future, species/variables should be usable this way (designating a time delay).
    @test_throws Exception @eval @reaction_network begin
        @equations D(V) ~ 1 - V
        d, D --> 0
    end
    @test_throws Exception @eval @reaction_network begin
        @variables D(t)
        @equations D(V) ~ 1 - V
        d, X --> 0
    end
    @test_throws Exception @eval @reaction_network begin
        @parameters D
        @equations D(V) ~ 1 - V
        d, X --> 0
    end

    # Symbol only occurring in events.
    @test_throws Exception @eval @reaction_network begin
        @discrete_event (X > 1.0) => [V => V/2]
        d, X --> 0
    end
    @test_throws Exception @eval @reaction_network begin
        @continuous_event [X > 1.0] => [V => V/2]
        d, X --> 0
    end
end

### Observables ###

# Test basic functionality.
# Tests various types of indexing.
let
    rn = @reaction_network begin
        @observables begin
            X ~ Xi + Xa
            Y ~ Y1 + Y2
        end
        (p,d), 0 <--> Xi
        (k1,k2), Xi <--> Xa
        (k3,k4), Y1 <--> Y2
    end
    @unpack X, Xi, Xa, Y, Y1, Y2, p, d, k1, k2, k3, k4 = rn

    # Test that ReactionSystem have the correct properties.
    @test length(species(rn)) == 4
    @test length(unknowns(rn)) == 4
    @test length(observed(rn)) == 2
    @test length(equations(rn)) == 6

    @test isequal(observed(rn)[1], X ~ Xi + Xa)
    @test isequal(observed(rn)[2], Y ~ Y1 + Y2)

    # Tests correct indexing of solution.
    u0 = [Xi => 0.0, Xa => 0.0, Y1 => 1.0, Y2 => 2.0]
    ps = [p => 1.0, d => 0.2, k1 => 1.5, k2 => 1.5, k3 => 5.0, k4 => 5.0]

    oprob = ODEProblem(rn, u0, (0.0, 1000.0), ps)
    sol = solve(oprob, Tsit5())
    @test sol[X][end] ≈ 10.0
    @test sol[Y][end] ≈ 3.0
    @test sol[rn.X][end] ≈ 10.0
    @test sol[rn.Y][end] ≈ 3.0
    @test sol[:X][end] ≈ 10.0
    @test sol[:Y][end] ≈ 3.0

    # Tests that observables can be used for plot indexing.
    plot(sol; idxs=X).series_list[1].plotattributes[:y][end] ≈ 10.0
    @test plot(sol; idxs=rn.X).series_list[1].plotattributes[:y][end] ≈ 10.0
    @test plot(sol; idxs=:X).series_list[1].plotattributes[:y][end] ≈ 10.0
    @test plot(sol; idxs=[X, Y]).series_list[2].plotattributes[:y][end] ≈ 3.0
    @test plot(sol; idxs=[rn.X, rn.Y]).series_list[2].plotattributes[:y][end] ≈ 3.0
    @test plot(sol; idxs=[:X, :Y]).series_list[2].plotattributes[:y][end] ≈ 3.0
end

# Compares programmatic and DSL system with observables.
let
    # Model declarations.
    rn_dsl = @reaction_network begin
        @observables begin
            X ~ x + 2x2y
            Y ~ y + x2y
        end
        k, 0 --> (x, y)
        (kB, kD), 2x + y <--> x2y
        d, (x,y,x2y) --> 0
    end

    @variables X(t) Y(t)
    @species x(t), y(t), x2y(t)
    @parameters k kB kD d
    r1 = Reaction(k, nothing, [x], nothing, [1])
    r2 = Reaction(k, nothing, [y], nothing, [1])
    r3 = Reaction(kB, [x, y], [x2y], [2, 1], [1])
    r4 = Reaction(kD, [x2y], [x, y], [1], [2, 1])
    r5 = Reaction(d, [x], nothing, [1], nothing)
    r6 = Reaction(d, [y], nothing, [1], nothing)
    r7 = Reaction(d, [x2y], nothing, [1], nothing)
    obs_eqs = [X ~ x + 2x2y, Y ~ y + x2y]
    @named rn_prog = ReactionSystem([r1, r2, r3, r4, r5, r6, r7], t, [x, y, x2y], [k, kB, kD, d]; observed = obs_eqs)
    rn_prog = complete(rn_prog)

    # Make simulations.
    u0 = [x => 1.0, y => 0.5, x2y => 0.0]
    tspan = (0.0, 15.0)
    ps = [k => 1.0, kD => 0.1, kB => 0.5, d => 5.0]
    oprob_dsl = ODEProblem(rn_dsl, u0, tspan, ps)
    oprob_prog = ODEProblem(rn_prog, u0, tspan, ps)

    sol_dsl = solve(oprob_dsl, Tsit5(); saveat=0.1)
    sol_prog = solve(oprob_prog, Tsit5(); saveat=0.1)

    # Tests observables equal in both cases.
    @test oprob_dsl[:X] == oprob_prog[:X]
    @test oprob_dsl[:Y] == oprob_prog[:Y]
    @test sol_dsl[:X] == sol_prog[:X]
    @test sol_dsl[:Y] == sol_prog[:Y]
end

# Tests for complicated observable formula.
# Tests using a single observable (without begin/end statement).
# Tests using observable component not part of reaction.
# Tests using parameters in observables formula.
let
    rn = @reaction_network begin
        @parameters op_1 op_2
        @species X4(t)
        @observables X ~ X1^2 + op_1*(X2 + 2X3) + X1*X4/op_2 + p
        (p,d), 0 <--> X1
        (k1,k2), X1 <--> X2
        (k3,k4), X2 <--> X3
    end

    u0 = Dict([:X1 => 1.0, :X2 => 2.0, :X3 => 3.0, :X4 => 4.0])
    ps = Dict([:p => 1.0, :d => 0.2, :k1 => 1.5, :k2 => 1.5, :k3 => 5.0, :k4 => 5.0, :op_1 => 1.5, :op_2 => 1.5])

    oprob = ODEProblem(rn, u0, (0.0, 1000.0), ps)
    sol = solve(oprob, Tsit5())

    @test sol[:X][1] ≈ u0[:X1]^2 + ps[:op_1]*(u0[:X2] + 2*u0[:X3]) + u0[:X1]*u0[:X4]/ps[:op_2] + ps[:p]
end

# Tests that parameters appearing only in observable RHS are discovered via programmatic API.
# This is a regression test for the fix where such parameters were not being discovered.
let
    @parameters k k_obs k_ratio eps_val
    @species A(t) B(t) C(t)
    @variables X(t) Total(t) Ratio(t)

    rxs = [Reaction(k, [A, B], [C])]
    observed = [
        X ~ A + k_obs * B,
        Total ~ A + B + C,
        Ratio ~ k_ratio * A / (B + eps_val)
    ]

    @named rs = ReactionSystem(rxs, t; observed)
    rs = complete(rs)

    # k_obs, k_ratio, eps_val should be discovered from observable RHS
    @test issetequal(parameters(rs), [k, k_obs, k_ratio, eps_val])
    # Observable LHS should NOT be in unknowns
    @test !any(isequal(X), unknowns(rs))
    @test !any(isequal(Total), unknowns(rs))
    @test !any(isequal(Ratio), unknowns(rs))
    # Observable LHS SHOULD be in var_to_name (for symbolic indexing)
    @test haskey(Catalyst.get_var_to_name(rs), :X)
    @test haskey(Catalyst.get_var_to_name(rs), :Total)
    @test haskey(Catalyst.get_var_to_name(rs), :Ratio)
end

# Checks that models created w/o specifying `@variables` for observables are identical.
# Compares both to model with explicit declaration, and programmatically created model.
let
    # With default ivs.
    rn1 = @reaction_network rn begin
        @variables X(t) X1(t) X2(t)
        @observables X ~ X1 + X2
    end
    rn2 = @reaction_network rn begin
        @variables X1(t) X2(t)
        @observables X ~ X1 + X2
    end
    @variables X(t) X1(t) X2(t)
    rn3 = complete(ReactionSystem([], t, [X1, X2], []; name = :rn, observed = [X ~ X1 + X2]))
    @test Catalyst.isequivalent(rn1, rn2)
    @test Catalyst.isequivalent(rn1, rn3)
    @test isequal(rn1.X, rn2.X)
    @test isequal(rn1.X, rn3.X)

    # With non-default ivs.
    rn4 = @reaction_network rn begin
        @ivs τ x
        @variables X(τ,x) X1(τ,x) X2(τ,x)
        @observables X ~ X1 + X2
    end
    rn5 = @reaction_network rn begin
        @ivs τ x
        @variables X1(τ,x) X2(τ,x)
        @observables X ~ X1 + X2
    end
    @parameters τ x
    @variables X(τ,x) X1(τ,x) X2(τ,x)
    rn6 = complete(ReactionSystem([], τ, [X1, X2], []; name = :rn, observed = [X ~ X1 + X2], spatial_ivs = [x]))
    @test Catalyst.isequivalent(rn4, rn5)
    @test Catalyst.isequivalent(rn4, rn6)
    @test isequal(rn4.X, rn5.X)
    @test isequal(rn4.X, rn6.X)
end

# Checks that ivs are correctly found.
let
    rn = @reaction_network begin
        @ivs t x y
        @species V1(t) V2(t,x) V3(t, y) W1(t) W2(t, y)
        @observables begin
            V ~ V1 + 2V2 + 3V3
            W ~ W1 + W2
        end
    end
    V,W = getfield.(observed(rn), :lhs)
    @test isequal(Symbolics.sorted_arguments(ModelingToolkitBase.unwrap(V)), Any[Catalyst.get_iv(rn), Catalyst.get_sivs(rn)[1], Catalyst.get_sivs(rn)[2]])
    @test isequal(Symbolics.sorted_arguments(ModelingToolkitBase.unwrap(W)), Any[Catalyst.get_iv(rn), Catalyst.get_sivs(rn)[2]])
end

# Checks that metadata is written properly.
let
    rn = @reaction_network rn_observed begin
        @observables (X, [description="my_description"]) ~ X1 + X2
        k, 0 --> X1 + X2
    end
    @test ModelingToolkitBase.getdescription(observed(rn)[1].lhs) == "my_description"
end

# Declares observables implicitly/explicitly.
# Cannot test `isequal(rn1, rn2)` because the two sets of observables have some obscure Symbolics
# substructure that is different.
let
    # Basic case.
    rn1 = @reaction_network rn_observed begin
        @observables X ~ X1 + X2
        k, 0 --> X1 + X2
    end
    rn2 = @reaction_network rn_observed begin
        @variables X(t)
        @observables X ~ X1 + X2
        k, 0 --> X1 + X2
    end
    @test isequal(observed(rn1)[1].rhs, observed(rn2)[1].rhs)
    @test isequal(observed(rn1)[1].lhs.metadata, observed(rn2)[1].lhs.metadata)
    @test isequal(unknowns(rn1), unknowns(rn2))

    # Case with metadata.
    rn3 = @reaction_network rn_observed begin
        @observables (X,  [description="description"]) ~ X1 + X2
        k, 0 --> X1 + X2
    end
    rn4 = @reaction_network rn_observed begin
        @variables X(t) [description="description"]
        @observables X ~ X1 + X2
        k, 0 --> X1 + X2
    end
    @test isequal(observed(rn3)[1].rhs, observed(rn4)[1].rhs)
    @test isequal(observed(rn3)[1].lhs.metadata, observed(rn4)[1].lhs.metadata)
    @test isequal(unknowns(rn3), unknowns(rn4))
end

# Tests for interpolation into the observables option.
let
    # Interpolation into lhs.
    @species X [description="An observable"]
    rn1 = @reaction_network begin
        @observables $X ~ X1 + X2
        (k1, k2), X1 <--> X2
    end
    @test isequal(observed(rn1)[1].lhs, X)
    @test ModelingToolkitBase.getdescription(rn1.X) == "An observable"
    @test isspecies(rn1.X)
    @test length(unknowns(rn1)) == 2

    # Interpolation into rhs.
    @parameters n::Int64 [description="A parameter"]
    @species S(t)
    rn2 = @reaction_network begin
        @observables Stot ~ $S + $n*Sn
        (kB, kD), $n*S <--> Sn
    end
    @unpack Stot, Sn, kD, kB = rn2

    u0 = Dict([S => 5.0, Sn => 1.0])
    ps = Dict([n => 2, kB => 1.0, kD => 1.0])
    oprob = ODEProblem(rn2, u0, (0.0, 1.0), ps)

    @test issetequal(Symbolics.get_variables(observed(rn2)[1].rhs), [S, n, Sn])
    @test oprob[Stot] == u0[S] + ps[n]*u0[Sn]
    @test length(unknowns(rn2)) == 2
end

# Tests specific declaration of observables as species/variables.
let
    rn = @reaction_network begin
        @species X(t)
        @variables Y(t)
        @observables begin
            X ~ X + 2X2
            Y ~ Y1 + Y2
            Z ~ X + Y
        end
        (kB,kD), 2X <--> X2
        (k1,k2), Y1 <--> Y2
    end

    @test isspecies(rn.X)
    @test !isspecies(rn.Y)
    @test !isspecies(rn.Z)
end

# Tests various erroneous declarations throw errors.
let
    # Independent variable in @observables.
    @test_throws Exception @eval @reaction_network begin
        @observables X(t) ~ X1 + X2
        k, 0 --> X1 + X2
    end

    # System with observable in observable formula.
    @test_throws Exception @eval @reaction_network begin
        @observables begin
            X ~ X1 + X2
            X2 ~ 2X
        end
        (p,d), 0 <--> X1 + X2
    end

    # Multiple @observables options
    @test_throws Exception @eval @reaction_network begin
        @observables X ~ X1 + X2
        @observables Y ~ Y1 + Y2
        k, 0 --> X1 + X2
        k, 0 --> Y1 + Y2
    end
    @test_throws Exception @eval @reaction_network begin
        @observables begin
            X ~ X1 + X2
        end
        @observables begin
            X ~ 2(X1 + X2)
        end
        (p,d), 0 <--> X1 + X2
    end

    # Default value for compound.
    @test_throws Exception @eval @reaction_network begin
        @observables (X = 1.0) ~ X1 + X2
        k, 0 --> X1 + X2
    end

    # Forbidden symbols as observable names.
    @test_throws Exception @eval @reaction_network begin
        @observables t ~ t1 + t2
        k, 0 --> t1 + t2
    end
    @test_throws Exception @eval @reaction_network begin
        @observables im ~ i + m
        k, 0 --> i + m
    end

    # Non-trivial observables expression.
    @test_throws Exception @eval @reaction_network begin
        @observables X - X1 ~ X2
        k, 0 --> X1 + X2
    end

    # Occurrence of undeclared dependants.
    @test_throws Exception @eval @reaction_network begin
        @observables X ~ X1 + X2
        k, 0 --> X1
    end

    # Interpolation and explicit declaration of an observable.
    @variables X(t)
    @test_throws Exception @eval @reaction_network begin
        @variables X(t)
        @observables $X ~ X1 + X2
        (k1,k2), X1 <--> X2
    end

    # Observable metadata provided twice.
    @test_throws Exception @eval @reaction_network begin
        @species X2 [description="Twice the amount of X"]
        @observables (X2, [description="X times two."]) ~ 2X
        d, X --> 0
    end

end

### Brownians ###

# Checks identity with brownian model created using DSL and programmatically.
let
    # Creates models and check equivalence.
    rs_dsl = @reaction_network rs begin
        @parameters η
        @brownians B
        @equations begin
            D(V) ~ X - V + η*B
            D(W) ~ V - W
        end
        (p,d), 0 <--> X
    end
    @brownians B
    @parameters p d η
    @species X(t)
    @variables V(t) W(t)
    eqs = [
        Reaction(p, [], [X]),
        Reaction(d, [X], []),
        D(V) ~ X - V + η*B,
        D(W) ~ V - W
    ]
    rs_prog = complete(ReactionSystem(eqs, t; name = :rs))
    Catalyst.isequivalent(rs_dsl, rs_prog)

    # Checks that drift and diffusion terms are evaluated identically.
    u0 = rnd_u0(rs_dsl, rng)
    ps = rnd_ps(rs_dsl, rng)
    @test g_eval(rs_dsl, u0, ps, 0.0; mtkcompile = true) == g_eval(rs_prog, u0, ps, 0.0; mtkcompile = true)
end

# Compare CLE simulations generated via Catalyst and manual implementation of the SDE.
let
    # Declare the same CLE model using reactions and through SDEs (in the DSL, using brownian option).
    cle_catalyst = @reaction_network rs begin
        (k1,k2), X1 <--> X2
    end
    cle_manual = @reaction_network rs begin
        @parameters k1 k2
        @variables X1(t) X2(t)
        @brownians B_1 B_2
        @equations begin
            D(X1) ~ k2*X2 - k1*X1 - sqrt(abs(k1*X1))*B_1 + sqrt(abs(k2*X2))*B_2
            D(X2) ~ k1*X1 - k2*X2 + sqrt(abs(k1*X1))*B_1 - sqrt(abs(k2*X2))*B_2
        end    
    end

    # Checks that the models generates the same equations.
    ssys_catalyst = sde_model(cle_catalyst, use_legacy_noise = false)
    ssys_manual = sde_model(cle_manual)
    @test isequal(equations(ssys_catalyst), equations(ssys_manual))

    # Simulate the two CELs using identical conditions.
    u0 = [:X1 => 100.0, :X2 => 200.0]
    tend = 10000.0
    ps = [:k1 => 0.1, :k2 => 0.2]
    sprob_catalyst = SDEProblem(cle_catalyst, u0, tend, ps; mtkcompile = true)
    sprob_manual = SDEProblem(cle_manual, u0,  tend, ps; mtkcompile = true)
    @time ssol_catalyst = solve(sprob_catalyst, ImplicitEM())
    @time ssol_manual = solve(sprob_manual, ImplicitEM())

    # Checks that simulations have similar properties.
    @test mean(ssol_catalyst[:X1]) ≈ mean(ssol_manual[:X1]) atol = 1e-1 rtol = 1e-1
    @test mean(ssol_catalyst[:X2]) ≈ mean(ssol_manual[:X2]) atol = 1e-1 rtol = 1e-1
    @test std(ssol_catalyst[:X1]) ≈ std(ssol_manual[:X1]) atol = 1e-1 rtol = 1e-1
    @test std(ssol_catalyst[:X2]) ≈ std(ssol_manual[:X2]) atol = 1e-1 rtol = 1e-1
end

# Checks that Brownians are correctly added to the system (whether they are used in equations or not,
# or if the are interpolated.).
let
    # Declares models.
    rs1 = @reaction_network rs begin
        @brownians B1
        (p,d), 0 <--> X
    end
    rs2 = @reaction_network rs begin
        @brownians B1 B2
        @equations D(V) ~ 1 - V + B2
        (p,d), 0 <--> X
    end
    B2_var = only(@brownians B2)
    rs3 = @reaction_network rs begin
        @brownians B1
        @equations D(V) ~ 1 - V + $(B2_var)
        (p,d), 0 <--> X
    end

    # Performs tests checking that content is correct
    @test length(ModelingToolkitBase.get_brownians(rs1)) == 1
    @test length(ModelingToolkitBase.get_brownians(rs2)) == 2
    @test length(ModelingToolkitBase.get_brownians(rs3)) == 2
    @test !Catalyst.isequivalent(rs1, rs3)
    @test !Catalyst.isequivalent(rs1, rs3)
    @test Catalyst.isequivalent(rs2, rs3)
end

# Checks that SDEProblem auto-detects user brownians and routes through mtkcompile
# without requiring structural_simplify = true.
let
    # Model with @brownians + @equations.
    rn = @reaction_network begin
        @parameters η
        @brownians B
        @equations D(V) ~ X - V + η * B
        (p, d), 0 <--> X
    end
    u0 = [:X => 10.0, :V => 0.0]
    tspan = (0.0, 10.0)
    ps = [:p => 10.0, :d => 1.0, :η => 0.5]

    # SDEProblem should work without structural_simplify = true.
    sprob = SDEProblem(rn, u0, tspan, ps)
    @test sprob isa SDEProblem
    sol = solve(sprob, EM(); dt = 0.01)
    @test SciMLBase.successful_retcode(sol)

    # Model with @brownians + @equations + @continuous_events.
    rn2 = @reaction_network begin
        @parameters η Vₘ
        @brownians B
        @equations D(V) ~ X - V + η * B
        @continuous_events begin
            [V ~ Vₘ] => [V => V / 2]
        end
        (p, d), 0 <--> X
    end
    u0_2 = [:X => 10.0, :V => 0.0]
    ps_2 = [:p => 10.0, :d => 1.0, :η => 0.5, :Vₘ => 15.0]
    sprob2 = SDEProblem(rn2, u0_2, tspan, ps_2)
    @test sprob2 isa SDEProblem
    sol2 = solve(sprob2, EM(); dt = 0.01)
    @test SciMLBase.successful_retcode(sol2)
end

### Poissonians ###

# Checks equivalence of a poissonian model created using the DSL and programmatically.
let
    rs_dsl = @reaction_network rs begin
        @parameters λ k d
        @variables X(t)
        @poissonians dN(λ)
        @equations D(X) ~ dN
        (k, d), 0 <--> S
    end
    @parameters λ k d
    @species S(t)
    @variables X(t)
    @poissonians dN(λ)
    eqs = [
        Reaction(k, [], [S]),
        Reaction(d, [S], []),
        D(X) ~ dN
    ]
    rs_prog = complete(ReactionSystem(eqs, t; poissonians = [dN], name = :rs))
    @test Catalyst.isequivalent(rs_dsl, rs_prog)
end

# Checks that poissonians are correctly stored (single and multiple).
let
    rs1 = @reaction_network rs begin
        @parameters λ
        @poissonians dN(λ)
        @equations D(V) ~ dN
        (p, d), 0 <--> X
    end
    rs2 = @reaction_network rs begin
        @parameters λ₁ λ₂
        @poissonians begin
            dN₁(λ₁)
            dN₂(λ₂)
        end
        @equations begin
            D(V) ~ dN₁
            D(W) ~ dN₂
        end
        (p, d), 0 <--> X
    end

    @test length(ModelingToolkitBase.get_poissonians(rs1)) == 1
    @test length(ModelingToolkitBase.get_poissonians(rs2)) == 2
end

# Checks that poissonians with interpolated rate expressions work correctly.
let
    @parameters k
    @variables V(t)
    rate_expr = k * V
    rs_interp = @reaction_network rs begin
        @parameters k d
        @variables V(t)
        @poissonians dN($(rate_expr))
        @equations D(V) ~ dN - V
        (k, d), 0 <--> S
    end
    @parameters d
    @species S(t)
    @poissonians dN(k * V)
    eqs = [
        Reaction(k, [], [S]),
        Reaction(d, [S], []),
        D(V) ~ dN - V
    ]
    rs_prog = complete(ReactionSystem(eqs, t; poissonians = [dN], name = :rs))
    @test Catalyst.isequivalent(rs_interp, rs_prog)
end

# Checks that non-interpolated, non-trivial rate expressions are handled correctly.
let
    rs_multi = @reaction_network rs begin
        @parameters k1 k2 d
        @variables V(t)
        @poissonians begin
            dN₁(k1 * V)
            dN₂(k2 + V)
        end
        @equations D(V) ~ dN₁ - dN₂ - d*V
        d, 0 --> S
    end
    @parameters k1 k2 d
    @species S(t)
    @variables V(t)
    @poissonians dN₁(k1 * V) dN₂(k2 + V)
    eqs_multi = [
        Reaction(d, [], [S]),
        D(V) ~ dN₁ - dN₂ - d*V
    ]
    rs_multi_prog = complete(ReactionSystem(eqs_multi, t; poissonians = [dN₁, dN₂], name = :rs))
    @test Catalyst.isequivalent(rs_multi, rs_multi_prog)
    @test issetequal(ModelingToolkitBase.get_poissonians(rs_multi), [dN₁, dN₂])

    rs_sum = @reaction_network rs begin
        @parameters k1 k2 d
        @variables V(t)
        @poissonians dN_sum(k1 + k2)
        @equations D(V) ~ dN_sum - d*V
    end
    @parameters k1 k2 d
    @variables V(t)
    @poissonians dN_sum(k1 + k2)
    eqs_sum = [D(V) ~ dN_sum - d*V]
    rs_sum_prog = complete(ReactionSystem(eqs_sum, t; poissonians = [dN_sum], name = :rs))
    @test Catalyst.isequivalent(rs_sum, rs_sum_prog)

    rs_fun = @reaction_network rs begin
        @parameters k d
        @variables V(t)
        @poissonians dN_fun(sin(k))
        @equations D(V) ~ dN_fun - d*V
    end
    @parameters k d
    @variables V(t)
    @poissonians dN_fun(sin(k))
    eqs_fun = [D(V) ~ dN_fun - d*V]
    rs_fun_prog = complete(ReactionSystem(eqs_fun, t; poissonians = [dN_fun], name = :rs))
    @test Catalyst.isequivalent(rs_fun, rs_fun_prog)
    
    rs_indexed = @reaction_network rs begin
        @species (A(t))[1:3]
        @parameters k[1:5]
        @variables V(t)
        @poissonians dN(k[2] * A[3]^2)
        @equations D(V) ~ dN - V
    end
    @species (A(t))[1:3]
    @parameters k[1:5]
    @variables V(t)
    @poissonians dN(k[2] * A[3]^2)
    eqs_indexed = [D(V) ~ dN - V]
    rs_indexed_prog = complete(ReactionSystem(eqs_indexed, t, [A..., V], [k, k[2]];
        poissonians = [dN], name = :rs))
    @test Catalyst.isequivalent(rs_indexed, rs_indexed_prog)
    @test issetequal(ModelingToolkitBase.get_poissonians(rs_indexed), [dN])

    rs_component = @network_component rs begin
        @parameters k
        @variables V(t)
        @poissonians dN_comp(k * V)
        @equations D(V) ~ dN_comp - V
    end
    @test length(ModelingToolkitBase.get_poissonians(rs_component)) == 1
end

# Checks that undeclared symbols in poissonian rates produce a useful error message.
let
    import Catalyst: UndeclaredSymbolicError
    @test_throws UndeclaredSymbolicError @macroexpand @reaction_network begin
        @poissonians dN(λ)
        @equations D(X) ~ dN
        (k, d), 0 <--> X
    end
    try
        @macroexpand @reaction_network begin
            @parameters k
            @poissonians dN(k * undeclared_var)
            @equations D(X) ~ dN
            (k, d), 0 <--> X
        end
        @test false
    catch e
        @test e isa UndeclaredSymbolicError
        @test occursin("undeclared_var", e.msg)
        @test !occursin("*", e.msg)
    end

    # Error in the second poissonian of multiple with non-trivial rates.
    try
        @macroexpand @reaction_network begin
            @parameters k1
            @variables V(t)
            @poissonians begin
                dN₁(k1 + V)
                dN₂(k1 * undeclared_rate)
            end
            @equations begin
                D(V) ~ dN₁ - dN₂
            end
            (p, d), 0 <--> X
        end
        @test false
    catch e
        @test e isa UndeclaredSymbolicError
        @test occursin("undeclared_rate", e.msg)
        @test !occursin("*", e.msg)
        @test !occursin("+", e.msg)
    end

    # Sum rates report undeclared symbols without including the `+` operator.
    try
        @macroexpand @reaction_network begin
            @parameters k
            @poissonians dN(k + missing_k)
            @equations D(V) ~ dN
        end
        @test false
    catch e
        @test e isa UndeclaredSymbolicError
        @test occursin("missing_k", e.msg)
        @test !occursin("+", e.msg)
    end

    # Multiple undeclared symbols across multiple poissonians are all reported.
    try
        @macroexpand @reaction_network begin
            @poissonians begin
                dN₁(bad_sym1)
                dN₂(bad_sym2)
            end
            @equations begin
                D(V) ~ dN₁
                D(W) ~ dN₂
            end
            (p, d), 0 <--> X
        end
        @test false  # should not reach here
    catch e
        @test e isa UndeclaredSymbolicError
        @test occursin("bad_sym1", e.msg)
        @test occursin("bad_sym2", e.msg)
    end
end

### Test `@equations` Option for Coupled CRN/Equations Models ###

# Checks creation of basic network.
# Check indexing of output solution.
# Check that DAE is solved correctly.
let
    rn = @reaction_network rn begin
        @parameters k d
        @variables X(t) Y(t)
        @equations begin
            X + 5 ~ k*S
            3Y + X  ~ S + X*d
        end
        (p,d), 0 <--> S
    end

    @unpack X, Y, S, k, p, d = rn

    # Checks that the internal structures have the correct lengths.
    @test length(species(rn)) == 1
    @test length(unknowns(rn)) == 3
    @test length(reactions(rn)) == 2
    @test length(equations(rn)) == 4
    @test !has_diff_equations(rn)
    @test isequal(diff_equations(rn), [])
    @test has_alg_equations(rn)
    @test isequal(alg_equations(rn), [X + 5 ~ k*S, 3Y + X  ~ S + X*d])

    # Checks that the internal structures contain the correct stuff, and are correctly sorted.
    @test isspecies(unknowns(rn)[1])
    @test !isspecies(unknowns(rn)[2])
    @test !isspecies(unknowns(rn)[3])
    @test equations(rn)[1] isa Reaction
    @test equations(rn)[2] isa Reaction
    @test equations(rn)[3] isa Equation
    @test isequal(equations(rn)[3], X + 5 ~ k*S)
    @test isequal(equations(rn)[4], 3Y + X  ~ S + X*d)

    # Checks that simulations has the correct output
    u0 = Dict([S => 1 + rand(rng)])
    ps = Dict([p => 1 + rand(rng), d => 1 + rand(rng), k => 1 + rand(rng)])
    oprob = ODEProblem(rn, u0, (0.0, 10000.0), ps; mtkcompile = true, guesses = [X => 1 + rand(rng), Y => 1 + rand(rng)])
    sol = solve(oprob, Rosenbrock23(); abstol = 1e-9, reltol = 1e-9)
    @test sol[S][end] ≈ sol.ps[p]/sol.ps[d]
    @test sol[X] .+ 5 ≈ sol.ps[k] .*sol[S]
    @test 3*sol[Y] .+ sol[X] ≈ sol[S] .+ sol[X].*sol.ps[d]
end

# Checks that block form is not required when only a single equation is used.
let
    rn1 = @reaction_network rn begin
        @parameters k
        @variables X(t)
        @equations X + 2 ~ k*S
        (p,d), 0 <--> S
    end
    rn2 = @reaction_network rn begin
        @parameters k
        @variables X(t)
        @equations begin
            X + 2 ~ k*S
        end
        (p,d), 0 <--> S
    end
    @test Catalyst.isequivalent(rn1, rn2)
end

# Tries for reaction system without any reactions (just an equation).
# Tries with interpolating a value into an equation.
# Tries using rn.X notation for designating variables.
# Tries for empty parameter vector.
let
    c = 6.0
    rn = complete(@reaction_network begin
        @variables X(t)
        @equations 2X ~ $c - X
    end)
    oprob = ODEProblem(rn, [], (0.0, 100.0), []; mtkcompile = true, guesses = [rn.X => 1.0])
    sol = solve(oprob, Rosenbrock23(); abstol = 1e-9, reltol = 1e-9)
    @test sol[rn.X][end] ≈ 2.0
end

# Checks hierarchical model.
let
    base_rn = @network_component begin
        @variables V1(t)
        @equations begin
            X*3V1 ~ X - 2
        end
        (p,d), 0 <--> X
    end
    @unpack X, V1, p, d = base_rn

    internal_rn = @network_component begin
        @variables V2(t)
        @equations begin
            X*4V2 ~ X - 3
        end
        (p,d), 0 <--> X
    end

    rn = complete(compose(base_rn, [internal_rn]))

    u0 = [X => 3.0, internal_rn.X => 4.0]
    ps = [p => 1.0, d => 0.2, internal_rn.p => 2.0, internal_rn.d => 0.5]
    oprob = ODEProblem(rn, u0, (0.0, 1000.0), ps; mtkcompile = true, guesses = [V1 => 1.0, internal_rn.V2 => 2.0])
    sol = solve(oprob, Rosenbrock23(); abstol=1e-9, reltol=1e-9)

    @test sol[X][end] ≈ 5.0
    @test sol[X][end]*3*sol[V1][end] ≈ sol[X][end] - 2
    @test sol[internal_rn.X][end] ≈ 4.0
end

# Check for combined differential and algebraic equation.
# Check indexing of output solution using Symbols.
let
    rn = @reaction_network rn begin
        @parameters k
        @variables X(t) Y(t)
        @equations begin
            X + 5 ~ k*S
            D(Y) ~ X + S - 5*Y
        end
        (p,d), 0 <--> S
    end
    @unpack X, Y, S, p, d, k = rn

    # Checks that the internal structures have the correct lengths.
    @test length(species(rn)) == 1
    @test length(unknowns(rn)) == 3
    @test length(reactions(rn)) == 2
    @test length(equations(rn)) == 4
    @test has_diff_equations(rn)
    @test length(diff_equations(rn)) == 1
    @test has_alg_equations(rn)
    @test length(alg_equations(rn)) == 1

    # Checks that the internal structures contain the correct stuff, and are correctly sorted.
    @test isspecies(unknowns(rn)[1])
    @test !isspecies(unknowns(rn)[2])
    @test !isspecies(unknowns(rn)[3])
    @test equations(rn)[1] isa Reaction
    @test equations(rn)[2] isa Reaction
    @test equations(rn)[3] isa Equation

    # Checks that simulations has the correct output
    u0 = Dict([S => 1 + rand(rng), Y => 1 + rand(rng)])
    ps = Dict([p => 1 + rand(rng), d => 1 + rand(rng), k => 1 + rand(rng)])
    oprob = ODEProblem(rn, u0, (0.0, 10000.0), ps; mtkcompile = true, guesses = [X => 1 + rand(rng)])
    sol = solve(oprob, Rosenbrock23(); abstol=1e-9, reltol=1e-9)
    @test sol[:S][end] ≈ sol.ps[:p]/sol.ps[:d]
    @test sol[:X] .+ 5 ≈ sol.ps[:k] .*sol[:S]
    @test 5*sol[:Y][end] ≈ sol[:S][end] + sol[:X][end]
end

# Tests that various erroneous declarations throw errors.
let
    # Using = instead of ~ (for equation).
    @test_throws Exception @eval @reaction_network begin
        @variables X(t)
        @equations X = 1 - S
        (p,d), 0 <--> S
    end

    # Differential equation using a forbidden variable (in the DSL).
    @test_throws Exception @eval @reaction_network begin
        @equations D(π) ~ -1
    end

    # Algebraic equation using a forbidden variable (in the DSL).
    @test_throws Exception @eval @reaction_network begin
        @equations Γ ~ 1 + 3(Γ^2 + Γ)
    end
end

### Other DSL Option Tests ###

# Test that various options can be provided in block and single line form.
# Also checks that the single line form takes maximally one argument.
let
    # The `@equations` option.
    rn11 = @reaction_network rn1 begin
        @equations D(V) ~ 1 - V
    end
    rn12 = @reaction_network rn1 begin
        @equations begin
            D(V) ~ 1 - V
        end
    end
    @test Catalyst.isequivalent(rn11, rn12)
    @test_throws Exception @eval @reaction_network begin
        @equations D(V) ~ 1 - V D(W) ~ 1 - W
    end

    # The `@observables` option.
    rn21 = @reaction_network rn1 begin
        @species X(t)
        @observables X2 ~ 2X
    end
    rn22 = @reaction_network rn1 begin
        @species X(t)
        @observables begin
            X2 ~ 2X
        end
    end
    @test Catalyst.isequivalent(rn21, rn22)
    @test_throws Exception @eval @reaction_network begin
        @species X(t)
        @observables X2 ~ 2X X3 ~ 3X
    end

    # The `@compounds` option.
    rn31 = @reaction_network rn1 begin
        @species X(t)
        @compounds X2 ~ 2X
    end
    rn32 = @reaction_network rn1 begin
        @species X(t)
        @compounds begin
            X2 ~ 2X
        end
    end
    @test Catalyst.isequivalent(rn31, rn32)
    @test_throws Exception @eval @reaction_network begin
        @species X(t)
        @compounds X2 ~ 2X X3 ~ 3X
    end

    # The `@differentials` option.
    rn41 = @reaction_network rn1 begin
        @differentials D = Differential(t)
    end
    rn42 = @reaction_network rn1 begin
        @differentials begin
            D = Differential(t)
        end
    end
    @test Catalyst.isequivalent(rn41, rn42)
    @test_throws Exception @eval @reaction_network begin
        @differentials D = Differential(t) Δ = Differential(t)
    end

    # The `@continuous_events` option.
    rn51 = @reaction_network rn1 begin
        @species X(t)
        @continuous_events [X ~ 3.0] => [X => X - 1]
    end
    rn52 = @reaction_network rn1 begin
        @species X(t)
        @continuous_events begin
            [X ~ 3.0] => [X => X - 1]
        end
    end
    @test Catalyst.isequivalent(rn51, rn52)
    @reaction_network begin
        @species X(t)
        @continuous_events begin
            [X ~ 3.0] => [X => X - 1]
            [X ~ 1.0] => [X => X + 1]
        end
    end

    # The `@discrete_events` option.
    rn61 = @reaction_network rn1 begin
        @species X(t)
        @discrete_events (X > 3.0) => [X => X - 1]
    end
    rn62 = @reaction_network rn1 begin
        @species X(t)
        @discrete_events begin
            (X > 3.0) => [X => X - 1]
        end
    end
    @test Catalyst.isequivalent(rn61, rn62)

    # The `@tstops` option.
    rn71 = @reaction_network rn1 begin
        @species X(t)
        @tstops 1.0
    end
    rn72 = @reaction_network rn1 begin
        @species X(t)
        @tstops begin
            1.0
        end
    end
    @test Catalyst.isequivalent(rn71, rn72)
end

# test unit_checks DSL option
let
    # `@unit_checks false` and `@unit_checks true` should both parse and construct systems.
    @reaction_network begin
        @unit_checks false
        d, 3X --> 0
    end
    @reaction_network begin
        @unit_checks true
        d, 3X --> 0
    end

    # Test erroneous inputs (too few, too many, wrong type).
    @test_throws Exception @eval @reaction_network begin
        @unit_checks
        d, 3X --> 0
    end
    @test_throws Exception @eval @reaction_network begin
        @unit_checks true false
        d, 3X --> 0
    end
    @test_throws Exception @eval @reaction_network begin
        @unit_checks 1
        d, 3X --> 0
    end
end

# test combinatoric_ratelaws DSL option
let
    # Test for `@combinatoric_ratelaws false`.
    rn = @reaction_network begin
        @combinatoric_ratelaws false
        (k1,k2), 2A <--> B
    end
    combinatoric_ratelaw = Catalyst.get_combinatoric_ratelaws(rn)
    @test combinatoric_ratelaw == false
    rl = oderatelaw(reactions(rn)[1]; combinatoric_ratelaw)
    @unpack k1, A = rn
    @test isequal(rl, k1*A^2)

    # Test for `@combinatoric_ratelaws true`.
    rn2 = @reaction_network begin
        @combinatoric_ratelaws true
        (k1,k2), 2A <--> B
    end
    combinatoric_ratelaw = Catalyst.get_combinatoric_ratelaws(rn2)
    @test combinatoric_ratelaw == true
    rl = oderatelaw(reactions(rn2)[1]; combinatoric_ratelaw)
    @unpack k1, A = rn2
    @test isequal(rl, k1*A^2/2)

    # Test for interpolation into `@combinatoric_ratelaws`.
    crl = false
    rn3 = @reaction_network begin
        @combinatoric_ratelaws $crl
        (k1,k2), 2A <--> B
    end
    combinatoric_ratelaw = Catalyst.get_combinatoric_ratelaws(rn3)
    @test combinatoric_ratelaw == crl
    rl = oderatelaw(reactions(rn3)[1]; combinatoric_ratelaw)
    @unpack k1, A = rn3
    @test isequal(rl, k1*A^2)

    # Test for erroneous inputs (to few, to many, wrong type).
    @test_throws Exception @eval @reaction_network begin
        @combinatoric_ratelaws
        d, 3X --> 0
    end
    @test_throws Exception @eval @reaction_network begin
        @combinatoric_ratelaws false false
        d, 3X --> 0
    end
    @test_throws Exception @eval @reaction_network begin
        @combinatoric_ratelaws "false"
        d, 3X --> 0
    end
end

# Test whether user-defined functions are properly expanded in equations.
let
    f(A, t) = 2*A*t
    g(A) = 2*A + 2

    # Test user-defined function (on both lhs and rhs).
    rn = @reaction_network begin
        @equations D(A) + g(A) ~ f(A, t)
    end
    @test length(equations(rn)) == 1
    @test equations(rn)[1] isa Equation
    @species A(t)
    @test isequal(equations(rn)[1], D(A) + 2*A + 2 ~ 2*A*t)

    # Test whether expansion happens properly for unregistered/registered functions.
    hill_unregistered(A, v, K, n) = v*(A^n) / (A^n + K^n)
    rn2 = @reaction_network begin
        @parameters v K n
        @equations D(A) ~ hill_unregistered(A, v, K, n)
    end
    @test length(equations(rn2)) == 1
    @test equations(rn2)[1] isa Equation
    @parameters v K n
    @test isequal(equations(rn2)[1], D(A) ~ v*(A^n) / (A^n + K^n))

    hill2(A, v, K, n) = v*(A^n) / (A^n + K^n)
    @register_symbolic hill2(A, v, K, n)
    # Registered symbolic function should not expand.
    rn2r = @reaction_network begin
        @parameters v K n
        @equations D(A) ~ hill2(A, v, K, n)
    end
    @test length(equations(rn2r)) == 1
    @test equations(rn2r)[1] isa Equation
    @parameters v K n
    @test isequal(equations(rn2r)[1], D(A) ~ hill2(A, v, K, n))

    rn3 = @reaction_network begin
        @species Iapp(t)
        @equations begin
            D(A) ~ Iapp
            Iapp ~ f(A,t)
        end
    end
    @test length(equations(rn3)) == 2
    @test equations(rn3)[1] isa Equation
    @test equations(rn3)[2] isa Equation
    @variables Iapp(t)
    @test isequal(equations(rn3)[1], D(A) ~ Iapp)
    @test isequal(equations(rn3)[2], Iapp ~ 2*A*t)

    # Test whether the DSL and symbolic ways of creating the network generate the same system
    @species Iapp(t)
    @variables A(t)
    eq = [D(A) ~ Iapp, Iapp ~ f(A, t)]
    @named rn3_sym = ReactionSystem(eq, t)
    rn3_sym = complete(rn3_sym)
    @test Catalyst.isequivalent(rn3, rn3_sym)

    # Test more complicated expression involving both registered function and a user-defined function.
    g(A, K, n) = A^n + K^n
    rn4 = @reaction_network begin
        @parameters v K n
        @equations D(A) ~ hill(A, v, K, n)*g(A, K, n)
    end
    @test length(equations(rn4)) == 1
    @test equations(rn4)[1] isa Equation
    @parameters v n
    @test isequal(Catalyst.expand_registered_functions(equations(rn4)[1]), D(A) ~ v*(A^n))
end

# Test that user-defined functions are escaped in event conditions and affects (issue #1587).
let
    ev_halve(n) = n / 2
    @register_symbolic ev_halve(n)
    ev_thresh(t) = 10.0 + t
    @register_symbolic ev_thresh(t)
    ev_double(n) = 2 * n # Unregistered, so it is traced through.

    @species X(t)
    @parameters k
    rxs = [Reaction(k, nothing, [X])]

    # Continuous events: user functions in the affect and in the condition.
    rn_c = @reaction_network rn_ev begin
        @continuous_events begin
            [X ~ 10.0] => [X => ev_halve(X)]
            [X ~ ev_thresh(t)] => [X => ev_double(X)]
        end
        k, 0 --> X
    end
    cevents = [
        [X ~ 10.0] => [X ~ Pre(ev_halve(X))],
        [X ~ ev_thresh(t)] => [X ~ Pre(ev_double(X))],
    ]
    @named rn_ev = ReactionSystem(rxs, t; continuous_events = cevents)
    @test Catalyst.isequivalent(rn_c, complete(rn_ev))

    # Discrete events: user functions in the affect and in the condition.
    rn_d = @reaction_network rn_ev begin
        @discrete_events begin
            (X > 10.0) => [X => ev_halve(X)]
            (X > ev_thresh(t)) => [X => ev_double(X)]
        end
        k, 0 --> X
    end
    devents = [
        (X > 10.0) => [X ~ Pre(ev_halve(X))],
        (X > ev_thresh(t)) => [X ~ Pre(ev_double(X))],
    ]
    @named rn_ev = ReactionSystem(rxs, t; discrete_events = devents)
    @test Catalyst.isequivalent(rn_d, complete(rn_ev))

    # Explicit `Pre` alongside a user function is still handled.
    rn_p = @reaction_network rn_ev begin
        @continuous_events [X ~ 10.0] => [X => ev_halve(Pre(X))]
        k, 0 --> X
    end
    cevents = [[X ~ 10.0] => [X ~ ev_halve(Pre(X))]]
    @named rn_ev = ReactionSystem(rxs, t; continuous_events = cevents)
    @test Catalyst.isequivalent(rn_p, complete(rn_ev))
end

# Simulates models whose events use user-defined functions, checking against a known
# analytic solution and against the same model with the functions written inline (issue #1587).
let
    ev_scale(x, s) = s * x
    @register_symbolic ev_scale(x, s)
    ev_bound(t) = 4.0 + 0.5 * t
    @register_symbolic ev_bound(t)
    ev_bump(x) = x + 0.5 # Unregistered, so it is traced through.

    # Sawtooth: X is produced at rate 1 from X(0) = 0, and is halved each time it reaches 4.
    # Events trigger at t = 4, 6, 8, ..., so X(3) = X(5) = X(9) = 3.
    rn_saw = @reaction_network begin
        @continuous_events [X ~ 4.0] => [X => ev_scale(X, 0.5)]
        k, 0 --> X
    end
    oprob_saw = ODEProblem(rn_saw, [:X => 0.0], (0.0, 9.0), [:k => 1.0])
    sol_saw = solve(oprob_saw, Tsit5(); abstol = 1e-10, reltol = 1e-10)
    @test sol_saw(3.0; idxs = rn_saw.X) ≈ 3.0 atol = 1e-6
    @test sol_saw(5.0; idxs = rn_saw.X) ≈ 3.0 atol = 1e-6
    @test sol_saw(9.0; idxs = rn_saw.X) ≈ 3.0 atol = 1e-6

    # Model with user-defined functions in continuous/discrete conditions and affects
    # (including an affect updating a parameter), compared to the same model written inline.
    rn_fun = @reaction_network rn begin
        @continuous_events begin
            [X ~ ev_bound(t)] => [X => ev_scale(X, 0.5)]
        end
        @discrete_events begin
            [2.0, 6.0] => [p => ev_scale(p, 2.0)]
            (Y > ev_bound(t)) => [Y => ev_bump(Y) - 1.0]
        end
        (p, d), 0 <--> X
        (p, d), 0 <--> Y
    end
    rn_inl = @reaction_network rn begin
        @continuous_events begin
            [X ~ 4.0 + 0.5 * t] => [X => 0.5 * X]
        end
        @discrete_events begin
            [2.0, 6.0] => [p => 2.0 * p]
            (Y > 4.0 + 0.5 * t) => [Y => (Y + 0.5) - 1.0]
        end
        (p, d), 0 <--> X
        (p, d), 0 <--> Y
    end
    u0 = [:X => 1.0, :Y => 5.0]
    ps = [:p => 1.0, :d => 0.1]
    tspan = (0.0, 20.0)
    sol_fun = solve(ODEProblem(rn_fun, u0, tspan, ps), Tsit5(); abstol = 1e-10, reltol = 1e-10)
    sol_inl = solve(ODEProblem(rn_inl, u0, tspan, ps), Tsit5(); abstol = 1e-10, reltol = 1e-10)
    @test SciMLBase.successful_retcode(sol_fun)
    @test sol_fun.t ≈ sol_inl.t
    @test sol_fun.u ≈ sol_inl.u

    # Checks that the events actually triggered (so the comparison is meaningful).
    @test minimum(diff(sol_fun[rn_fun.X])) < 0
    @test minimum(diff(sol_fun[rn_fun.Y])) < 0
end

# Erroneous `@default_noise_scaling` declaration (other noise scaling tests are mostly in the SDE file).
let
    # Default noise scaling with multiple entries.
    @test_throws Exception @eval @reaction_network begin
        @default_noise_scaling η1 η2
    end
end

# test that @require_declaration properly throws errors when undeclared variables are written.
let
    import Catalyst: UndeclaredSymbolicError

    # Test error when species are inferred
    @test_throws UndeclaredSymbolicError @macroexpand @reaction_network begin
        @require_declaration
        @parameters k
        k, A --> B
    end
    @test_nowarn @macroexpand @reaction_network begin
        @require_declaration
        @species A(t) B(t)
        @parameters k
        k, A --> B
    end

    # Test error when a parameter in rate is inferred
    @test_throws UndeclaredSymbolicError @macroexpand @reaction_network begin
        @require_declaration
        @species A(t) B(t)
        @parameters k
        k*n, A --> B
    end
    @test_nowarn @macroexpand @reaction_network begin
        @require_declaration
        @parameters n k
        @species A(t) B(t)
        k*n, A --> B
    end

    # Test error when a parameter in stoichiometry is inferred
    @test_throws UndeclaredSymbolicError @macroexpand @reaction_network begin
        @require_declaration
        @parameters k
        @species A(t) B(t)
        k, n*A --> B
    end
    @test_nowarn @macroexpand @reaction_network begin
        @require_declaration
        @parameters k n
        @species A(t) B(t)
        k, n*A --> B
    end

    # Test error when a variable in an equation is inferred
    @test_throws UndeclaredSymbolicError @macroexpand @reaction_network begin
        @require_declaration
        @equations V ~ V^2 + 2
    end
    @test_nowarn @macroexpand @reaction_network begin
        @require_declaration
        @variables V(t)
        @equations V ~ V^2 + 2
    end

    # Test error when a variable in an observable is inferred
    @test_throws UndeclaredSymbolicError @macroexpand @reaction_network begin
        @require_declaration
        @variables X1(t)
        @observables X2 ~ X1
    end
    @test_nowarn @macroexpand @reaction_network begin
        @require_declaration
        @variables X1(t) X2(t)
        @observables X2 ~ X1
    end

    # Test when the default differential D is inferred
    @test_throws UndeclaredSymbolicError @macroexpand @reaction_network begin
        @require_declaration
        @variables V(t)
        @equations D(V) ~ 1 - V
    end
    @test_nowarn @macroexpand @reaction_network begin
        @differentials D = Differential(t)
        @variables X1(t) X2(t)
        @observables X2 ~ X1
    end
end

### Tests `@tstops` Option ###

# Tests that @tstops with numeric values stores them correctly.
let
    rn = @reaction_network begin
        @tstops begin
            1.0
            2.0
            3.0
        end
        d, X --> 0
    end
    @test issetequal(ModelingToolkitBase.get_tstops(rn), [1.0, 2.0, 3.0])
end

# Tests that @tstops with a single numeric value works.
let
    rn = @reaction_network begin
        @tstops 5.0
        d, X --> 0
    end
    @test issetequal(ModelingToolkitBase.get_tstops(rn), [5.0])
end

# Tests that @tstops with a symbolic parameter auto-discovers it and is isequivalent.
let
    rn_dsl = @reaction_network rn begin
        @tstops t_switch
        d, X --> 0
    end

    @parameters d t_switch
    @species X(t)
    rxs = [Reaction(d, [X], nothing)]
    rn_prog = complete(ReactionSystem(rxs, t; name = :rn, tstops = [t_switch]))
    @test Catalyst.isequivalent(rn_dsl, rn_prog)
end

# Tests that @tstops with symbolic expressions auto-discovers parameters and is isequivalent.
let
    rn_dsl = @reaction_network rn begin
        @tstops begin
            0.5 * t_switch
            t_switch + 1.0
        end
        d, X --> 0
    end

    @parameters d t_switch
    @species X(t)
    rxs = [Reaction(d, [X], nothing)]
    rn_prog = complete(ReactionSystem(rxs, t; name = :rn,
        tstops = Any[0.5 * t_switch, t_switch + 1.0]))
    @test Catalyst.isequivalent(rn_dsl, rn_prog)
end

# Tests that DSL-created system with @tstops is isequivalent to programmatic construction.
let
    rn_dsl = @reaction_network rn begin
        @parameters t_switch
        @tstops begin
            t_switch
            5.0
        end
        d, X --> 0
    end

    @parameters d t_switch
    @species X(t)
    rxs = [Reaction(d, [X], nothing)]
    rn_prog = complete(ReactionSystem(rxs, t; name = :rn, tstops = [t_switch, 5.0]))
    @test Catalyst.isequivalent(rn_dsl, rn_prog)
end

# Tests that a system without @tstops has empty tstops.
let
    rn = @reaction_network begin
        d, X --> 0
    end
    @test isempty(ModelingToolkitBase.get_tstops(rn))
end

# Tests that @require_declaration errors when tstop symbols are not declared.
let
    @test_throws UndeclaredSymbolicError @macroexpand @reaction_network begin
        @require_declaration
        @parameters d
        @species X(t)
        @tstops t_switch
        d, X --> 0
    end
    @test_nowarn @macroexpand @reaction_network begin
        @require_declaration
        @parameters d t_switch
        @species X(t)
        @tstops t_switch
        d, X --> 0
    end
end

# Tests that @tstops accepts arrays of time points, numeric or symbolic, alongside periods
# (#1589), and that the symbols in an array are inferred as parameters.
let
    rn = @reaction_network begin
        @tstops [1.0, 1.5]
        d, X --> 0
    end
    @test isequal(ModelingToolkitBase.get_tstops(rn), Any[[1.0, 1.5]])

    rn_dsl = @reaction_network rn begin
        @tstops begin
            0.25
            [t1, 2 * t2, 5.0]
        end
        d, X --> 0
    end
    @parameters d t1 t2
    @species X(t)
    rxs = [Reaction(d, [X], nothing)]
    rn_prog = complete(ReactionSystem(rxs, t; name = :rn,
        tstops = Any[0.25, [t1, 2 * t2, 5.0]]))
    @test Catalyst.isequivalent(rn_dsl, rn_prog)
    @test issetequal(parameters(rn_dsl), [d, t1, t2])
end

# Tests that @require_declaration also checks the symbols in an array of time points.
let
    @test_throws UndeclaredSymbolicError @macroexpand @reaction_network begin
        @require_declaration
        @parameters d
        @species X(t)
        @tstops [t1, 2.0]
        d, X --> 0
    end
end

# Tests that the symbols in arrays inside calls (`vcat([a], [b])`, `[c, 2.0] .+ shift`) are
# inferred as parameters, and checked by @require_declaration.
let
    rn = @reaction_network begin
        @tstops begin
            vcat([a], [b])
            [c, 2.0] .+ shift
        end
        d, X --> 0
    end
    @parameters a b c shift d
    @test issetequal(parameters(rn), [a, b, c, shift, d])
    @test isequal(ModelingToolkitBase.get_tstops(rn), Any[[a, b], [c + shift, 2.0 + shift]])

    @test_throws UndeclaredSymbolicError @macroexpand @reaction_network begin
        @require_declaration
        @parameters d
        @species X(t)
        @tstops vcat([a], [b])
        d, X --> 0
    end
end

nothing
