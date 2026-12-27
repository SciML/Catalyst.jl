### Prepares Tests ###

# Fetch packages.
using Catalyst, Test, LinearAlgebra
import DiffEqNoiseProcess  # Required for SDEProblem code generation.
using ModelingToolkitBase: get_continuous_events, get_discrete_events, Pre
const MT = ModelingToolkitBase
using Symbolics: derivative, build_function
using SymbolicUtils: _iszero

# Sets stable rng number.
using StableRNGs
rng = StableRNG(12345)

# Sets the default `t` to use.
t = default_t()

# Fetch test functions.
include("../test_functions.jl")


### Basic Tests ###

# Computing the individual powers can overflow or underflow even for bounded rates (#1187).
@testset "Hill rates at extreme scales" begin
    for T in (Float32, Float64, BigFloat), s in (T(1e10), T(1e-10))
        @test (hill(s, 1, s, 40)::T) == T(0.5)
        @test hillr(s, 1, s, 40) == T(0.5)
        @test hillar(s, s, 1, s, 40) ≈ one(T) / 3
    end
    for s in (1e40, 1e-40)
        @test hill(s, 1, s, 10) == 0.5
        @test hillr(s, 1, s, 10) == 0.5
        @test hillar(s, s, 1, s, 10) ≈ 1 / 3
        @test hill(s, 3, 2s, 10) ≈ 3 / 1025
        @test hillr(s, 3, 2s, 10) ≈ 3072 / 1025
        @test hillar(s, 2s, 3, s, 10) ≈ 3 / 1026
        @test hillar(2s, s, 3, s, 10) ≈ 3072 / 1026
        @test hillar(s, s, 3, 2s, 10) ≈ 3 / 1026
    end
    @test hill(0.0, 2, 1e-40, 10) == 0
    @test hillr(0.0, 2, 1e-40, 10) == 2
    @test hill(1e40, 2, 0.0, 10) == 2
    @test isnan(hill(0.0, 1, 0.0, 2))
    @test isnan(hillar(0.0, 0.0, 1, 0.0, 2))
    @test hill(-2.0, 1, 1.0, 3) ≈ 8 / 7
    @test hill(4.0, 3, 1.0, 0.5) ≈ 2
    @test hill(1e-300, 1, 1e300, 0.5) ≈ 1e-300
    @test hill(1e-200, 1e200, 1e200, 1) ≈ 1e-200
    @test hillar(1e-200, 1e200, 1e200, 1e200, 1) ≈ 5e-201
    @test hill(1.0f-20, 1e200, 1.0f20, 4) ≈ 1e40 rtol = 1e-6
    @test hill(2.0, 3, 1.0, -2) ≈ 3 / 5
    @test hill(0.0, 1, 0.0, 0) == 0.5
end

@testset "Hill rates in numerical problems" begin
    rn = @reaction_network begin
        hill(X, v, K, n), 0 --> X
    end
    for s in (1e40, 1e-40)
        prob = ODEProblem(rn, [:X => s], (0.0, 1.0), [:v => 1.0, :K => s, :n => 10.0];
            jac = true)
        @test only(prob.f(prob.u0, prob.p, 0.0)) == 0.5
        @test only(prob.f.jac(prob.u0, prob.p, 0.0)) ≈ 2.5 / s
        @test only(prob.f.jac([0.0], prob.p, 0.0)) == 0.0
    end
    u0, p = [:X => 1e40], [:v => 1.0, :K => 1e40, :n => 10.0]
    sprob = SDEProblem(rn, u0, (0.0, 1.0), p)
    @test only(sprob.f(sprob.u0, sprob.p, 0.0)) == 0.5
    @test only(sprob.g(sprob.u0, sprob.p, 0.0)) ≈ sqrt(0.5)
    nlprob = NonlinearProblem(rn, u0, p)
    @test only(nlprob.f(nlprob.u0, nlprob.p)) == 0.5
    ssprob = SteadyStateProblem(rn, u0, p)
    @test only(ssprob.f(ssprob.u0, ssprob.p, 0.0)) == 0.5

    # An integer population can overflow before division in a jump propensity.
    for constructor in (JumpProblem, HybridProblem)
        jp = constructor(rn, [:X => 10^9], (0.0, 1.0), [:v => 1.0, :K => 1e9, :n => 40.0])
        rate = only(jp.discrete_jump_aggregation.rates)
        @test rate(jp.prob.u0, jp.prob.p, 0.0) == 0.5
    end
end

# Compares network written with and without special functions.
let
    new_hill(x, v, k, n) = v * x^n / (k^n + x^n)
    new_poly(x, p1, p2) = 0.5 * p1 * x^2
    new_exp(x, p) = exp(-p * x)

    custom_function_network_1 = @reaction_network begin
        hill(X1, v1, K1, 2), X1 + Y1 --> Z1
        mm(X2, v2, K2), X2 + Y2 --> Z2
        p1 * X3^2 + p2, X3 + Y3 --> Z3
        exp(-p3 * Y4), X4 + Y4 --> Z4
        hillr(X5, v3, K3, 2), X5 + Y5 --> Z5
        mmr(X6, v4, K4), X6 + Y6 --> Z6
        hillar(X7, Y7, v5, K5, 2), X7 + Y7 --> Z7
    end

    custom_function_network_2 = @reaction_network begin
        new_hill(X1, v1, K1, 2), X1 + Y1 --> Z1
        v2 * X2 / (X2 + K2), X2 + Y2 --> Z2
        2 * new_poly(X3, p1, p2) + p2, X3 + Y3 --> Z3
        new_exp(Y4, p3), X4 + Y4 --> Z4
        v3 * (K3^2) / (K3^2 + X5^2), X5 + Y5 --> Z5
        v4 * K4 / (X6 + K4), X6 + Y6 --> Z6
        v5 * (X7^2) / (K5^2 + X7^2 + Y7^2), X7 + Y7 --> Z7
    end

    for factor in [1e-2, 1e-1, 1e0, 1e1, 1e2]
        u0 = rnd_u0(custom_function_network_1, rng; factor)
        ps = rnd_ps(custom_function_network_1, rng; factor)
        t = rand(rng)
        @test f_eval(custom_function_network_1, u0, ps, t) ≈ f_eval(custom_function_network_2, u0, ps, t)
        @test jac_eval(custom_function_network_1, u0, ps, t) ≈ jac_eval(custom_function_network_2, u0, ps, t)
        @test g_eval(custom_function_network_1, u0, ps, t) ≈ g_eval(custom_function_network_2, u0, ps, t)
    end
end

# Checks the registered derivatives.
let
    @variables X Y
    @parameters v K n

    @test isequal(derivative(Catalyst.mm(X, v, K), X), v * K / (K + X)^2)
    @test isequal(derivative(Catalyst.mm(X, v, K), v), X / (K + X))
    @test isequal(derivative(Catalyst.mm(X, v, K), K), -v * X / (K + X)^2)

    @test isequal(derivative(Catalyst.mmr(X, v, K), X), -v * K / (K + X)^2)
    @test isequal(derivative(Catalyst.mmr(X, v, K), v), K / (K + X))
    @test isequal(derivative(Catalyst.mmr(X, v, K), K), v * X / (K + X)^2)

    # A literal exponent lets Symbolics simplify powers before code generation.
    dx = build_function(derivative(hill(X, 1, K, 2), X), X, K; expression = Val{false})
    for s in (1e200, 1e-200)
        @test dx(s, 2s) ≈ 8 / 25 / s
    end

    # Compare each registered partial with the derivative of the algebraic formula.
    # Evaluate the latter in high precision so its intermediate powers stay in range.
    for (rate, args) in ((hill, [X, v, K, n]), (hillr, [X, v, K, n]),
            (hillar, [X, Y, v, K, n]))
        expr = rate(args...)
        expanded = Catalyst.expand_registered_functions(expr)
        partials(f) = first(build_function([derivative(f, a) for a in args], args;
            expression = Val{false}))
        actual = partials(expr)
        reference = partials(expanded)
        for s in (1.0, 1e40, 1e-40)
            values = rate === hillar ? [s, 3s, 2.0, 2s, 10.0] : [s, 2.0, 2s, 10.0]
            for (got, expected) in zip(actual(values), reference(big.(values)))
                @test got ≈ Float64(expected)
            end
        end
        at_zero = rate === hillar ? [0.0, 3.0, 2.0, 2.0, 1.0] : [0.0, 2.0, 2.0, 1.0]
        @test first(actual(at_zero)) ≈ first(reference(at_zero))
        @test last(actual(at_zero)) == 0
        # The rate can round to zero while its slope is still representable.
        for x in (1e-200, 1e-308)
            tiny = rate === hillar ? [x, 0.0, 1.0, 1.0, 2.0] : [x, 1.0, 1.0, 2.0]
            @test first(actual(tiny)) ≈ (rate === hillr ? -2x : 2x)
        end
        if rate === hillar
            @test last(actual([2.0, 0.0, 1.0, 1.0, 2.0])) ≈ 4log(2) / 25
            @test actual([1.0, 1e-200, 1.0, 0.0, 2.0])[2] ≈ -2e-200
        end
    end
end

### Tests Function Expansion ###

# Numerical problem defaults retain only the Hill calls in a mixed rate.
let
    @species X(t)
    @parameters v K n
    rx = @reaction mm(X, v, K) + hill(X, v, K, n), 0 --> X
    for ratelaw in (oderatelaw, jumpratelaw)
        @test isequal(ratelaw(rx; expand_catalyst_funs = nothing),
            v * X / (X + K) + hill(X, v, K, n))
        @test isequal(ratelaw(rx; expand_catalyst_funs = false), rx.rate)
        @test isequal(ratelaw(rx; expand_catalyst_funs = true),
            Catalyst.expand_registered_functions(rx.rate))
    end
end

# Tests `ReactionSystem`s.
let
    @species x(t) y(t)
    @parameters k v n
    rs1 = @reaction_network rs begin
        mm(x, v, k), 0 --> x
        mmr(x, v, k), 0 --> x
        hill(x, v, k, n), 0 --> x
        hillr(x, v, k, n), 0 --> x
        hillar(x, y, v, k, n), 0 --> x
    end
    rs2 = @reaction_network rs begin
        v * x / (x + k), 0 --> x
        v * k / (x + k), 0 --> x
        v * (x^n) / (x^n + k^n), 0 --> x
        v * (k^n) / (x^n + k^n), 0 --> x
        v * (x^n) / (x^n + y^n + k^n), 0 --> x
    end
    rs3 = Catalyst.expand_registered_functions(rs1)
    @test Catalyst.isequivalent(rs3, rs2; ignorenames = false, debug = true)
end

# Tests `Reaction`s.
let
    @species x(t) y(t)
    @parameters k v n

    r1 = @reaction mm(x, v, k), 0 --> x
    r2 = @reaction mmr(x, v, k), 0 --> x
    r3 = @reaction hill(x, v, k, n), 0 --> x
    r4 = @reaction hillr(x, v, k, n), 0 --> x
    r5 = @reaction hillar(x, y, v, k, n), 0 --> x + y

    @test isequal(Catalyst.expand_registered_functions(r1).rate, v * x / (x + k))
    @test isequal(Catalyst.expand_registered_functions(r2).rate, v * k / (x + k))
    @test isequal(Catalyst.expand_registered_functions(r3).rate, v * (x^n) / (x^n + k^n))
    @test isequal(Catalyst.expand_registered_functions(r4).rate, v * (k^n) / (x^n + k^n))
    @test isequal(Catalyst.expand_registered_functions(r5).rate, v * (x^n) / (x^n + y^n + k^n))
end

# Tests `Equation`s.
# Tests using non-default independent variable.
let
    @parameters T
    @variables X(T) Y(T)
    @parameters K V N

    eq1 = 0 ~ mm(X, V, K)
    eq2 = 0 ~ mmr(X, V, K)
    eq3 = 0 ~ hill(X, V, K, N)
    eq4 = 0 ~ hillr(X, V, K, N)
    eq5 = 0 ~ hillar(X, Y, V, K, N)

    @test isequal(Catalyst.expand_registered_functions(eq1), 0 ~ V * X / (X + K))
    @test isequal(Catalyst.expand_registered_functions(eq2), 0 ~ V * K / (X + K))
    @test isequal(Catalyst.expand_registered_functions(eq3), 0 ~ V * (X^N) / (X^N + K^N))
    @test isequal(Catalyst.expand_registered_functions(eq4), 0 ~ V * (K^N) / (X^N + K^N))
    @test isequal(Catalyst.expand_registered_functions(eq5), 0 ~ V * (X^N) / (X^N + Y^N + K^N))
end

# Ensures that original system is not modified.
let
    # Create model with a registered function.
    @species X(t)
    @variables V(t)
    @parameters v K
    eqs = [
        Reaction(mm(X,v,K), [], [X]),
        mm(V,v,K) ~ V + 1
    ]
    @named rs = ReactionSystem(eqs, t)

    # Check that `expand_registered_functions` does not mutate original model.
    rs_expanded_funcs = Catalyst.expand_registered_functions(rs)
    @test isequal(only(Catalyst.get_rxs(rs)).rate, Catalyst.mm(X,v,K))
    @test isequal(only(Catalyst.get_rxs(rs_expanded_funcs)).rate, v*X/(X + K))
    @test isequal(last(Catalyst.get_eqs(rs)).lhs, Catalyst.mm(V,v,K))
    @test isequal(last(Catalyst.get_eqs(rs_expanded_funcs)).lhs, v*V/(V + K))
end

# Checks that `expand_registered_functions` gives the expanded system its own cache of network
# properties, leaving the original's cache, and results computed from it, unchanged (#1626).
let
    rn = @reaction_network begin
        (mm(X, v, K), b), 0 <--> X
        k, X --> X + Z
    end
    smap = speciesmap(rn)
    cmplxs, _ = reactioncomplexes(rn)
    lcs = linkageclasses(rn)
    rn_expanded = Catalyst.expand_registered_functions(rn)
    @test (length(smap), length(cmplxs), length(lcs)) == (2, 3, 1)
    @test !isempty(Catalyst.get_networkproperties(rn))
    @test speciesmap(rn) === smap
    @test isempty(Catalyst.get_networkproperties(rn_expanded))

    # The expanded system computes its own properties, and resetting them doesn't affect the
    # original.
    @test isequal(speciesmap(rn_expanded), smap)
    @test netstoichmat(rn_expanded) == netstoichmat(rn)
    Catalyst.reset_networkproperties!(rn_expanded)
    @test (length(smap), length(cmplxs), length(lcs)) == (2, 3, 1)
    @test !isempty(Catalyst.get_networkproperties(rn))
end

# Tests on model with events.
let
    # Creates a model, saves it, and creates an expanded version.
    rs = @reaction_network begin
        @continuous_events begin
            [mm(X,v,K) ~ 1.0] => [X => X]
        end
        @discrete_events begin
            [1.0] => [X => mmr(X,v,K) + Y*(v + K)]
            1.0 => [X => X]
            (hill(X,v,K,n) > 1000.0) => [X => hillr(X,v,K,n) + 2]
        end
        v0 + hillar(X,Y,v,K,n), X --> Y
    end
    rs_saved = deepcopy(rs)
    rs_expanded = Catalyst.expand_registered_functions(rs)

    # Checks that the original model is unchanged.
    @test Catalyst.isequivalent(rs, rs_saved)
    @test Catalyst.continuous_events_equal(get_continuous_events(rs), get_continuous_events(rs_saved))
    @test Catalyst.discrete_events_equal(get_discrete_events(rs), get_discrete_events(rs_saved))

    # Checks that the new system is expanded.
    @unpack v0, X, Y, v, K, n = rs
    continuous_events = [
        [v*X/(X + K) ~ 1.0] => [X ~ Pre(X)]
    ]
    discrete_events = [
        [1.0] => [X ~ v*K/(Pre(X) + K) + Pre(Y)*(v + K)]
        1.0 => [X ~ Pre(X)]
        (v * (X^n) / (X^n + K^n) > 1000.0) => [X ~ v * (K^n) / (Pre(X)^n + K^n) + 2]
    ]
    continuous_events = ModelingToolkitBase.SymbolicContinuousCallback.(continuous_events)
    discrete_events = ModelingToolkitBase.SymbolicDiscreteCallback.(discrete_events)
    @test isequal(only(Catalyst.get_rxs(rs_expanded)).rate, v0 + v * (X^n) / (X^n + Y^n + K^n))
    @test Catalyst.continuous_events_equal(get_continuous_events(rs_expanded), continuous_events)
    @test Catalyst.discrete_events_equal(get_discrete_events(rs_expanded), discrete_events)
end

# Tests that expand_registered_functions correctly handles affect_neg and discrete_parameters.
let
    @parameters v K n
    @species X(t) Y(t)

    # 1. Continuous event with distinct affect_neg containing registered functions.
    ce = MT.SymbolicContinuousCallback(
        [mm(X, v, K) ~ 1.0],       # condition uses registered fn
        [X ~ mm(X, v, K)];         # affect uses registered fn
        affect_neg = [X ~ hill(X, v, K, n)]  # affect_neg uses DIFFERENT registered fn
    )
    rs = ReactionSystem([Reaction(mm(X, v, K), [X], [Y])], t;
        continuous_events = [ce], name = :test_affect_neg)
    rs_exp = Catalyst.expand_registered_functions(rs)
    ce_exp = get_continuous_events(rs_exp)[1]
    # Verify conditions expanded
    @test isequal(ce_exp.conditions, [v*X/(X + K) ~ 1.0])
    # Verify affect expanded (mm → v*X/(X+K))
    @test isequal(ce_exp.affect.affect, [X ~ v*X/(X + K)])
    # Verify affect_neg expanded (hill → v*X^n/(X^n+K^n))
    @test isequal(ce_exp.affect_neg.affect, [X ~ v*(X^n)/(X^n + K^n)])

    # 2. Continuous event with discrete_parameters preserved after expansion.
    @discretes α(t) = 1.0
    ce_dp = MT.SymbolicContinuousCallback(
        [mm(X, v, K) ~ 1.0] => [α ~ 0];
        discrete_parameters = [α]
    )
    rs_dp = ReactionSystem([Reaction(v, [X], [Y])], t;
        continuous_events = [ce_dp], name = :test_disc_ps_cont)
    rs_dp_exp = Catalyst.expand_registered_functions(rs_dp)
    ce_dp_exp = get_continuous_events(rs_dp_exp)[1]
    @test isequal(ce_dp_exp.conditions, [v*X/(X + K) ~ 1.0])
    @test issetequal(ce_dp_exp.affect.discrete_parameters, [α])

    # 3. Discrete event with discrete_parameters preserved and affect expanded.
    de_dp = MT.SymbolicDiscreteCallback(
        2.0 => [α ~ mm(X, v, K)];
        discrete_parameters = [α]
    )
    rs_de = ReactionSystem([Reaction(v, [X], [Y])], t;
        discrete_events = [de_dp], name = :test_disc_ps_disc)
    rs_de_exp = Catalyst.expand_registered_functions(rs_de)
    de_dp_exp = get_discrete_events(rs_de_exp)[1]
    @test isequal(de_dp_exp.affect.affect, [α ~ v*X/(X + K)])
    @test issetequal(de_dp_exp.affect.discrete_parameters, [α])
end

# test for hill function expansion
let
    rn = @reaction_network begin
        hill(X, v, K, n), X + Y --> Z
        mm(X, v, K), X + Y --> Z
        hillr(X, v, K, n), X + Y --> Z
        mmr(X, v, K), X + Y --> Z
    end
    osys = complete(ode_model(rn; expand_catalyst_funs = false))
    t = default_t()
    D = default_time_deriv()
    @unpack X, v, K, n, Y, Z = rn
    osyseqs = equations(osys)
    eqs = [D(X) ~ -hill(X, v, K, n)*X*Y - mm(X,v,K)*X*Y - hillr(X,v,K,n)*X*Y - mmr(X,v,K)*X*Y,
           D(Y) ~ -hill(X, v, K, n)*X*Y - mm(X,v,K)*X*Y - hillr(X,v,K,n)*X*Y - mmr(X,v,K)*X*Y,
           D(Z) ~ hill(X, v, K, n)*X*Y + mm(X,v,K)*X*Y + hillr(X,v,K,n)*X*Y + mmr(X,v,K)*X*Y]
    reorder = [findfirst(eq -> isequal(eq.lhs, osyseq.lhs), eqs) for osyseq in osyseqs]
    for (osysidx,eqidx) in enumerate(reorder)
        @test _iszero(simplify(eqs[eqidx].rhs - osyseqs[osysidx].rhs))
    end

    osys2 = complete(ode_model(rn))
    hill2(x, v, k, n) = v * x^n / (k^n + x^n)
    mm2(X,v,K) = v*X / (X + K)
    mmr2(X,v,K) = v*K / (X + K)
    hillr2(X,v,K,n) = v * (K^n) / (X^n + K^n)
    eqs2 = [D(X) ~ -hill2(X, v, K, n)*X*Y - mm2(X,v,K)*X*Y - hillr2(X,v,K,n)*X*Y - mmr2(X,v,K)*X*Y,
        D(Y) ~ -hill2(X, v, K, n)*X*Y - mm2(X,v,K)*X*Y - hillr2(X,v,K,n)*X*Y - mmr2(X,v,K)*X*Y,
        D(Z) ~ hill2(X, v, K, n)*X*Y + mm2(X,v,K)*X*Y + hillr2(X,v,K,n)*X*Y + mmr2(X,v,K)*X*Y]
    osyseqs2 = equations(osys2)
    reorder = [findfirst(eq -> isequal(eq.lhs, osyseq.lhs), eqs2) for osyseq in osyseqs2]
    for (osysidx,eqidx) in enumerate(reorder)
        @test _iszero(simplify(eqs2[eqidx].rhs - osyseqs2[osysidx].rhs))
    end

    nlsys = complete(ss_ode_model(rn; expand_catalyst_funs = false))
    nlsyseqs = equations(nlsys)
    eqs = [0 ~ -hill(X, v, K, n)*X*Y - mm(X,v,K)*X*Y - hillr(X,v,K,n)*X*Y - mmr(X,v,K)*X*Y,
           0 ~ -hill(X, v, K, n)*X*Y - mm(X,v,K)*X*Y - hillr(X,v,K,n)*X*Y - mmr(X,v,K)*X*Y,
           0 ~ hill(X, v, K, n)*X*Y + mm(X,v,K)*X*Y + hillr(X,v,K,n)*X*Y + mmr(X,v,K)*X*Y]
    for (i, eq) in enumerate(eqs)
        @test _iszero(simplify(eq.rhs - nlsyseqs[i].rhs))
    end

    nlsys2 = complete(ss_ode_model(rn))
    nlsyseqs2 = equations(nlsys2)
    eqs2 = [0 ~ -hill2(X, v, K, n)*X*Y - mm2(X,v,K)*X*Y - hillr2(X,v,K,n)*X*Y - mmr2(X,v,K)*X*Y,
            0 ~ -hill2(X, v, K, n)*X*Y - mm2(X,v,K)*X*Y - hillr2(X,v,K,n)*X*Y - mmr2(X,v,K)*X*Y,
            0 ~ hill2(X, v, K, n)*X*Y + mm2(X,v,K)*X*Y + hillr2(X,v,K,n)*X*Y + mmr2(X,v,K)*X*Y]
    for (i, eq) in enumerate(eqs2)
        @test _iszero(simplify(eq.rhs - nlsyseqs2[i].rhs))
    end

    sdesys = complete(sde_model(rn; expand_catalyst_funs = false))
    sdesyseqs = equations(sdesys)
    eqs = [D(X) ~ -hill(X, v, K, n)*X*Y - mm(X,v,K)*X*Y - hillr(X,v,K,n)*X*Y - mmr(X,v,K)*X*Y,
           D(Y) ~ -hill(X, v, K, n)*X*Y - mm(X,v,K)*X*Y - hillr(X,v,K,n)*X*Y - mmr(X,v,K)*X*Y,
           D(Z) ~ hill(X, v, K, n)*X*Y + mm(X,v,K)*X*Y + hillr(X,v,K,n)*X*Y + mmr(X,v,K)*X*Y]
    reorder = [findfirst(eq -> isequal(eq.lhs, sdesyseq.lhs), eqs) for sdesyseq in sdesyseqs]
    for (sdesysidx,eqidx) in enumerate(reorder)
        @test _iszero(simplify(eqs[eqidx].rhs - sdesyseqs[sdesysidx].rhs))
    end
    sdesysnoiseeqs = ModelingToolkitBase.get_noise_eqs(sdesys)
    neqvec = diagm(sqrt.(abs.([hill(X, v, K, n)*X*Y, mm(X,v,K)*X*Y, hillr(X,v,K,n)*X*Y, mmr(X,v,K)*X*Y])))
    neqmat = [-1 -1 -1 -1; -1 -1 -1 -1; 1 1 1 1]
    neqmat *= neqvec
    @test all(_iszero, simplify.(sdesysnoiseeqs .- neqmat))

    sdesys = complete(sde_model(rn))
    sdesyseqs = equations(sdesys)
    eqs = [D(X) ~ -hill2(X, v, K, n)*X*Y - mm2(X,v,K)*X*Y - hillr2(X,v,K,n)*X*Y - mmr2(X,v,K)*X*Y,
           D(Y) ~ -hill2(X, v, K, n)*X*Y - mm2(X,v,K)*X*Y - hillr2(X,v,K,n)*X*Y - mmr2(X,v,K)*X*Y,
           D(Z) ~ hill2(X, v, K, n)*X*Y + mm2(X,v,K)*X*Y + hillr2(X,v,K,n)*X*Y + mmr2(X,v,K)*X*Y]
    reorder = [findfirst(eq -> isequal(eq.lhs, sdesyseq.lhs), eqs) for sdesyseq in sdesyseqs]
    for (sdesysidx,eqidx) in enumerate(reorder)
        @test _iszero(simplify(eqs[eqidx].rhs - sdesyseqs[sdesysidx].rhs))
    end
    sdesysnoiseeqs = ModelingToolkitBase.get_noise_eqs(sdesys)
    neqvec = diagm(sqrt.(abs.([hill2(X, v, K, n)*X*Y, mm2(X,v,K)*X*Y, hillr2(X,v,K,n)*X*Y, mmr2(X,v,K)*X*Y])))
    neqmat = [-1 -1 -1 -1; -1 -1 -1 -1; 1 1 1 1]
    neqmat *= neqvec
    @test all(_iszero, simplify.(sdesysnoiseeqs .- neqmat))

    # Test with expand_catalyst_funs = false
    jsys = jump_model(rn; expand_catalyst_funs = false)
    jsysjumps = MT.jumps(jsys)
    rates = getfield.(jsysjumps, :rate)
    affects = getfield.(jsysjumps, :affect!)
    reqs = [Y*X*hill(X, v, K, n), Y*X*mm(X, v, K), hillr(X, v, K, n)*Y*X, Y*X*mmr(X, v, K)]
    affeqs = [Z ~ 1 + Pre(Z), Y ~ -1 + Pre(Y), X ~ -1 + Pre(X)]
    @test all(_iszero, simplify.(rates .- reqs))
    @test all(aff -> issetequal(aff, affeqs), affects)

    # Test with expand_catalyst_funs = true (default)
    jsys = jump_model(rn)
    jsysjumps = MT.jumps(jsys)
    rates = getfield.(jsysjumps, :rate)
    affects = getfield.(jsysjumps, :affect!)
    reqs = [Y*X*hill2(X, v, K, n), Y*X*mm2(X, v, K), hillr2(X, v, K, n)*Y*X, Y*X*mmr2(X, v, K)]
    affeqs = [Z ~ 1 + Pre(Z), Y ~ -1 + Pre(Y), X ~ -1 + Pre(X)]
    @test all(_iszero, simplify.(rates .- reqs))
    @test all(aff -> issetequal(aff, affeqs), affects)
end
