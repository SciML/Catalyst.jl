#! format: off

### Prepares Tests ###

# Fetch packages.
using Catalyst, ModelingToolkitBase, OrdinaryDiffEq

# Set creates the `t` independent variable.
t = default_t()

### Naming Tests ###

# Basic name test.
let
    rn = @reaction_network SIR1 begin
        k1, S + I --> 2I
        k2, I --> R
    end
    @test nameof(rn) == :SIR1
end

# Advanced name tests.
let
    @parameters k
    @species A(t)
    rx = Reaction(k, [A], nothing)
    function rntest(rn, name)
        @test ModelingToolkitBase.nameof(rn) == name
        @test isequal(species(rn)[1], ModelingToolkitBase.unwrap(A))
        @test isequal(parameters(rn)[1], ModelingToolkitBase.unwrap(k))
        @test reactions(rn)[1] == rx
    end

    function emptyrntest(rn, name)
        @test ModelingToolkitBase.nameof(rn) == name
        @test numreactions(rn) == 0
        @test numspecies(rn) == 0
    end

    rn = @reaction_network name begin
        @parameters k
        k, A --> 0
    end
    rntest(rn, :name)

    name = :blah
    rn = @reaction_network $name begin
        @parameters k
        k, A --> 0
    end
    rntest(rn, :blah)

    rn = @reaction_network begin
        @parameters k
        k, A --> 0
    end
    rntest(rn, ModelingToolkitBase.nameof(rn))

    function makern(; name)
        @reaction_network $name begin
        @parameters k
            k, A --> 0
        end
    end
    @named testnet = makern()
    rntest(testnet, :testnet)

    rn = @reaction_network name
    emptyrntest(rn, :name)

    rn = @reaction_network $name
    emptyrntest(rn, :blah)
end


### Test Interpolation Within the DSL ###

# Declares parameters and species used across the test.
@parameters α k k1 k2
@species A(t) B(t) C(t) D(t)

# Tests basic interpolation cases.
let
    AA = A
    AAA = A^2 + B
    rn = @reaction_network rn begin
        @parameters k
        @species A(t) B(t) C(t) D(t)
        k*$AAA, C --> D
    end
    rn2 = complete(ReactionSystem([Reaction(k*AAA, [C], [D])], t; name=:rn))
    @test Catalyst.isequivalent(rn, rn2)

    rn = @reaction_network rn begin
        @parameters k
        @species A(t) C(t) D(t)
        k, $AA + C --> D
    end
    rn2 = complete(ReactionSystem([Reaction(k, [AA,C], [D])], t; name=:rn))
    @test Catalyst.isequivalent(rn, rn2)
end
let
    BB = B; A2 = A
    rn = @reaction_network rn begin
        @parameters k1 k2
        (k1,k2), C + $A2 + $BB + $A2 <--> $BB + $BB
    end
    rn2 = complete(ReactionSystem([Reaction(k1, [C, A, B], [B], [1,2,1],[2]),
                        Reaction(k2, [B], [C, A, B], [2], [1,2,1])],
                        t; name=:rn))
    @test Catalyst.isequivalent(rn, rn2)
end
let
    AA = A
    kk1 = k^2*A
    kk2 = k1+k2
    rn = @reaction_network rn begin
        @parameters α k k1 k2
        α+$kk1*$kk2*$AA, 2*$AA + B --> $AA
    end
    rn2 = complete(ReactionSystem([Reaction(α+kk1*kk2*AA, [A, B], [A], [2, 1], [1])], t; name=:rn))
    @test Catalyst.isequivalent(rn, rn2)
end

# Tests interpolation of namespaced (dotted) references into rates, and module-qualified
# function calls in rates (both carry a `QuoteNode`; issue #1564).
let
    sub = @network_component sub begin
        @parameters V
        @species A(t) = 0.0
    end
    rn = @network_component rn begin
        @parameters k
        k / $(sub.V), $(sub.A) --> 0
        k * $(sub.V), $(sub.A) => 0
    end
    rn2 = ReactionSystem([Reaction(k / sub.V, [sub.A], nothing),
                          Reaction(k * sub.V, [sub.A], nothing; only_use_rate = true)], t; name = :rn)
    @test Catalyst.isequivalent(complete(rn), complete(rn2))

    rn = @reaction_network rn begin
        @parameters k
        @species A(t)
        k * Base.exp(-A), A --> 0
    end
    rn2 = complete(ReactionSystem([Reaction(k * exp(-A), [A], nothing)], t; name = :rn))
    @test Catalyst.isequivalent(rn, rn2)
end

# Miscellaneous interpolation tests. Unsure what they do here (not related to DSL).
let
    rx = @reaction k*h, A + 2*B --> 3*C + D
    @parameters k h
    @species A(t) B(t) C(t) D(t)
    @test rx == Reaction(k*h,[A,B],[C,D],[1,2],[3,1])

    ex = k*A^2 + B
    V  = A
    rx = @reaction b+$ex, 2*$V + C--> ∅
    @parameters b
    @test rx == Reaction(b+ex, [A,C], nothing, [2,1], nothing)
end

# Creates a reaction network using `eval` and internal function.
let
    ex = quote
        (Ka, Depot --> Central)
        (CL / Vc, Central --> 0)
    end
    # Line number nodes aren't ignored so have to be manually removed
    Base.remove_linenums!(ex)
    name = QuoteNode(:rs)
    exsys = Catalyst.make_reaction_system(ex, name)
    sys = @eval Catalyst $exsys
    @test sys isa ReactionSystem
end

### Tests Reaction Metadata ###

# Tests construction for various types of reaction metadata.
# Tests reaction metadata accessor functions.
let
    # Creates reactions directly.
    t = default_t()
    @parameters k η
    @species X(t) X2(t)

    metadata1 = [:noise_scaling => η]
    r1 = Reaction(k, [X], [X2], [2], [1]; metadata=metadata1)

    metadata2 = Pair{Symbol,Any}[]
    push!(metadata2, :md_1 => 1.0)
    push!(metadata2, :md_2 => false)
    push!(metadata2, :md_3 => "Hello world")
    push!(metadata2, :md_4 => :sym)
    push!(metadata2, :md_5 => X + X2^k -1)
    push!(metadata2, :md_6 => (0.1, 2.0))
    r2 = Reaction(k, [X], [X2], [2], [1]; metadata=metadata2)

    metadata3 = Pair{Symbol,Any}[]
    r3 = Reaction(k, [X], [X2], [2], [1]; metadata=metadata3)

    # Creates reactions using DSL.
    rs = @reaction_network begin
        @parameters η
        k, 2X --> X2, [noise_scaling=η]
        k, 2X --> X2, [md_1=1.0, md_2=false, md_3="Hello world", md_4=:sym, md_5=X+X2^k-1, md_6=(0.1,2.0)]
        k, 2X --> X2
    end

    # Checks DSL reactions are correct.
    rxs = reactions(rs)
    @test isequal([r1, r2, r3], rxs)
    @test isequal(Catalyst.getmetadata_dict(r1), Catalyst.getmetadata_dict(rxs[1]))
    @test isequal(Catalyst.getmetadata_dict(r2), Catalyst.getmetadata_dict(rxs[2]))
    @test isequal(Catalyst.getmetadata_dict(r3), Catalyst.getmetadata_dict(rxs[3]))

    # Checks that accessor functions works on the DSL.
    @test hasmetadata(rxs[1], :noise_scaling)
    @test !hasmetadata(rxs[1], :md_1)
    @test !hasmetadata(rxs[2], :noise_scaling)
    @test hasmetadata(rxs[2], :md_1)
    @test !hasmetadata(rxs[3], :noise_scaling)
    @test !hasmetadata(rxs[3], :md_1)

    @test isequal(getmetadata(rxs[1], :noise_scaling), η)
    @test isequal(getmetadata(rxs[2], :md_1), 1.0)

    # Test that metadata works for @reaction macro.
    rx1 = @reaction k, 2X --> X2, [noise_scaling=$η]
    rx2 = @reaction k, 2X --> X2, [md_1=1.0, md_2=false, md_3="Hello world", md_4=:sym, md_5=X+X2^k-1, md_6=(0.1,2.0)]
    rx3 = @reaction k, 2X --> X2

    @test isequal([rx1, rx2, rx3], rxs)
    @test isequal(Catalyst.getmetadata_dict(rx1), Catalyst.getmetadata_dict(rxs[1]))
    @test isequal(Catalyst.getmetadata_dict(rx2), Catalyst.getmetadata_dict(rxs[2]))
    @test isequal(Catalyst.getmetadata_dict(rx3), Catalyst.getmetadata_dict(rxs[3]))
end

# Checks that repeated metadata throws errors.
let
    @test_throws Exception @eval @reaction k, 0 --> X, [md1=1.0, md1=2.0]
    @test_throws Exception @eval @reaction_network begin
        k, 0 --> X, [md1=1.0, md1=1.0]
    end
end

# Tests for nested metadata.
let
    rn1 = @reaction_network reactions begin
        k1, X1 --> Y1, [md1=1.0,md2=2.0]
        k2, X2 --> Y2, [md1=0.0]
        k3, X3 --> Y3, [md3="Hello world"]
        k, X4 --> Y4, [md4=:sym]
        k, X5 --> Y5, [md4=:sym]
        k6, X6 --> Y6, [md6=0.0]
        k6, Y6 --> X6, [md6=2.0]
        k7, X7 --> Y7, [md7="Hi"]
        k7, X7 --> Y8, [md7="Hi"]
        k8, Y7 --> X7, [md7="Hello"]
        k8, Y8 --> X7, [md7="Hi",md8="Yo"]
    end

    rn2 = @reaction_network reactions begin
        (k1,k2,k3), (X1,X2,X3) --> (Y1,Y2,Y3), ([md1=1.0,md2=2.0],[md1=0.0],[md3="Hello world"])
        k, (X4,X5) --> (Y4,Y5), [md4=:sym]
        (k6, k6), X6 <--> Y6, ([md6=0.0],[md6=2.0])
        (k7,k8), X7 <--> (Y7,Y8), ([md7="Hi"],([md7="Hello"],[md7="Hi",md8="Yo"]))
    end

    @test Catalyst.isequivalent(rn1, rn2)
end

# Tests that `only_use_rate` option works.
let
    rn1 = @reaction_network reactions begin
        k1*X1, X1 + 2Y1 --> Z1
        k2, 4X2 => Z2 + W3
        k3 + X3, Y3 --> Z3
        2*k4 + X4*Y4, 2X2 + 2Y4 => Z4
        k5, 3X5 --> Z5, [unnecessary_metadata=[1,2,3]]
        k6, X6 => Z6, [unnecessary_metadata=true]
    end

    rn2 = @reaction_network reactions begin
        k1*X1, X1 + 2Y1 --> Z1, [only_use_rate=false]
        k2, 4X2 --> Z2 + W3, [only_use_rate=true]
        k3 + X3, Y3 --> Z3
        2*k4 + X4*Y4, 2X2 + 2Y4 --> Z4, [only_use_rate=true]
        k5, 3X5 --> Z5, [only_use_rate=false, unnecessary_metadata=[1,2,3]]
        k6, X6 --> Z6, [only_use_rate=true, unnecessary_metadata=true]
    end

    @test Catalyst.isequivalent(rn1, rn2)
end

# Tests that erroneous metadata declarations yields errors.
let
    # Malformed metadata/value separator.
    @test_throws Exception @eval @reaction_network begin
        d, X --> 0, [misc=>"Metadata should use `=`, not `=>`."]
    end

    # Malformed lhs
    @test_throws Exception @eval @reaction_network begin
        d, X --> 0, [misc,description=>"Metadata lhs should be a single symbol."]
    end

    # Malformed metadata separator.
    @test_throws Exception @eval @reaction_network begin
        d, X --> 0, [misc=>:misc; description="description"]
    end
end

### Automated DSL Content Inference ###

# Checks that parameters that occur as stoichiometries are correctly inferred as integers.
let
    # Checks for `ReactionSystem`
    rs1 = @reaction_network rs begin
        k, n*X --> xN
    end
    @test SymbolicUtils.symtype(rs1.k) == Real
    @test SymbolicUtils.symtype(rs1.n) == Int64 

    # Check for `Reaction. Check that the `Reaction` generates an equivalent `ReactionSystem`.  
    rx = @reaction k, n*X --> xN
    rs2 = complete(ReactionSystem([rx], t; name = :rs))
    @test SymbolicUtils.symtype(rx.substoich[1]) == Int64 
    @test SymbolicUtils.symtype(rs2.k) == Real
    @test SymbolicUtils.symtype(rs2.n) == Int64 
    @test Catalyst.isequivalent(rs1, rs2)
end

# Checks that system with symbolic stoichiometries can be simulated.
let
    # Generate and simulate the model.
    rs = @reaction_network rs begin
        k, n*X --> m*Y
    end
    u0 = [:X => 10.0, :Y => 0.0]
    ps = [:k => 20.0, :n => 2, :m => 3]
    oprob = ODEProblem(rs, u0, 100.0, ps)
    sol = solve(oprob, Rosenbrock23(); abstol = 1e-8, reltol = 1e-8)

    # Checks that simulation looks correct. Check that correct type of values are stored.
    @test typeof(oprob.ps[:n]) == typeof(oprob.ps[:m]) == typeof(sol.ps[:n]) == typeof(sol.ps[:m]) == Int64
    @test typeof(oprob.ps[:k]) == typeof(sol.ps[:k]) == Float64
    @test oprob[:X] / oprob.ps[:n] ≈ sol[:Y][end] / oprob.ps[:m] atol = 1e-3 rtol = 1e-3
end

# Checks that non-Int64 stoichiometry can be used.
let
    # Create model and simulates it.
    rn = @reaction_network begin
        @parameters n::Float64
        k, n*X --> Y
    end
    oprob = ODEProblem(rn, [:X => 3.0, :Y => 0.0], 10.0, [:k => 10.0, :n => 1.5]; combinatoric_ratelaws = false)
    sol = solve(oprob)

    # Checks that stored `n` parameters are Float64. Check that correct simulation values are attained.
    @test all((sol[:X] .+ 1.5 .* sol[:Y]) .≈ 3.0)
    @time SymbolicUtils.symtype(rn.n) == SymbolicUtils.symtype(oprob.ps[:n]) == SymbolicUtils.symtype(sol.ps[:n]) == Float64
end

### Other Tests ###

# Test floating point stoichiometry work.
let
    @parameters k
    @species B(t) C(t) D(t)
    rx1 = Reaction(k,[B,C],[B,D], [2.5,1],[3.5, 2.5])
    rx2 = Reaction(2*k, [B], [D], [1], [2.5])
    rx3 = Reaction(2*k, [B], [D], [2.5], [2])
    @named mixedsys = ReactionSystem([rx1,rx2,rx3],t,[B,C,D],[k])
    mixedsys = complete(mixedsys)
    osys = ode_model(mixedsys; combinatoric_ratelaws=false)
    rn = @reaction_network mixedsys begin
        @parameters k
        k, 2.5*B + C --> 3.5*B + 2.5*D
        2*k, B --> 2.5*D
        2*k, 2.5*B --> 2*D
    end
    @test Catalyst.isequivalent(rn, mixedsys)
end

# Test that variables that appear only in rates and aren't ps
# are categorized as species.
let
    rn = @reaction_network begin
        @parameters k k2 n
        @species A(t) B(t) C(t) D(t) H(t)
        π*k*D*hill(B,k2,B*D*H,n), 3*A  --> 2*C
    end
    @parameters k k2 n
    @species A(t) B(t) C(t) D(t) H(t)
    @test issetequal([A,B,C,D,H], species(rn))
    @test issetequal([k,k2,n], parameters(rn))
end

# Test species have the right metadata via the DSL.
let
    rn = @network_component begin
        k, 2*A + B --> C
    end
    @test issetequal(unknowns(rn), species(rn))
    @test all(isspecies, species(rn))

    rn2 = @network_component begin
        @species A(t) = 1 B(t) = 2 [isbcspecies = true]
        k, A + 2*B --> 2*B
    end
    @unpack A,B = rn2
    D = default_time_deriv()
    eq = D(B) ~ -B
    @named rs_eqs = ReactionSystem([eq], t)
    @named rn2 = extend(rs_eqs, rn2)
    rn2 = complete(rn2)
    @test issetequal(unknowns(rn2), species(rn2))
    rn = complete(rn)
    @test all(isspecies, species(rn))
    @test Catalyst.isbc(ModelingToolkitBase.value(B))
    @test Catalyst.isbc(ModelingToolkitBase.value(A)) == false
    osys2 = complete(ode_model(rn2))
    @test issetequal(unknowns(osys2), unknowns(rn2))
    @test length(equations(osys2)) == 2
end

# Array variables test.
let
    rn = @reaction_network arrtest begin
        @parameters k[1:2] a
        @variables (V(t))[1:2] W(t)
        @species (X(t))[1:2] Y(t)
        k[1]*a+k[2], X[1] + V[1]*X[2] --> V[2]*W*Y + B*C
    end

    @parameters k[1:2] a B::Int64
    @variables (V(t))[1:2] W(t)
    @species (X(t))[1:2] Y(t) C(t)
    rx = Reaction(k[1]*a+k[2], [X[1], X[2]], [Y, C], [1, V[1]], [V[2] * W, B])
    @named arrtest = ReactionSystem([rx], t)
    @test Catalyst.isequivalent(complete(arrtest), rn)

    rn = @reaction_network twostate begin
        @parameters k[1:2]
        @species (X(t))[1:2]
        (k[1],k[2]), X[1] <--> X[2]
    end

    @parameters k[1:2]
    @species (X(t))[1:2]
    rx1 = Reaction(k[1], [X[1]], [X[2]])
    rx2 = Reaction(k[2], [X[2]], [X[1]])
    @named twostate = ReactionSystem([rx1, rx2], t)
    @test Catalyst.isequivalent(complete(twostate), rn)
end

############## tests related to hybrid systems ###################
let
    t = default_t()
    D = default_time_deriv()
    @parameters λ k
    @variables V(t)
    @species A(t)
    rx = Reaction(k*V, [], [A])
    eq = D(V) ~ λ*V
    cevents = [[V ~ 2.0] => [V ~ Pre(V)/2, A ~ Pre(A)/2]]
    @named hybrid = ReactionSystem([rx, eq], t; continuous_events = cevents)
    hybrid = complete(hybrid)
    rn = @reaction_network hybrid begin
        @parameters λ
        k*V, 0 --> A
        @equations D(V) ~ λ*V
        @continuous_events begin
            [V ~ 2.0] => [V => V/2, A => A/2]
        end
    end
    @test Catalyst.isequivalent(hybrid, rn)
end

# hybrid models
let
    rs = @reaction_network hybrid begin
        @variables V(t)
        @parameters λ
        k*V, 0 --> A
        λ*A, B --> 0
        k, A + B --> 0
        λ, C --> A, [physical_scale = PhysicalScale.ODE]
        @equations D(V) ~ λ*V*C
        @continuous_events begin
            [V ~ 2.0] => [V => V/2, A => A/2]
        end
    end
    t = default_t()
    D = default_time_deriv()
    @parameters λ k
    @variables V(t)
    @species A(t) B(t) C(t)
    metadata = [:physical_scale => PhysicalScale.ODE]
    rxs = [Reaction(k*V, [], [A]), Reaction(λ*A, [B], nothing; metadata),
        Reaction(k, [A, B], nothing), Reaction(λ, [C], [A])]
    eqs = [D(V) ~ λ*V*C]
    cevents = [[V ~ 2.0] => [V ~ Pre(V)/2, A ~ Pre(A)/2]]
    rs2 = ReactionSystem(vcat(rxs, eqs), t; continuous_events = cevents,
        name = :hybrid)
    rs2 = complete(rs2)
    @test Catalyst.isequivalent(rs, rs2)
end

let
    rs = @reaction_network hybrid begin
        @variables V(t)
        @parameters λ
        k*V, 0 --> A
        λ*A, B --> 0, [physical_scale = PhysicalScale.ODE]
        k, A + B --> 0
        λ, C --> A, [physical_scale = PhysicalScale.VariableRateJump]
        @equations D(V) ~ λ*V*C
        @continuous_events begin
            [V ~ 2.0] => [V => V/2, A => A/2]
        end
    end
    t = default_t()
    D = default_time_deriv()
    @parameters λ k
    @variables V(t)
    @species A(t) B(t) C(t)
    md1 = [:physical_scale => PhysicalScale.ODE]
    md2 = [:physical_scale => PhysicalScale.VariableRateJump]
    rxs = [Reaction(k*V, [], [A]), Reaction(λ*A, [B], nothing; metadata = md1),
        Reaction(k, [A, B], nothing), Reaction(λ, [C], [A]; metadata = md2)]
    eqs = [D(V) ~ λ*V*C]
    cevents = [[V ~ 2.0] => [V ~ Pre(V)/2, A ~ Pre(A)/2]]
    rs2 = ReactionSystem(vcat(rxs, eqs), t; continuous_events = cevents, name = :hybrid)
    rs2 = complete(rs2)
    @test Catalyst.isequivalent(rs, rs2)
end

# Physical scale shorthands: a physical scale's name as a bare reaction metadata entry (`[Jump]`
# for `[physical_scale = PhysicalScale.Jump]`), and `@default_physical_scale`, the scale of the
# reactions that don't give one.
let
    # Every scale's name works, with other metadata, and in bundled and bidirectional reactions.
    rn = @reaction_network begin
        k1, A --> B, [ODE]
        k2, B --> C, [SDE, description = "conversion"]
        (k3, k4), C <--> D, ([Jump], [VariableRateJump])
        k5, (A, B) --> 0, [Auto]
        k6, D --> A
    end
    rxs = reactions(rn)
    @test Catalyst.get_physical_scale.(rxs) == [PhysicalScale.ODE, PhysicalScale.SDE,
        PhysicalScale.Jump, PhysicalScale.VariableRateJump, PhysicalScale.Auto,
        PhysicalScale.Auto, PhysicalScale.Auto]
    @test Catalyst.has_physical_scale.(rxs) == [true, true, true, true, true, true, false]
    @test Catalyst.getmetadata(rxs[2], :description) == "conversion"
    rn_long = @reaction_network begin
        k1, A --> B, [physical_scale = PhysicalScale.ODE]
        k2, B --> C, [physical_scale = PhysicalScale.SDE, description = "conversion"]
        (k3, k4), C <--> D, ([physical_scale = PhysicalScale.Jump],
            [physical_scale = PhysicalScale.VariableRateJump])
        k5, (A, B) --> 0, [physical_scale = PhysicalScale.Auto]
        k6, D --> A
    end
    @test Catalyst.isequivalent(rn, rn_long)

    # The default applies to the reactions that don't give a scale (also in `@network_component`).
    rn = @reaction_network begin
        @default_physical_scale ODE
        k1, A --> B
        k2, B --> A, [Jump]
    end
    @test Catalyst.get_physical_scale.(reactions(rn)) == [PhysicalScale.ODE, PhysicalScale.Jump]
    rn = @network_component begin
        @default_physical_scale Jump
        k1, A --> B
    end
    @test Catalyst.get_physical_scale(only(reactions(rn))) == PhysicalScale.Jump

    # The default may also be an expression or an interpolated value, and combines with
    # `@default_noise_scaling`.
    rn = @reaction_network begin
        @default_physical_scale PhysicalScale.SDE
        k, A --> B
    end
    @test Catalyst.get_physical_scale(only(reactions(rn))) == PhysicalScale.SDE
    scale = PhysicalScale.VariableRateJump
    rn = @reaction_network begin
        @parameters η
        @default_noise_scaling η
        @default_physical_scale $scale
        k, A --> B
    end
    rx = only(reactions(rn))
    @test Catalyst.get_physical_scale(rx) == PhysicalScale.VariableRateJump
    @test isequal(Catalyst.getnoisescaling(rx), rn.η)

    # Errors: an unknown bare entry or default scale, two scales for one reaction, and a default
    # scale that evaluates to something other than a physical scale.
    @test_throws "Unrecognized reaction metadata entry: Leaping" @eval @reaction_network begin
        k, A --> B, [Leaping]
    end
    @test_throws "Some reaction metadata fields were repeated" @eval @reaction_network begin
        k, A --> B, [Jump, ODE]
    end
    @test_throws "Unrecognized physical scale in @default_physical_scale" @eval @reaction_network begin
        @default_physical_scale Leaping
        k, A --> B
    end
    for scale in (:ODE, "ODE")
        @test_throws ArgumentError @reaction_network begin
            @default_physical_scale $scale
            k, A --> B
        end
    end
end
