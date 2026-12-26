# Precompile the documented DSL-to-`ODEProblem` path after all of Catalyst and
# its dependencies have loaded. Most first-call compilation otherwise repeats
# invalidated ModelingToolkitBase/SciML method instantiation in every session.
@setup_workload begin
    @compile_workload begin
        rn = @reaction_network begin
            kB, S + E --> SE
            kD, SE --> S + E
            kP, SE --> P + E
        end
        u0 = [:S => 50.0, :E => 10.0, :SE => 0.0, :P => 0.0]
        ps = [:kB => 0.01, :kD => 0.1, :kP => 0.1]
        ODEProblem(rn, u0, (0.0, 200.0), ps)
    end
end
