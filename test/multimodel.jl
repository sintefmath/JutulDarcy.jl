using Jutul, JutulDarcy
using Jutul.KernelExecution: KernelAbstractions
using Test

import JutulDarcy: simulate_mini_wellcase

function test_compositional_with_wells(; kwarg...)
    states, = simulate_mini_wellcase(Val(:compositional_2ph_3c); simple_well = false, kwarg...)
    @testset "Compositional with wells" begin
        @testset "Reservoir" begin
            res = states[end][:Reservoir]
            p = res[:Pressure]
            p_ref = [5.218139052839806e6, 5.180811416153673e6, 5.137566116526581e6]
            @test isapprox(p, p_ref, rtol = 1e-3)
            z = res[:OverallMoleFractions]
            z_ref = [
                0.6032429704979841 0.521568527073734 0.5000266982944569;
                0.13981926168012976 0.181469203945046 0.1907407040733318; 
                0.2569377678218861 0.2969622689812199 0.3092325976322113
                ]
            @test isapprox(z, z_ref, atol = 1e-3)
        end

        @testset "Injector" begin
            inj = states[end][:Injector]
            p = inj[:Pressure]
            p_ref = [5.333171412614246e6, 5.333171412614246e6]
            @test isapprox(p, p_ref, rtol = 1e-3)
            z = inj[:OverallMoleFractions]
            z_ref = repeat([1.0, 0.0, 0.0], 1, 2)
            @test isapprox(z, z_ref, atol = 1e-8)
        end
    end
end

function test_immiscible_with_wells(; kwarg...)
    states, = simulate_mini_wellcase(Val(:immiscible_2ph); simple_well = false, kwarg...)
    @testset "Immiscible with wells" begin
        @testset "Reservoir" begin
            res = states[end][:Reservoir]
            p = res[:Pressure]
            p_ref = [2.834901722247195e7, 3.6718809754436985e7, 4.5023807041482836e7]
            @test isapprox(p, p_ref, rtol = 1e-4)
        end

        @testset "Injector" begin
            inj = states[end][:Injector]
            p = inj[:Pressure]
            p_ref = [6.753082589164461e7, 6.753082589164461e7]
            @test isapprox(p, p_ref, rtol = 1e-4)
            s = inj[:Saturations]
            s_ref = repeat([0.0, 1.0], 1, 2)
            @test isapprox(s, s_ref, atol = 1e-8)
        end
    end
end

function test_geothermal_with_wells(; kwarg...)
    states, = simulate_mini_wellcase(Val(:geothermal); simple_well = false, kwarg...)
    @testset "Geothermal with wells" begin
        @testset "Reservoir" begin
            res = states[end][:Reservoir]
            p = res[:Pressure]
            p_ref = [1.7278792240231726e7, 2.2683915081719533e7, 3.0976431568454076e7]
            @test isapprox(p, p_ref, rtol = 1e-4)
        end

        @testset "Injector" begin
            T = states[end][:Facility][:SurfaceTemperature]
            T_ref = [300.00000002472547, 390.6713962760968]
            @test isapprox(T, T_ref, rtol = 1e-4)
        end
    end
end

function test_blackoil_with_wells(; kwarg...)
    states, = simulate_mini_wellcase(Val(:bo_spe1); simple_well = false, kwarg...)
    @testset "Blackoil with SPE1 PVT" begin
        @testset "Reservoir" begin
            res = states[end][:Reservoir]
            p = res[:Pressure]
            p_ref = [5.305212863516781e6, 5.409996331019564e6, 5.472028582373638e6]
            @test isapprox(p, p_ref, rtol = 1e-4)

            sw = res[:ImmiscibleSaturation]
            sw_ref = [0.09318952675271851, 0.09143892412276486, 0.08736801209544151]
            @test isapprox(sw, sw_ref, atol = 1e-3)

            bo = states[end][:Reservoir][:BlackOilUnknown]
            for i in eachindex(bo)
                @test bo[i].phases_present == JutulDarcy.OilAndGas
            end
        end
    end
end

using JutulDarcy, Test
function test_perforation_mask()
    nx = 3
    ny = 1
    nz = 2
    day = 3600*24
    bar = 1e5
    dims = (nx, ny, nz)
    g = reservoir_mesh(dims, (2000.0, 1500.0, 50.0))
    Darcy = 9.869232667160130e-13
    domain = reservoir_domain(g, permeability = 0.1*Darcy, porosity = 0.1)
    P = setup_vertical_well(domain, 1, 1, name = :Producer, simple_well = false, use_top_node = true);
    phases = (LiquidPhase(), VaporPhase())
    rhoLS = 1000.0
    rhoGS = 100.0
    rhoS = [rhoLS, rhoGS]
    sys = ImmiscibleSystem(phases, reference_densities = rhoS)
    c = [1e-6/bar, 1e-4/bar]
    ρ = ConstantCompressibilityDensities(p_ref = 1*bar, density_ref = rhoS, compressibility = c)
    visLS = 1e-4
    visGS = 1e-3
    parameters = Dict(:Reservoir=>Dict(:PhaseViscosities=>[visLS, visGS]))
    model, parameters = setup_reservoir_model(domain, sys, wells = [P], parameters=parameters, extra_out = true)
    replace_variables!(model, PhaseMassDensities = ρ)
    ## Set up initial state
    state0 = setup_reservoir_state(model, Pressure = 150*bar, Saturations = [1.0, 0.0])
    ## Set up time-steps
    dt = [30.0]*day
    # The producer operates at a fixed bottom hole pressure
    bhp_target = BottomHolePressureTarget(50*bar)
    P_ctrl = ProducerControl(bhp_target)
    # Set up the controls. One control per well in the Facility.
    controls = Dict()
    controls[:Producer] = P_ctrl
    forces = setup_reservoir_forces(model, control = controls)
    ## Mask away second perforation by multiplier
    pmask = PerforationMask([1.0, 0.0])
    forces[:Producer] = setup_forces(model.models[:Producer], mask = pmask)
    ## Simulate
    sim, config = setup_reservoir_simulator(model, state0, parameters, info_level = -1)
    states, reports = simulate!(sim, dt, forces = forces, config = config);
    v = states[1][:Producer][:TotalMassFlux]
    @testset "Perforation mask" begin
        @test abs(v[2]) < 1e-12
        @test abs(v[1]) > 1e-7
    end
end

@testset "MultiModel (wells)" begin
    for b in [false, true]
        for backend in [:csr, :csc]
            for gen_ad in [true, false]
                @testset "Block=$b, backend=$b" begin
                    arg = (general_ad = gen_ad, backend = backend, block_backend = b)
                    test_compositional_with_wells(; arg...)
                    test_compositional_with_wells(; fast_flash = true, arg...)
                    test_immiscible_with_wells(; arg...)
                    test_blackoil_with_wells(; arg...)
                    test_geothermal_with_wells(; arg...)
                end
            end
        end
    end
    test_perforation_mask()

    @testset "Preconditioners" begin
        # CSR is the default, do exhaustive testing
        arg = (
            general_ad = false,
            backend = :csr,
            block_backend = true
        )
        for lsolve in [:bicgstab, :gmres]
            for prec in [:cpr, :cprw, :ilu0, :jacobi, :spai0]
                @testset "$lsolve:$prec" begin
                    lsolve_arg = (
                        precond = prec,
                        linear_solver = lsolve,
                    )
                    test_compositional_with_wells(; setuparg = lsolve_arg, arg...)
                    test_immiscible_with_wells(; setuparg = lsolve_arg, arg...)
                    test_blackoil_with_wells(; setuparg = lsolve_arg, arg...)
                end
            end
        end
    end

    @testset "KernelAbstractions linear solvers" begin
        model_arg = (
            general_ad = false,
            backend = :csr,
            block_backend = true,
        )
        function ka_setup(ka_backend;
                precond = :cpr,
                linear_solver = :bicgstab,
                linear_solver_arg = NamedTuple()
            )
            return (
                mode = :ka,
                ka_backend = ka_backend,
                linear_solver_backend = :ka,
                precond = precond,
                linear_solver = linear_solver,
                linear_solver_arg = linear_solver_arg,
            )
        end

        egg_path = JutulDarcy.GeoEnergyIO.test_input_file_path(
            "EGG", "EGG.DATA")
        egg_case = setup_case_from_data_file(egg_path;
            backend = :csr, block_backend = true)[1:1]
        function test_egg_first_step(setup)
            result = simulate_reservoir(egg_case;
                setup...,
                info_level = -1,
                error_on_incomplete = true)
            state = only(result.states)
            @test length(result.states) == 1
            @test all(isfinite, state[:Pressure])
            @test all(isfinite, state[:Saturations])
        end

        @testset "All physics with CPR on POCL" begin
            setup = ka_setup(KernelAbstractions.CPU())
            @testset "Compositional" begin
                test_compositional_with_wells(;
                    fast_flash = false, model_arg...)
            end
            @testset "Immiscible" begin
                test_immiscible_with_wells(;
                    setuparg = setup, model_arg...)
            end
            @testset "Geothermal" begin
                test_geothermal_with_wells(;
                    setuparg = setup, model_arg...)
            end
        end

        @testset "2ph Krylov and KA backends" begin
            backends = (
                cpu = Jutul.KernelExecution.KernelAbstractions.CPU(),
            )
            for (backend_name, ka_backend) in pairs(backends)
                for linear_solver in (:bicgstab, :gmres)
                    @testset "$backend_name:$linear_solver" begin
                        setup = ka_setup(ka_backend;
                            linear_solver = linear_solver)
                        test_egg_first_step(setup)
                    end
                end
            end
        end

        @testset "2ph CPR variants on POCL" begin
            incompatible_setup = ka_setup(KernelAbstractions.CPU();
                linear_solver_arg = (amg_arg = (smoother_type = :ilu0,),))
            @test_throws ArgumentError("PMIS requires a SPAI0 pressure smoother") setup_reservoir_simulator(
                egg_case; incompatible_setup...)

            # Keep the smoother/coarsening comparison independent of the
            # Krylov method comparison above.
            variants = (
                ("CPRW", :cprw, NamedTuple()),
                ("aggregation", :cpr, (amg_type = :aggregation,)),
                ("Ruge-Stuben", :cpr, (amg_type = :ruge_stuben,)),
            )
            for (name, precond, linear_solver_arg) in variants
                @testset "$name" begin
                    setup = ka_setup(KernelAbstractions.CPU();
                        precond = precond,
                        linear_solver = :gmres,
                        linear_solver_arg = linear_solver_arg)
                    test_egg_first_step(setup)
                end
            end

            for smoother in (:ilu0, :dilu, :spai0)
                @testset "system smoother:$smoother" begin
                    setup = ka_setup(KernelAbstractions.CPU();
                        linear_solver = :gmres,
                        linear_solver_arg = (smoother_type = smoother,))
                    test_egg_first_step(setup)
                end
                @testset "AMG smoother:$smoother" begin
                    setup = ka_setup(KernelAbstractions.CPU();
                        linear_solver = :gmres,
                        linear_solver_arg = (
                            amg_type = :hmis,
                            amg_arg = (smoother_type = smoother,),
                        ))
                    test_egg_first_step(setup)
                end
            end
        end
    end
end
