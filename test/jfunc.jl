using Test, Jutul, GeoEnergyIO, JutulDarcy
import JutulDarcy as JD

@testset "JFUNC" begin
    path = joinpath(@__DIR__, "data", "jfunc_equil.DATA")
    deck() = parse_data_file(path; silent = true)
    setup(data) = setup_case_from_data_file(data, skip_forces = true, skip_wells = true)
    md = si_unit(:milli)*si_unit(:darcy)
    scaling(case) = case.parameters[:Reservoir][:CapillaryPressureScaling]

    # Uniform column. Reference values from OPM Flow 2026.10 with one sample
    # for each cell.
    case = setup(deck())
    S = case.state0[:Reservoir][:Saturations]
    sw_ref = [0.2538, 0.2814, 0.3091, 0.3369, 0.3646, 0.3924, 0.4430, 0.4884, 0.5338, 0.5791,
        0.6245, 0.6698, 0.7355, 0.8413, 0.9471, 1.0, 1.0, 1.0, 1.0, 1.0]
    # The gas cap needs the gas-water equilibrium, test the oil zone here
    @test S[1, 7:end] ≈ sw_ref[7:end] atol = 5e-3
    @test scaling(case)[1, :] ≈ fill(0.030*sqrt(0.2/(100*md)), 20)
    @test scaling(case)[2, :] ≈ fill(0.020*sqrt(0.2/(100*md)), 20)

    # Direction, exponents and phase selection
    function jfunc_scaling(args...)
        data = deck()
        grid = data["GRID"]
        grid["PERMX"] .= 100*md
        grid["PERMY"] .= 300*md
        grid["PERMZ"] .= 10*md
        grid["JFUNC"] = Any[args...]
        return scaling(setup(data))[:, 1]
    end
    J(st, k; a = 0.5, b = 0.5) = st*0.2^a/k^b/sqrt(md)
    @test jfunc_scaling("BOTH", 0.03, 0.02, 0.5, 0.5, "XY") ≈ [J(0.03, 200), J(0.02, 200)]
    @test jfunc_scaling("BOTH", 0.03, 0.02, 0.5, 0.5, "X") ≈ [J(0.03, 100), J(0.02, 100)]
    @test jfunc_scaling("BOTH", 0.03, 0.02, 0.5, 0.5, "Y") ≈ [J(0.03, 300), J(0.02, 300)]
    @test jfunc_scaling("BOTH", 0.03, 0.02, 0.5, 0.5, "Z") ≈ [J(0.03, 10), J(0.02, 10)]
    @test jfunc_scaling("BOTH", 0.03, 0.02, 0.4, 0.6, "X") ≈ [J(0.03, 100, a = 0.4, b = 0.6), J(0.02, 100, a = 0.4, b = 0.6)]
    @test jfunc_scaling("WATER", 0.03, NaN, 0.5, 0.5, "X") ≈ [J(0.03, 100), 1.0]
    @test jfunc_scaling("GAS", NaN, 0.02, 0.5, 0.5, "X") ≈ [1.0, J(0.02, 100)]

    # The same model with the capillary pressure written in the tables
    data = deck()
    pop!(data["GRID"], "JFUNC")
    only(data["PROPS"]["SWOF"])[:, 4] .*= J(0.03, 100)
    only(data["PROPS"]["SGOF"])[:, 4] .*= J(0.02, 100)
    case_pc = setup(data)
    @test !haskey(case_pc.parameters[:Reservoir], :CapillaryPressureScaling)
    for k in (:Saturations, :Pressure)
        @test case.state0[:Reservoir][k] ≈ case_pc.state0[:Reservoir][k]
    end

    # Lower permeability holds more water at the same depth, and the initial
    # state is at rest.
    data = deck()
    data["GRID"]["PERMX"][1, 1, 1:2:end] .= 10*md
    data["GRID"]["PERMY"][1, 1, 1:2:end] .= 10*md
    tight = setup(data)
    Sw = tight.state0[:Reservoir][:Saturations][1, :]
    @test all(Sw[9:2:13] .> S[1, 9:2:13] .+ 0.05)
    @test Sw[8:2:end] ≈ S[1, 8:2:end]
    _, states = simulate_reservoir(tight, info_level = -1)
    @test states[end][:Saturations][1, 7:end] ≈ Sw[7:end] atol = 5e-3
end
