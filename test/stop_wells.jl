using Test, Jutul, GeoEnergyIO, JutulDarcy

@testset "STOP keeps the well connected to the reservoir" begin
    spe1 = read(GeoEnergyIO.test_input_file_path("SPE1", "SPE1.DATA"), String)
    schedule_start = findfirst(r"(?m)^WCONPROD", spe1)
    header = spe1[1:first(schedule_start)-1]
    # One day of production, then close the producer for two days
    function spe1_case(closure; reopen = "")
        deck = """
            WCONPROD
            'PROD' 'OPEN' 'ORAT' 20000 4* 1000 /
            /
            WCONINJE
            'INJ' 'GAS' 'OPEN' 'RATE' 100000 1* 9014 /
            /
            TSTEP
            0.5 0.5 /
            $closure
            TSTEP
            1.0 1.0 /
            $reopen
            END
            """
        return mktempdir() do dir
            path = joinpath(dir, "STOP.DATA")
            write(path, header*deck)
            setup_case_from_data_file(path, parse_arg = (silent = true, ))
        end
    end
    control(case, step, w = :PROD) = case.forces[step][:Facility].control[w]
    is_open(case, step, w = :PROD) = isnothing(case.forces[step][w].mask) || any(>(0), case.forces[step][w].mask.values)
    bhp(case) = simulate_reservoir(case, info_level = -1).wells[:PROD][:bhp]

    stop = spe1_case("WCONPROD\n'PROD' 'STOP' 'ORAT' 20000 4* 1000 /\n/")
    @test control(stop, 1).target isa SurfaceOilRateTarget
    @test control(stop, 3) isa ProducerControl
    @test JutulDarcy.is_zero_rate_control(control(stop, 3))
    @test is_open(stop, 3)
    p_stop = bhp(stop)
    # The pressure builds up after the well is closed
    @test p_stop[3] > p_stop[2] + 5e5
    # Same as an open well with zero rate
    zero_rate = spe1_case("WCONPROD\n'PROD' 'OPEN' 'ORAT' 0 4* 1000 /\n/")
    @test p_stop ≈ bhp(zero_rate)

    # WELOPEN with STOP, and then OPEN with the earlier target
    welopen = spe1_case("WELOPEN\n'PROD' 'STOP' /\n/", reopen = "WELOPEN\n'PROD' 'OPEN' /\n/\nTSTEP\n1.0 /")
    @test JutulDarcy.is_zero_rate_control(control(welopen, 3))
    @test is_open(welopen, 3)
    @test control(welopen, 5).target == control(welopen, 1).target

    # A stopped injector remains an injector
    inj = spe1_case("WELOPEN\n'INJ' 'STOP' /\n/")
    @test control(inj, 3, :INJ) isa InjectorControl
    @test JutulDarcy.is_zero_rate_control(control(inj, 3, :INJ))
    @test control(inj, 3, :INJ).injection_mixture == control(inj, 1, :INJ).injection_mixture

    # SHUT isolates the well from the reservoir, as before
    shut = spe1_case("WCONPROD\n'PROD' 'SHUT' 'ORAT' 20000 4* 1000 /\n/")
    @test control(shut, 3) isa DisabledControl
    @test !is_open(shut, 3)
end
