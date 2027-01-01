using Test, Jutul, GeoEnergyIO, JutulDarcy
import JutulDarcy as JD

@testset "Overlapping water and gas transition zones" begin
    # Single cell tables as (s, pc), with pcow = p_w - p_o and pcog = p_g - p_o
    water = (s = [0.2, 0.4, 0.7, 1.0], pc = -[4e5, 1e5, 3e4, 0.0])
    gas = (s = [0.0, 0.4, 0.7, 0.8], pc = [0.0, 5e3, 8e3, 1e4])
    contacts = (1030.0, 1012.0)
    equil(p; kw...) = JD.determine_saturations([1001.0], contacts, reshape(p, 3, 1);
        s_min = [[0.2], [0.0], [0.0]], s_max = [[1.0], [0.8], [0.8]], pc = [water, gas], kw...)
    pw(sw) = JD.get_1d_interpolator(water.s, water.pc)(sw)
    pg(sg) = JD.get_1d_interpolator(gas.s, gas.pc)(sg)

    # The oil saturation would be negative: Water and gas must be in equilibrium
    p = [95e5, 95.5e5, 95.5e5 + 9e3]
    s, pc, phase = equil(p)
    @test sum(s) ≈ 1.0
    @test s[2] == 0.0
    @test 0.2 < s[1] < 1.0
    @test pc[3] - pc[1] ≈ p[3] - p[1] rtol = 1e-6
    @test pg(s[3]) - pw(s[1]) ≈ p[3] - p[1] rtol = 1e-6
    @test only(phase) == 3
    # Both phases give the same reference pressure
    @test p[3] - pc[3] ≈ p[1] - pc[1]

    # The cell-wise scaling is a part of the equilibrium
    scaling = reshape([2.0, 0.5], 2, 1)
    s, pc, = equil(p; pc_scaling = scaling)
    @test sum(s) ≈ 1.0
    @test 0.5*pg(s[3]) - 2.0*pw(s[1]) ≈ p[3] - p[1] rtol = 1e-6

    # Connate water when the gas-water pressure difference is above the table
    s, = equil([85e5, 95e5, 95.2e5])
    @test s ≈ [0.2, 0.0, 0.8]

    # No overlap: Nothing changes
    p = [95.0e5, 96.5e5, 96.5e5 + 5e3]
    s, = equil(p)
    @test s[3] ≈ 0.4
    @test pw(s[1]) ≈ p[1] - p[2]
    @test s[2] ≈ 1 - s[1] - s[3]

    # The constant extension of a table must not replace its first point
    f = JD.get_1d_interpolator([0.0, 0.2, 0.4, 1.0, 1.3], -[4e5, 4e5, 1e5, 0.0, 0.0])
    @test JD.invertible_capillary_table(f) == ([0.2, 0.4, 1.0], -[4e5, 1e5, 0.0])

    # A thin gas cap above a long water transition zone. The reference values
    # are from OPM Flow 2026.10 with one sample for each cell.
    data = parse_data_file(joinpath(@__DIR__, "data", "gas_cap_equil.DATA"); silent = true)
    case = setup_case_from_data_file(data, skip_forces = true, skip_wells = true)
    S = case.state0[:Reservoir][:Saturations]
    sw_ref = [0.3789, 0.3907, 0.4157, 0.4891, 0.5625, 0.6355, 0.6639, 0.6833, 0.7062, 0.7514,
        0.7966, 0.8418, 0.8870, 0.9322, 0.9774, 1.0, 1.0, 1.0, 1.0, 1.0]
    sg_ref = [0.6211, 0.6093, 0.5843, 0.5109, 0.4375, 0.3645, zeros(14)...]
    @test all(isapprox(1.0), sum(S, dims = 1))
    @test S[1, :] ≈ sw_ref atol = 5e-3
    @test S[3, :] ≈ sg_ref atol = 5e-3
    # Water saturation increases with depth, also across the gas-oil contact
    @test issorted(S[1, :])
end
