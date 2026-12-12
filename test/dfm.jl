using Jutul, JutulDarcy, Test, LinearAlgebra
using MultiComponentFlash
import Jutul.CutCellMeshes: PlaneCut, cut_mesh

Darcy = si_unit(:darcy)
bar   = si_unit(:bar)
meter = si_unit(:meter)
kg    = si_unit(:kilogram)
year  = si_unit(:year)

## ── Helper: build a simple fractured domain ─────────────────────────────
#  Returns (matrix, fractures, fracture_mesh, matrix_mesh) for a unit cube
#  with a single fracture at x = L/2.
function setup_simple_dfm(;
        n = (3, 3, 3),
        L = (1.0, 1.0, 1.0),
        matrix_permeability = 1e-2Darcy,
        matrix_porosity     = 0.1,
        fracture_aperture   = 1e-3meter,
        fracture_porosity   = 0.5,
        intersection_strategy = :star_delta,
    )
    dims = n isa Integer ? (n, n, n) : Tuple(n)
    Lxyz = L isa Number ? (L, L, L) : Tuple(L)

    mesh = UnstructuredMesh(CartesianMesh(dims, Lxyz))
    ijk0 = reinterpret(reshape, Int,
        map(c -> cell_ijk(mesh, c), 1:number_of_cells(mesh)))

    cuts = [Jutul.PlaneCut(
        [Lxyz[1] / 2, 0.0, 0.0],
        [1.0, 0.0, 0.0],
    )]
    cut, info = Jutul.cut_mesh(mesh, cuts; extra_out = true)
    ijk = ijk0[:, info[:cell_index]]

    fracture_faces = findall(info[:face_index] .== 0)
    @assert !isempty(fracture_faces) "No fracture faces found after cut"

    fracture_mesh = Jutul.EmbeddedMesh(cut, fracture_faces;
        intersection_strategy = intersection_strategy)

    matrix = reservoir_domain(cut;
        permeability = matrix_permeability,
        porosity     = matrix_porosity,
    )

    fractures = JutulDarcy.fracture_domain(fracture_mesh, matrix;
        aperture = fracture_aperture,
        porosity = fracture_porosity,
    )

    return (; matrix, fractures, fracture_mesh, cut, ijk)
end

## ── Helper: build a cross-shaped fracture network (fractures at x=L/2 and y=L/2) ─
function setup_cross_dfm(;
        n = (3, 3, 3),
        L = (1.0, 1.0, 1.0),
        matrix_permeability = 1e-2Darcy,
        matrix_porosity     = 0.1,
        fracture_aperture   = 1e-3meter,
        fracture_porosity   = 0.5,
        intersection_strategy = :star_delta,
    )
    dims = n isa Integer ? (n, n, n) : Tuple(n)
    Lxyz = L isa Number ? (L, L, L) : Tuple(L)

    mesh = UnstructuredMesh(CartesianMesh(dims, Lxyz))

    cuts = [
        Jutul.PlaneCut([Lxyz[1] / 2, 0.0, 0.0], [1.0, 0.0, 0.0]),
        Jutul.PlaneCut([0.0, Lxyz[2] / 2, 0.0], [0.0, 1.0, 0.0]),
    ]
    cut, info = Jutul.cut_mesh(mesh, cuts; extra_out = true)
    fracture_faces = findall(info[:face_index] .== 0)

    fracture_mesh = Jutul.EmbeddedMesh(cut, fracture_faces;
        intersection_strategy = intersection_strategy)

    matrix = reservoir_domain(cut;
        permeability = matrix_permeability,
        porosity     = matrix_porosity,
    )
    fractures = JutulDarcy.fracture_domain(fracture_mesh, matrix;
        aperture = fracture_aperture,
        porosity = fracture_porosity,
    )

    return (; matrix, fractures, fracture_mesh, cut)
end

## ── Helper: build FD + DFM case pair for validation ─────────────────────
#  Creates a fractured cube with a single fracture at x = L/2 and wells in
#  opposing corners. Returns ready-to-simulate JutulCase objects for both
#  full-dimensional (FD) and discrete fracture model (DFM) approaches.
function setup_fractured_cube_test(;
        n = (5, 5, 3),
        L = (10.0, 10.0, 3.0),
        matrix_permeability = 1e-2Darcy,
        matrix_porosity = 0.05,
        fracture_aperture = 1e-4,
        fracture_porosity = 0.5,
        pv_frac = 0.5,
        nstep = 20,
        total_time = 0.1year,
        fluid_model = :two_phase,
        temperature = convert_to_si(90.0, :Celsius),
        injection_temperature = convert_to_si(10.0, :Celsius),
    )
    dims0 = n isa Integer ? (n, n, n) : Tuple(n)
    Lxyz  = L isa Number  ? (L, L, L) : Tuple(L)

    ## ── Full-dimensional (FD) mesh ──────────────────────────────────
    fd_axis_widths = ntuple(3) do d
        nd = dims0[d]; Ld = Lxyz[d]
        xc = collect(range(0.0, Ld; length = nd + 1))
        xf = Ld / 2
        x = sort(vcat(xc, xf .- fracture_aperture / 2, xf .+ fracture_aperture / 2))
        x = unique(filter(xi -> 0.0 <= xi <= Ld, x))
        diff(x)
    end
    fd_cart_dims = map(length, fd_axis_widths)

    fd_mesh = UnstructuredMesh(CartesianMesh(fd_cart_dims, fd_axis_widths))
    fd_ijk = reinterpret(reshape, Int,
        map(c -> cell_ijk(fd_mesh, c), 1:number_of_cells(fd_mesh)))

    fd_matrix = reservoir_domain(fd_mesh;
        permeability = matrix_permeability, porosity = matrix_porosity)
    is_frac = [any(isapprox.(cell_dims(fd_mesh, c), fracture_aperture; rtol = 1e-2))
               for c in 1:number_of_cells(fd_mesh)]
    fd_matrix[:permeability][is_frac] .= fracture_aperture^2 / 12
    fd_matrix[:porosity][is_frac] .= fracture_porosity

    radius = 0.1
    fd_inj = setup_well(fd_matrix,
        findall(fd_ijk[1, :] .== 1 .&& fd_ijk[2, :] .== 1);
        name = :Injector, simple_well = false, dir = :z, radius = radius)
    fd_prod = setup_well(fd_matrix,
        findall(fd_ijk[1, :] .== maximum(fd_ijk[1, :]) .&& fd_ijk[2, :] .== maximum(fd_ijk[2, :]));
        name = :Producer, simple_well = false, dir = :z, radius = radius)
    fd_pv = sum(pore_volume(fd_matrix))

    ## ── Lower-dimensional (DFM) mesh ────────────────────────────────
    ld_mesh = UnstructuredMesh(CartesianMesh(dims0, Lxyz))
    ld_ijk = reinterpret(reshape, Int,
        map(c -> cell_ijk(ld_mesh, c), 1:number_of_cells(ld_mesh)))

    cuts = [
        PlaneCut([Lxyz[1] / 2, 0.0, 0.0], [1.0, 0.0, 0.0])
        PlaneCut([0.0, Lxyz[2] / 2, 0.0], [0.0, 1.0, 0.0])
        PlaneCut([0.0, 0.0, Lxyz[3] / 2], [0.0, 0.0, 1.0])
        ]
    ld_cut_mesh, info = cut_mesh(ld_mesh, cuts; extra_out = true)
    fracture_faces = findall(info[:face_index] .== 0)
    fracture_mesh = Jutul.EmbeddedMesh(ld_cut_mesh, fracture_faces;
        intersection_strategy = :keep)
    ld_matrix = reservoir_domain(ld_cut_mesh;
        permeability = matrix_permeability, porosity = matrix_porosity)
    ld_fractures = JutulDarcy.fracture_domain(fracture_mesh, ld_matrix;
        aperture = fracture_aperture, porosity = fracture_porosity)
    ijk = ld_ijk[:, info[:cell_index]]

    function sorted_well_cells(domain, ijk, d1_val, d2_val)
        cells = findall(ijk[1, :] .== d1_val .&& ijk[2, :] .== d2_val)
        x = domain[:cell_centroids][:, cells]
        cells[sortperm(vec(sum(x .^ 2; dims = 1)))]
    end

    inj_cells = sorted_well_cells(ld_matrix, ijk, 1, 1)
    ld_inj = setup_well(ld_matrix, inj_cells;
        name = :Injector, dir = :z, radius = radius, simple_well = false)
    prod_cells = sorted_well_cells(ld_matrix, ijk, maximum(ijk[1, :]), maximum(ijk[2, :]))
    ld_prod = setup_well(ld_matrix, prod_cells;
        name = :Producer, dir = :z, radius = radius, simple_well = false)
    ld_pv = sum(pore_volume(ld_matrix)) + sum(pore_volume(ld_fractures))

    ## ── Fluid model & cases ─────────────────────────────────────────
    thermal = false
    secondary = NamedTuple()
    bhp = 10.0bar
    if fluid_model == :two_phase
        rho = (800.0kg / meter^3, 1000.0kg / meter^3)
        system = ImmiscibleSystem((AqueousPhase(), LiquidPhase());
            reference_densities = rho)
        init = Dict(:Pressure => 50bar, :Saturations => [0.0, 1.0])
        mix = [1.0, 0.0]
        rho_inj = rho[1]
    elseif fluid_model == :geothermal
        rho = (1000.0kg / meter^3,)
        system = :geothermal
        init = Dict(:Pressure => 50bar, :Temperature => temperature)
        mix = [1.0]
        rho_inj = rho[1]
        thermal = true
    elseif fluid_model == :blackoil
        # Gas injection into undersaturated oil with SPE1 PVT, producing
        # below the bubble point so that gas also comes out of solution
        pvt = JutulDarcy.blackoil_bench_pvt(:spe1)
        rho = Tuple(pvt[:rhoS])
        rs_max = JutulDarcy.saturated_table(pvt[:pvt][2].tab[1])
        system = StandardBlackOilSystem(rs_max = rs_max,
            phases = (AqueousPhase(), LiquidPhase(), VaporPhase()),
            reference_densities = rho)
        secondary = (
            ShrinkageFactors = JutulDarcy.DeckShrinkageFactors(pvt[:pvt]),
            PhaseViscosities = JutulDarcy.DeckPhaseViscosities(pvt[:pvt]),
            PhaseMassDensities = JutulDarcy.DeckPhaseMassDensities(pvt[:pvt]),
        )
        p0 = 150bar
        sw0 = 0.1
        bo = BlackOilX(system, p0; sw = sw0, sg = 0.0, rs = 0.8*rs_max(p0))
        init = Dict(:Pressure => p0, :ImmiscibleSaturation => sw0,
            :BlackOilUnknown => bo)
        mix = [0.0, 0.0, 1.0]
        rho_inj = rho[3]
        bhp = 100.0bar
    elseif fluid_model == :compositional
        # CO2 injection into a two-phase hydrocarbon mixture
        co2 = MolecularProperty(0.0440, 7.38e6, 304.1, 9.412e-5, 0.224)
        c1 = MolecularProperty(0.0160, 4.60e6, 190.6, 9.863e-5, 0.011)
        c10 = MolecularProperty(0.1420, 2.10e6, 617.7, 6.098e-4, 0.488)
        mixture = MultiComponentMixture([co2, c1, c10], names = ["CO2", "C1", "C10"])
        eos = GenericCubicEOS(mixture, PengRobinson())
        system = MultiPhaseCompositionalSystemLV(eos, (LiquidPhase(), VaporPhase()))
        init = Dict(:Pressure => 100bar, :OverallMoleFractions => [0.05, 0.45, 0.50])
        mix = [1.0, 0.0, 0.0]
        rho_inj = 1.8kg / meter^3
        bhp = 80.0bar
    end

    function make_case(matrix, wells, fractures, pv)
        if isnothing(fractures)
            model = setup_reservoir_model(matrix, system;
                thermal = thermal, wells = wells)
        else
            model = JutulDarcy.setup_fractured_reservoir_model(
                matrix, fractures, system;
                wells = wells, thermal = thermal)
        end
        if !isempty(secondary)
            for (k, submodel) in pairs(model.models)
                if JutulDarcy.model_or_domain_is_well(submodel) || k == :Reservoir || k == :Fractures
                    set_secondary_variables!(submodel; secondary...)
                end
            end
        end
        dt = fill(total_time / nstep, nstep)
        rate = pv_frac * pv / sum(dt)
        inj_kwargs = Dict{Symbol, Any}(:density => rho_inj)
        if thermal
            inj_kwargs[:temperature] = injection_temperature
        end
        ctrl_inj = InjectorControl(TotalRateTarget(rate), mix; inj_kwargs...)
        ctrl_prod = ProducerControl(BottomHolePressureTarget(bhp))
        control = Dict(:Injector => ctrl_inj, :Producer => ctrl_prod)
        forces = setup_reservoir_forces(model; control = control)
        state0 = setup_reservoir_state(model; init...)
        return JutulCase(model, dt, forces; state0 = state0)
    end

    case_fd  = make_case(fd_matrix, [fd_inj, fd_prod], nothing, fd_pv)
    case_dfm = make_case(ld_matrix, [ld_inj, ld_prod], ld_fractures, ld_pv)

    return (case_fd = case_fd, case_dfm = case_dfm,
            dfm_domain = ld_matrix, dfm_fractures = ld_fractures,
            fd_domain = fd_matrix)
end

## ── Mapping helpers (from dfm_validation.jl) ────────────────────────────
function map_dfm_to_fd(fd_domain, dfm_domain, dfm_fractures)
    x_fd = fd_domain[:cell_centroids]
    nearest(x) = last(findmin(vec(sum((x .- x_fd) .^ 2; dims = 1))))
    ld2fd_m = [nearest(c) for c in eachcol(dfm_domain[:cell_centroids])]
    ld2fd_f = [nearest(c) for c in eachcol(dfm_fractures[:cell_centroids])]
    return ld2fd_m, ld2fd_f
end

function reconstruct_full_state(state_m, state_f, state_fd, ld2fd_m, ld2fd_f)
    full = deepcopy(state_fd)
    nc = length(state_m[:Pressure])
    for k in keys(state_m)
        haskey(full, k) || continue
        v, vm, vf = full[k], state_m[k], state_f[k]
        if vm isa Vector && length(vm) == nc
            v[ld2fd_m] .= vm
            v[ld2fd_f] .= vf
        elseif vm isa AbstractArray && size(vm, 2) == nc
            v[:, ld2fd_m] .= vm
            v[:, ld2fd_f] .= vf
        end
        full[k] = v
    end
    return full
end

## ── Helper: simulate FD and DFM cases and map the final DFM state to FD ──
function simulate_fd_and_dfm(setup, sim_args)
    res_fd  = simulate_reservoir(setup.case_fd;  sim_args...)
    res_dfm = simulate_reservoir(setup.case_dfm; sim_args...)
    ld2fd_m, ld2fd_f = map_dfm_to_fd(setup.fd_domain, setup.dfm_domain, setup.dfm_fractures)
    states_fd  = map(s -> s[:Reservoir], res_fd.result.states)
    states_dfm = map(s -> s[:Reservoir], res_dfm.result.states)
    states_frac = map(s -> s[:Fractures], res_dfm.result.states)
    n = min(length(states_fd), length(states_dfm))
    state_fd = states_fd[n]
    state_dfm = reconstruct_full_state(states_dfm[n], states_frac[n], state_fd, ld2fd_m, ld2fd_f)
    return (state_fd = state_fd, state_dfm = state_dfm, state_frac = states_frac[n],
        nstep_fd = length(states_fd), nstep_dfm = length(states_dfm))
end

rms_difference(a, b) = sqrt(sum((a .- b) .^ 2) / length(a))
relative_rms_difference(a, b) = sqrt(sum(((a .- b) ./ a) .^ 2) / length(a))

## ═══════════════════════════════════════════════════════════════════════
@testset "DFM" begin

    @testset "fracture_domain (standalone)" begin
        d = setup_simple_dfm()
        fmesh = d.fracture_mesh
        nc = number_of_cells(fmesh)

        # Basic domain - no matrix connection
        fd = JutulDarcy.fracture_domain(fmesh; aperture = 1e-3meter, porosity = 0.5)
        @test fd isa DataDomain
        @test haskey(fd, :permeability)
        @test haskey(fd, :aperture)
        @test haskey(fd, :volumes)
        @test haskey(fd, :areas)

        # Cubic law: k = a^2/12
        a = 1e-3
        expected_perm = a^2 / 12
        @test all(fd[:permeability] .≈ expected_perm)
        @test all(fd[:aperture] .≈ a)

        # Volumes should be surface area * aperture
        geo = tpfv_geometry(fmesh)
        @test all(fd[:volumes][1:nc] .> 0)
    end

    @testset "fracture_domain input validation" begin
        d = setup_simple_dfm()
        fmesh = d.fracture_mesh

        @test_throws ArgumentError JutulDarcy.fracture_domain(fmesh; aperture = NaN)
        @test_throws ArgumentError JutulDarcy.fracture_domain(fmesh; aperture = -1.0)
        @test_throws ArgumentError JutulDarcy.fracture_domain(fmesh; hydraulic_aperture = Inf)
        @test_throws ArgumentError JutulDarcy.fracture_domain(fmesh; hydraulic_aperture = -0.1)
    end

    @testset "fracture_domain (with matrix connection)" begin
        d = setup_simple_dfm()
        fractures = d.fractures
        fmc = JutulDarcy.FractureMatrixConnection()

        # Should have FractureMatrixConnection entity
        @test haskey(fractures.entities, fmc)
        n_conn = count_entities(fractures, fmc)
        @test n_conn > 0

        # Should have matrix connection data
        @test haskey(fractures, :connection_cells)
        @test haskey(fractures, :matrix_faces)
        @test haskey(fractures, :matrix_cells)
        @test haskey(fractures, :matrix_cell_centroids)
        @test haskey(fractures, :matrix_permeability)
        @test haskey(fractures, :matrix_porosity)
        @test haskey(fractures, :cell_normals)

        conn_cells = fractures[:connection_cells, fmc]
        matrix_faces = fractures[:matrix_faces, fmc]
        matrix_cells = fractures[:matrix_cells, fmc]

        # Connection arrays should have consistent lengths
        @test length(conn_cells) == n_conn
        @test length(matrix_faces) == n_conn
        @test length(matrix_cells) == n_conn

        # Cell normals should be unit vectors for non-intersection cells
        cn = fractures[:cell_normals, Cells()]
        for c in conn_cells
            n = cn[:, c]
            @test norm(n) ≈ 1.0
        end
    end

    @testset "fracture_domain (cross-shaped, intersections)" begin
        d = setup_cross_dfm(intersection_strategy = :star_delta)
        fractures = d.fractures
        fmesh = d.fracture_mesh

        # Should have intersection neighbors
        @test !isempty(fmesh.intersection_neighbors)

        # Connection cells should exclude intersection cells
        fmc = JutulDarcy.FractureMatrixConnection()
        conn_cells = fractures[:connection_cells, fmc]
        if hasproperty(fmesh, :intersection_cells)
            for c in conn_cells
                @test !(c in fmesh.intersection_cells)
            end
        end
    end

    @testset "matrix_fracture_connection_conductivity" begin
        d = setup_simple_dfm()
        fractures = d.fractures

        T = JutulDarcy.matrix_fracture_connection_conductivity(fractures, :permeability)
        @test length(T) > 0
        @test all(T .> 0)
        @test all(isfinite, T)

        T_rock = JutulDarcy.matrix_fracture_connection_conductivity(fractures, :rock_thermal_conductivity)
        @test length(T_rock) == length(T)
        @test all(T_rock .>= 0)
        @test all(isfinite, T_rock)

        T_fluid = JutulDarcy.matrix_fracture_connection_conductivity(fractures, :fluid_thermal_conductivity)
        @test length(T_fluid) == length(T)
        @test all(T_fluid .>= 0)
        @test all(isfinite, T_fluid)
    end

    @testset "matrix_fracture_connection_conductivity (direct)" begin
        # Simple geometry: fracture at x = 0.5, matrix cell center at x = 0.75
        aperture = 1e-3
        area = 1.0
        normal = [1.0, 0.0, 0.0]
        xf = [0.5, 0.5, 0.5]
        xm = [0.75, 0.5, 0.5]
        Kf = 1e-6
        Km = 1e-12

        T = JutulDarcy.matrix_fracture_connection_conductivity(
            aperture, area, normal, xf, xm, Kf, Km)
        @test T > 0
        @test isfinite(T)

        # Symmetry: swapping fracture/matrix permeability should change T
        T_swap = JutulDarcy.matrix_fracture_connection_conductivity(
            aperture, area, normal, xf, xm, Km, Kf)
        @test T_swap > 0
        @test T_swap != T

        # Doubling aperture should change transmissibility
        T_2a = JutulDarcy.matrix_fracture_connection_conductivity(
            2 * aperture, area, normal, xf, xm, Kf, Km)
        @test T_2a != T
    end

    @testset "matrix_fracture_connection_conductivity (tensor permeability)" begin
        # The fracture at x = L/2 has normal x and the matrix-fracture
        # connections run along x, so only K_xx of a diagonal tensor enters
        d = setup_simple_dfm()
        nc = number_of_cells(d.cut)
        kx, ky, kz = 1e-2Darcy, 5e-2Darcy, 2e-3Darcy
        K = repeat([kx, ky, kz], 1, nc)
        matrix = reservoir_domain(d.cut; permeability = K, porosity = 0.1)
        fractures = JutulDarcy.fracture_domain(d.fracture_mesh, matrix;
            aperture = 1e-3meter, porosity = 0.5)
        fmc = JutulDarcy.FractureMatrixConnection()
        mc = fractures[:matrix_cells, fmc]
        @test fractures[:matrix_permeability, fmc] == K[:, mc]

        matrix_iso = reservoir_domain(d.cut; permeability = kx, porosity = 0.1)
        fractures_iso = JutulDarcy.fracture_domain(d.fracture_mesh, matrix_iso;
            aperture = 1e-3meter, porosity = 0.5)
        T = JutulDarcy.matrix_fracture_connection_conductivity(fractures, :permeability)
        T_iso = JutulDarcy.matrix_fracture_connection_conductivity(fractures_iso, :permeability)
        @test T ≈ T_iso
    end

    @testset "setup_fractured_reservoir_model (immiscible, no wells)" begin
        d = setup_simple_dfm()
        sys = ImmiscibleSystem((AqueousPhase(), LiquidPhase()))

        model = JutulDarcy.setup_fractured_reservoir_model(d.matrix, d.fractures, sys)

        @test model isa Jutul.MultiModel
        @test haskey(model.models, :Reservoir)
        @test haskey(model.models, :Fractures)

        # Should have cross-terms
        @test !isempty(model.cross_terms)

        # At least one MatrixFromFractureFlowCT
        has_flow_ct = any(ct -> ct.cross_term isa JutulDarcy.MatrixFromFractureFlowCT, model.cross_terms)
        @test has_flow_ct

        # Fracture model should use DFM transmissibilities
        frac_model = model.models[:Fractures]
        params = Jutul.get_parameters(frac_model)
        @test haskey(params, :Transmissibilities)
        @test params[:Transmissibilities] isa JutulDarcy.TransmissibilitiesDFM
    end

    @testset "setup_fractured_reservoir_model (geothermal, no wells)" begin
        d = setup_simple_dfm()
        sys = :geothermal

        model = JutulDarcy.setup_fractured_reservoir_model(d.matrix, d.fractures, sys;
            thermal = true)

        @test model isa Jutul.MultiModel
        @test haskey(model.models, :Reservoir)
        @test haskey(model.models, :Fractures)

        # Should have thermal cross-terms
        has_thermal_ct = any(ct -> ct.cross_term isa JutulDarcy.MatrixFromFractureThermalCT, model.cross_terms)
        @test has_thermal_ct

        has_flow_ct = any(ct -> ct.cross_term isa JutulDarcy.MatrixFromFractureFlowCT, model.cross_terms)
        @test has_flow_ct

        # Fracture model should use DFM transmissibilities and thermal conductivities
        frac_model = model.models[:Fractures]
        params = Jutul.get_parameters(frac_model)
        @test haskey(params, :Transmissibilities)
        @test params[:Transmissibilities] isa JutulDarcy.TransmissibilitiesDFM
        @test haskey(params, :RockThermalConductivities)
        @test params[:RockThermalConductivities] isa JutulDarcy.RockThermalConductivitiesDFM
        @test haskey(params, :FluidThermalConductivities)
        @test params[:FluidThermalConductivities] isa JutulDarcy.FluidThermalConductivitiesDFM
    end

    @testset "block_fracture_face_connections!" begin
        d = setup_simple_dfm()
        model = JutulDarcy.setup_fractured_reservoir_model(d.matrix, d.fractures, :geothermal;
            thermal = true)
        matrix_model = model.models[:Reservoir]
        matrix_domain = matrix_model.data_domain

        fmc = JutulDarcy.FractureMatrixConnection()
        matrix_faces = unique(d.fractures[:matrix_faces, fmc])
        all_faces = 1:number_of_faces(matrix_domain)
        non_frac = setdiff(all_faces, matrix_faces)

        # The faces are blocked by a multiplier, not by stored face values
        @test !haskey(matrix_domain, :transmissibilities, Faces())
        @test !haskey(matrix_domain, :rock_thermal_conductivities, Faces())
        m = matrix_domain[:fracture_face_multiplier, Faces()]
        @test all(m[matrix_faces] .== 0.0)
        @test all(m[non_frac] .== 1.0)

        # Zero transmissibilities and conductivities on the fracture faces,
        # the values from the cells elsewhere
        prm = setup_parameters(matrix_model)
        T = prm[:Transmissibilities]
        Λr = prm[:RockThermalConductivities]
        Λf = prm[:FluidThermalConductivities]
        @test all(T[matrix_faces] .== 0.0)
        @test all(Λr[matrix_faces] .== 0.0)
        @test all(Λf[:, matrix_faces] .== 0.0)
        @test T[non_frac] ≈ JutulDarcy.reservoir_transmissibility(matrix_domain)[non_frac]
        @test Λr[non_frac] ≈ JutulDarcy.reservoir_conductivity(matrix_domain)[non_frac]
        @test any(T[non_frac] .> 0)
    end

    @testset "matrix gradients with respect to the data domain" begin
        # The face transmissibilities and conductivities are homogeneous of
        # degree one in the cell values, so sum(dT/dK .* K) = sum(T)
        d = setup_simple_dfm()
        model = JutulDarcy.setup_fractured_reservoir_model(d.matrix, d.fractures, :geothermal;
            thermal = true)
        matrix_model = model.models[:Reservoir]
        matrix_domain = matrix_model.data_domain
        prm = setup_parameters(matrix_model)
        dp_dd = Jutul.parameters_jacobian_wrt_data_domain(matrix_model; copy = true)
        for (pname, dname) in [(:Transmissibilities, :permeability),
                               (:RockThermalConductivities, :rock_thermal_conductivity)]
            g = Dict(k => k == pname ? ones(size(v)) : zeros(size(v)) for (k, v) in prm)
            gd = Jutul.data_domain_to_parameters_gradient(matrix_model, g; dp_dd = dp_dd)
            v = matrix_domain[dname]
            @test sum(gd[dname] .* v) ≈ sum(prm[pname]) rtol = 1e-10
        end
    end

    @testset "adjust_matrix_cell_volumes!" begin
        d = setup_simple_dfm()
        sys = ImmiscibleSystem((AqueousPhase(), LiquidPhase()))

        # Get volumes before and after adjustment
        original_volumes = copy(d.matrix[:volumes, Cells()])
        model = JutulDarcy.setup_fractured_reservoir_model(d.matrix, d.fractures, sys)
        adjusted_volumes = model.models[:Reservoir].data_domain[:volumes, Cells()]

        fmc = JutulDarcy.FractureMatrixConnection()
        matrix_cells = d.fractures[:matrix_cells, fmc]
        affected = unique(matrix_cells)

        # Affected cells should have reduced volumes
        for c in affected
            @test adjusted_volumes[c] < original_volumes[c]
        end

        # Unaffected cells should keep original volumes
        unaffected = setdiff(1:length(original_volumes), affected)
        for c in unaffected
            @test adjusted_volumes[c] ≈ original_volumes[c]
        end
    end

    @testset "setup_fractured_reservoir_model (with wells)" begin
        d = setup_simple_dfm(n = (3, 3, 3), L = (3.0, 3.0, 3.0))
        matrix = d.matrix
        cut = d.cut

        # ijk = reinterpret(reshape, Int,
        #     map(c -> cell_ijk(cut, c), 1:number_of_cells(cut)))
        ijk = d.ijk

        inj_cells = findall(ijk[1, :] .== 1 .&& ijk[2, :] .== 1)
        prod_cells = findall(ijk[1, :] .== maximum(ijk[1, :]) .&& ijk[2, :] .== maximum(ijk[2, :]))

        inj = setup_well(matrix, inj_cells; name = :Injector, simple_well = false)
        prod = setup_well(matrix, prod_cells; name = :Producer, simple_well = false)

        sys = ImmiscibleSystem((AqueousPhase(), LiquidPhase()))
        model = JutulDarcy.setup_fractured_reservoir_model(
            d.matrix, d.fractures, sys; wells = [inj, prod])

        @test haskey(model.models, :Injector)
        @test haskey(model.models, :Producer)
        @test haskey(model.models, :Reservoir)
        @test haskey(model.models, :Fractures)
    end

    @testset "immiscible simulation runs" begin
        setup = setup_fractured_cube_test(fluid_model = :two_phase)

        sim_args = (info_level = -1, max_nonlinear_iterations = 15, max_timestep_cuts = 25, linear_solver = :bicgstab)
        res_fd  = simulate_reservoir(setup.case_fd;  sim_args...)
        res_dfm = simulate_reservoir(setup.case_dfm; sim_args...)

        @test length(res_fd.result.states) > 0
        @test length(res_dfm.result.states) > 0

        # Map DFM cells to FD cells and reconstruct full state for comparison
        ld2fd_m, ld2fd_f = map_dfm_to_fd(setup.fd_domain, setup.dfm_domain, setup.dfm_fractures)

        states_fd  = map(s -> s[:Reservoir], res_fd.result.states)
        states_dfm = map(s -> s[:Reservoir], res_dfm.result.states)
        states_frac = map(s -> s[:Fractures], res_dfm.result.states)

        nstates = min(length(states_fd), length(states_dfm))
        states_recon = [
            reconstruct_full_state(states_dfm[i], states_frac[i], states_fd[i], ld2fd_m, ld2fd_f)
            for i in 1:nstates
        ]

        # Compare final-step saturation: RMS difference should be small
        S_fd  = states_fd[nstates][:Saturations]
        S_dfm = states_recon[nstates][:Saturations]
        rms_sat = sqrt(sum((S_fd .- S_dfm) .^ 2) / length(S_fd))
        @test rms_sat < 1e-3

        # Compare final-step pressure: relative RMS should be small
        p_fd  = states_fd[nstates][:Pressure]
        p_dfm = states_recon[nstates][:Pressure]
        rms_p = sqrt(sum(((p_fd .- p_dfm) ./ p_fd) .^ 2) / length(p_fd))
        @test rms_p < 1e-3
    end

    @testset "geothermal simulation runs" begin
        setup = setup_fractured_cube_test(
            fluid_model = :geothermal,
            pv_frac = 5.0,
        )

        # This compares temperature more closely than the default nonlinear
        # convergence tolerances guarantee. Also limit the time-step so that
        # differences in adaptive time-stepping between the two models do not
        # dominate the temperature comparison.
        sim_args = (info_level = -1, initial_dt = 5.0,
            tol_cnv = 1e-5, tol_cnve = 1e-6, linear_solver = :bicgstab,
            max_timestep = setup.case_fd.dt[1]/4)
        _, cfg = setup_reservoir_simulator(setup.case_dfm; sim_args...)
        @test cfg[:tolerances][:Reservoir][:energy_conservation].CNV == sim_args.tol_cnve
        res_fd  = simulate_reservoir(setup.case_fd;  sim_args...)
        res_dfm = simulate_reservoir(setup.case_dfm; sim_args...)

        @test length(res_fd.result.states) > 0
        @test length(res_dfm.result.states) > 0

        # Map DFM cells to FD cells and reconstruct full state for comparison
        ld2fd_m, ld2fd_f = map_dfm_to_fd(setup.fd_domain, setup.dfm_domain, setup.dfm_fractures)

        states_fd  = map(s -> s[:Reservoir], res_fd.result.states)
        states_dfm = map(s -> s[:Reservoir], res_dfm.result.states)
        states_frac = map(s -> s[:Fractures], res_dfm.result.states)

        nstates = min(length(states_fd), length(states_dfm))
        states_recon = [
            reconstruct_full_state(states_dfm[i], states_frac[i], states_fd[i], ld2fd_m, ld2fd_f)
            for i in 1:nstates
        ]

        # Compare final-step temperature: RMS difference should be small (in Kelvin)
        T_fd  = states_fd[nstates][:Temperature]
        T_dfm = states_recon[nstates][:Temperature]
        rms_T = sqrt(sum((T_fd .- T_dfm) .^ 2) / length(T_fd))
        @test rms_T < 7e-2 # within 0.07 K

        # Compare final-step pressure: relative RMS should be small
        p_fd  = states_fd[nstates][:Pressure]
        p_dfm = states_recon[nstates][:Pressure]
        rms_p = sqrt(sum(((p_fd .- p_dfm) ./ p_fd) .^ 2) / length(p_fd))
        @test rms_p < 1e-3
    end

    @testset "black-oil simulation runs" begin
        # Gas injection with dissolved gas: three phases with phase changes in
        # both the matrix and the fractures
        setup = setup_fractured_cube_test(fluid_model = :blackoil, pv_frac = 20.0)
        sim_args = (info_level = -1, max_nonlinear_iterations = 15, max_timestep_cuts = 25, linear_solver = :bicgstab)
        r = simulate_fd_and_dfm(setup, sim_args)
        @test r.nstep_fd == r.nstep_dfm == 20
        # Gas reaches the fractures
        @test maximum(r.state_frac[:Saturations][3, :]) > 0.5
        @test rms_difference(r.state_fd[:Saturations], r.state_dfm[:Saturations]) < 5e-3
        @test relative_rms_difference(r.state_fd[:Rs], r.state_dfm[:Rs]) < 1e-4
        @test relative_rms_difference(r.state_fd[:Pressure], r.state_dfm[:Pressure]) < 1e-3
    end

    @testset "compositional simulation runs" begin
        # CO2 injection into a two-phase hydrocarbon mixture
        setup = setup_fractured_cube_test(fluid_model = :compositional, pv_frac = 20.0)
        sim_args = (info_level = -1, max_nonlinear_iterations = 15, max_timestep_cuts = 25, linear_solver = :bicgstab)
        r = simulate_fd_and_dfm(setup, sim_args)
        @test r.nstep_fd == r.nstep_dfm == 20
        # Both phases are present in the fractures
        sv = r.state_frac[:Saturations][2, :]
        @test any(s -> 0.0 < s < 1.0, sv)
        @test rms_difference(r.state_fd[:OverallMoleFractions], r.state_dfm[:OverallMoleFractions]) < 2e-3
        @test rms_difference(r.state_fd[:Saturations], r.state_dfm[:Saturations]) < 2e-3
        @test relative_rms_difference(r.state_fd[:Pressure], r.state_dfm[:Pressure]) < 1e-3
    end

    @testset "fracture-matrix two-point connection" begin
        # Matrix cell 2 (left, matrix state) connected to fracture cell 3
        # (right, fracture state)
        mc, fc = [2], [3]
        state_m = (Pressure = [1.0, 2.0], Saturations = [0.1 0.2; 0.9 0.8],
            PhaseMassDensities = [1000.0 1010.0; 700.0 710.0],
            PhaseMobilities = [1.0 2.0; 3.0 4.0],
            PermeabilityMultiplier = [1.0, 0.5])
        state_f = (Pressure = [3.0, 4.0, 5.0], Saturations = [0.3 0.4 0.5; 0.7 0.6 0.5],
            PhaseMassDensities = [1001.0 1002.0 1020.0; 701.0 702.0 720.0],
            PhaseMobilities = [5.0 6.0 7.0; 8.0 9.0 10.0],
            FractureMatrixTransmissibility = [2.0], FractureMatrixGravityDifference = [-0.001])
        ct = JutulDarcy.MatrixFromFractureFlowCT(mc, fc)
        tpfa, upw, T, gΔz = JutulDarcy.fracture_matrix_connection(ct, 1, state_m, state_f)
        @test Jutul.cell_pair(tpfa) == (2, 3)
        @test Jutul.cell_pair(upw) == (2, 3)
        # Only the matrix permeability multiplier applies
        @test T == 1.0
        @test gΔz == -0.001
        @test JutulDarcy.two_point_gradient(state_m.Pressure, state_f.Pressure, tpfa) == 3.0

        model = (system = ImmiscibleSystem((AqueousPhase(), LiquidPhase())),)
        dpot = JutulDarcy.two_point_potential_differences(state_m, state_f, model, tpfa, T, gΔz)
        ρ_avg = (0.5*(1020.0 + 1010.0), 0.5*(720.0 + 710.0))
        @test dpot[1] ≈ -T*(3.0 + gΔz*ρ_avg[1])
        @test dpot[2] ≈ -T*(3.0 + gΔz*ρ_avg[2])
        q = JutulDarcy.two_point_component_mass_fluxes!(zero(Jutul.StaticArrays.SVector{2, Float64}),
            state_m, state_f, model, upw, dpot)
        # Flow from the fracture into the matrix: fracture values are upwind
        @test all(dpot .< 0)
        @test q[1] ≈ 1020.0*7.0*dpot[1]
        @test q[2] ≈ 720.0*10.0*dpot[2]
        # The same state on both sides gives the internal face flux
        q_m = JutulDarcy.two_point_component_mass_fluxes!(zero(Jutul.StaticArrays.SVector{2, Float64}),
            state_m, state_m, model, Jutul.SPU(1, 2), dpot)
        @test q_m[1] ≈ 1010.0*2.0*dpot[1]
    end

    @testset "cross-shaped fracture network model" begin
        d = setup_cross_dfm(n = (3, 3, 3), L = (1.0, 1.0, 1.0))
        sys = ImmiscibleSystem((AqueousPhase(), LiquidPhase()))

        model = JutulDarcy.setup_fractured_reservoir_model(d.matrix, d.fractures, sys)

        @test model isa Jutul.MultiModel
        @test haskey(model.models, :Fractures)

        state0 = setup_reservoir_state(model,
            Pressure = 100bar, Saturations = [0.0, 1.0])

        nstep = 5
        dt = fill(0.01year, nstep)
        forces = setup_reservoir_forces(model)

        sim = Simulator(model, state0 = state0)
        cfg = simulator_config(sim, info_level = -1)
        result = simulate(sim, dt, forces = forces, config = cfg)

        @test length(result.states) == nstep
    end

    @testset "DFM cross-term types" begin
        mc = [1, 2, 3]
        fc = [4, 5, 6]

        ct_flow = JutulDarcy.MatrixFromFractureFlowCT(mc, fc)
        @test ct_flow.matrix_cells == mc
        @test ct_flow.fracture_cells == fc
        @test Jutul.symmetry(ct_flow) isa Jutul.CTSkewSymmetry

        ct_thermal = JutulDarcy.MatrixFromFractureThermalCT(mc, fc)
        @test ct_thermal.matrix_cells == mc
        @test ct_thermal.fracture_cells == fc

        wc = [1, 2]
        fwc = [3, 4]
        ct_well = JutulDarcy.FracturesFromWellFlowCT(fwc, wc)
        @test ct_well.fracture_cells == fwc
        @test ct_well.well_cells == wc
    end

    @testset "matrix-fracture cross terms on subdomains" begin
        d = setup_simple_dfm()
        model = JutulDarcy.setup_fractured_reservoir_model(d.matrix, d.fractures, :geothermal;
            thermal = true)
        rmodel = model.models[:Reservoir]
        fmodel = model.models[:Fractures]
        map_f = Jutul.global_map(fmodel.domain)
        @test map_f isa Jutul.TrivialGlobalMap
        nc = number_of_cells(rmodel.domain)
        for T in (JutulDarcy.MatrixFromFractureFlowCT, JutulDarcy.MatrixFromFractureThermalCT)
            ctp = only(filter(x -> x.cross_term isa T, model.cross_terms))
            ct = ctp.cross_term
            # Subdomain with all connected matrix cells, numbered differently
            # from the global model
            cells = sort(union(ct.matrix_cells, 1:2:nc))
            @test length(cells) < nc
            subres = Jutul.submodel(rmodel, cells)
            map_r = Jutul.global_map(subres.domain)
            sub_ct = Jutul.subcrossterm(ct, ctp, subres, fmodel, map_r, map_f, nothing)
            @test sub_ct isa T
            @test sub_ct.matrix_cells != ct.matrix_cells
            @test map(c -> Jutul.global_cell(c, map_r), sub_ct.matrix_cells) == ct.matrix_cells
            @test sub_ct.fracture_cells == ct.fracture_cells
            # Connected matrix cells outside the subdomain is an error
            cells_missing = setdiff(1:nc, ct.matrix_cells[1:1])
            subres_missing = Jutul.submodel(rmodel, cells_missing)
            @test_throws ErrorException Jutul.subcrossterm(ct, ctp, subres_missing, fmodel,
                Jutul.global_map(subres_missing.domain), map_f, nothing)
        end
    end

    @testset "DFM parameter types" begin
        # FractureMatrixTransmissibility
        fmt = JutulDarcy.FractureMatrixTransmissibility()
        @test Jutul.minimum_value(fmt) == 0.0
        @test Jutul.associated_entity(fmt) == JutulDarcy.FractureMatrixConnection()

        # FractureMatrixGravityDifference
        fmg = JutulDarcy.FractureMatrixGravityDifference()
        @test Jutul.minimum_value(fmg) == -Inf
        @test Jutul.associated_entity(fmg) == JutulDarcy.FractureMatrixConnection()

        # TransmissibilitiesDFM
        tdfm = JutulDarcy.TransmissibilitiesDFM()
        @test Jutul.minimum_value(tdfm) == 0.0
        @test Jutul.associated_entity(tdfm) == Faces()

        # FractureWellIndices
        fwi = JutulDarcy.FractureWellIndices()
        @test Jutul.minimum_value(fwi) == 0.0
        @test Jutul.associated_entity(fwi) == JutulDarcy.FracturePerforations()
    end

    @testset "reservoir_conductivity_dfm" begin
        d = setup_simple_dfm()
        fractures = d.fractures
        K = fractures[:permeability]

        T = JutulDarcy.reservoir_conductivity_dfm(fractures, K)
        nf = number_of_faces(fractures)
        @test length(T) == nf
        @test all(T .>= 0)
        @test all(isfinite, T)
    end

end
