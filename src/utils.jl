"""
    reservoir_model(model)

Get the reservoir model from a `MultiModel` or return the model itself if it is
not a `MultiModel`.
"""
function reservoir_model

end


function reservoir_model(model::SimulationModel; kwarg...)
    return model
end

function reservoir_model(model::MultiModel; kwarg...)
    return reservoir_model(model.models.Reservoir; kwarg...)
end

function reservoir_model(case::JutulCase; kwarg...)
    return reservoir_model(case.model; kwarg...)
end

"""
    rstorage = reservoir_storage(model, storage)

Get the reservoir storage for a simulator storage. If the model is a reservoir
model, this will return `storage` directly, otherwise (in the case of a
`MultiModel` with wells and reservoir) it will return the subfield
`storage.Reservoir`.
"""
function reservoir_storage(model, storage)
    return storage
end

function reservoir_storage(model::MultiModel, storage)
    return storage.Reservoir
end


"""
    reservoir_domain(g; permeability = convert_to_si(0.1, :darcy), porosity = 0.1, kwarg...)

Set up a `DataDomain` instance for given mesh or other representation `g`.
`permeability` and `porosity` are then added to the domain. If scalars are
passed, they are expanded to cover all cells. Arrays are asserted to match all
cells. Permeability is either one value per cell (diagonal scalar), one value
per dimension given in each row (for a diagonal tensor) or a vector that
represents a compact full tensor representation (6 elements in 3D, 3 in 2D).

# Default data and their values

| Name                         | Explanation                                | Unit         | Default |
|------------------------------|--------------------------------------------|--------------|---------|
| `permeability`               | Rock ability to conduct fluid flow         | ``m^2``      | 100 mD  |
| `porosity`                   | Rock void fraction open to flow (0 to 1)   | -            | 0.3     |
| `rock_density`               | Mass density of rock                       | ``kg^3/m^3`` | 2000.0  |
| `rock_heat_capacity`         | Specific heat capacity of rock             | ``J/(kg K)`` | 900.0   |
| `rock_thermal_conductivity`  | Heat conductivity of rock                  | ``W/m K``    | 3.0     |
| `fluid_thermal_conductivity` | Heat conductivity of fluid phases          | ``W/m K``    | 0.6     |
| `component_heat_capacity`    | Specific heat capacity of fluid components | ``J/(kg K)`` | 4184.0  |

Note that the default values are taken to be roughly those of water for fluid
phases and sandstone for those of rock. Choice of values can severely impact
your simulation results - take care to check the values that your physical
system makes use of!

# Optional values
| Name                         | Explanation                                | Unit         | Default |
|------------------------------|--------------------------------------------|--------------|---------|
| `net_to_gross`               | Magnitude of porosity available to flow    | -            | 1.0     |
| `diffusion`                  | Legacy diffusion coefficient per phase     | ``m^2/s``    | 0.0     |
| `liquid_diffusion`           | Component diffusion in the liquid phase    | ``m^2/s``    | 0.0     |
| `vapor_diffusion`            | Component diffusion in the vapor phase     | ``m^2/s``    | 0.0     |
| `aqueous_diffusion`          | Component diffusion in the aqueous phase   | ``m^2/s``    | 0.0     |
| `transmissibility_override`  | Transmissibility override for each face    | ``m^2``      | NaN     |
| `transmissibility_multiplier`| Transmissibility multiplier for each face  | -            | 1.0     |

These values are optional and will only be added if specified. For e.g.
net-to-gross and transmissibility multipliers a default value of 1.0 will be
assumed in the code if it is not present.

Diffusion coefficients use the mole-fraction Fick law. Phase-specific matrices
have one row per component and one column per cell. A scalar or cell vector
applies to every component of that phase. Legacy
`diffusion` matrices have one row per phase; each row is expanded over components
when setting up parameters. For conductances that already include porosity and
geometric area/distance, set `liquid_diffusivities`, `vapor_diffusivities`, or
`aqueous_diffusivities` on `Faces()` in the data domain instead. Phase-specific
data takes precedence over legacy data. See [`Diffusivities`](@ref).

The transmissibility override can be used to override the transmissibility
calculated from geometry and other properties. This is useful for example if you
have an externally computed model. The values must be given for every face on
the mesh. Values that are NaN or Inf will be treated as missing and the standard
transmissibility calculator will be used instead for those faces.

# Keywords for active cells

This function can remove cells from the mesh based on minimum pore volume and/or
a manually specified active cell list. Note that in this case, the routine
assumes that you still give cell-wise values like permeability for all cells
*before* removal. By default, no cells will be removed and zero values will
instead throw an error to avoid giving user scripts discrepancy between the
actual mesh used in simulation, and the one passed in.

 - `min_porevolume`: Minimum pore volume for a cell to be included in the mesh.
   Cells with a pore volume (cell volume * porosity) less than this value will
   be removed from the mesh. 
- `active`: Vector of active cell indices. Only cells with indices in this
  vector will be included in the mesh. This can be used in combination with
  `min_porevolume` to further filter the mesh.

If you have inactive cells, you can retrieve the updated mesh by calling
[`reservoir_mesh`](@ref) on the output from this function.

# Other keyword arguments
 - `nnc`: Non-neighboring (nnc) connections can be added by passing a structure
  created using [`JutulDarcy.setup_nnc_connections`](@ref) to the `nnc` keyword
  argument.
- `include_bounds`: If `true`, the minimum and maximum coordinates of each cell
  will be added to the reservoir domain as `min_coordinate` and `max_coordinate`
  with entity `Cells()`. This can be useful for equilbriation to subdivide
  coarse cells into finer cells for more accurate equilibration, albeit at the
  cost of the initial equilibrium not being a true rest state.

"""
function reservoir_domain(g;
        permeability = convert_to_si(0.1, :darcy),
        porosity = 0.1,
        rock_thermal_conductivity = 3.0, # W/m K (~sandstone)
        fluid_thermal_conductivity = 0.6, # W/m K (~water)
        rock_heat_capacity = 900.0, # ~sandstone
        component_heat_capacity = 4184.0, # ~water
        rock_density = 2000.0,
        transmissibility_override = missing,
        transmissibility_multiplier = missing,
        min_porevolume = 0.0,
        active = missing,
        diffusion = missing,
        nnc = missing,
        include_bounds = false,
        kwarg...
    )
    nf0 = number_of_faces(g)
    has_nnc = !ismissing(nnc)
    if has_nnc
        nnc::NonNeighboringConnections
        if g isa CartesianMesh
            g = UnstructuredMesh(g)
        end
        g::UnstructuredMesh
        g = deepcopy(g)
        for (l, r) in nnc.cells
            insert_nnc_face!(g, l, r)
        end
    end
    all(isfinite, permeability) || throw(ArgumentError("Keyword argument permeability has non-finite entries."))
    all(isfinite, porosity) || throw(ArgumentError("Keyword argument porosity has non-finite entries."))
    all(isfinite, rock_thermal_conductivity) || throw(ArgumentError("Keyword argument rock_thermal_conductivity has non-finite entries."))
    all(isfinite, fluid_thermal_conductivity) || throw(ArgumentError("Keyword argument fluid_thermal_conductivity has non-finite entries."))
    all(isfinite, rock_heat_capacity) || throw(ArgumentError("Keyword argument rock_heat_capacity has non-finite entries."))
    all(isfinite, component_heat_capacity) || throw(ArgumentError("Keyword argument component_heat_capacity has non-finite entries."))
    all(isfinite, rock_density) || throw(ArgumentError("Keyword argument rock_density has non-finite entries."))

    if !ismissing(diffusion)
        all(isfinite, diffusion) || throw(ArgumentError("Keyword argument diffusion has non-finite entries."))
        kwarg = (diffusion = diffusion, kwarg...)
    end
    nk = length(permeability)
    nc = number_of_cells(g)
    if nk != nc && permeability isa AbstractVector
        d = dim(g)
        if nk == d || (d == 2 && nk == 3) || (d == 3 && nk == 6)
            permeability = repeat(permeability, 1, nc)
        end
    end

    if permeability isa AbstractMatrix
        for row in permeability_diagonal_rows(permeability, dim(g))
            row_minval = minimum(view(permeability, row, :))
            if row_minval < 0.0
                throw(ArgumentError("Diagonal permeability values must be non-negative, was $row_minval for row $row."))
            end
        end
    else
        minval = minimum(permeability)
        if minval < 0.0
            throw(ArgumentError("All permeability values must be non-negative, was $minval."))
        end
    end

    reservoir = DataDomain(g;
        permeability = permeability,
        porosity = porosity,
        rock_thermal_conductivity = rock_thermal_conductivity,
        fluid_thermal_conductivity = fluid_thermal_conductivity,
        rock_heat_capacity = rock_heat_capacity,
        component_heat_capacity = component_heat_capacity,
        rock_density = rock_density,
        kwarg...
    )
    has_minpv = min_porevolume > 0.0
    has_active = !ismissing(active)
    if !has_minpv
        for k in [:porosity, :net_to_gross]
            if haskey(reservoir, k)
                val = reservoir[k]
                if has_active
                    val = val[active]
                end
                minimum(val) > 0 || throw(ArgumentError("Keyword argument $k must have positive entries when min_porevolume is present. If you want to remove cells with zero pore volume and avoid this error, set min_porevolume to a small positive value."))
            end
        end
    end
    if has_minpv || has_active
        active_cells = collect(1:nc)
        if has_minpv
            vols = copy(reservoir[:volumes, Cells()])
            poro = reservoir[:porosity, Cells()]
            if haskey(reservoir, :net_to_gross)
                ntg = reservoir[:net_to_gross, Cells()]
            else
                ntg = 1.0
            end
            @. vols *= ntg * poro
            active_cells = findall(vols .>= min_porevolume)
        end
        if has_active
            active_cells = intersect(active, active_cells)
        end
        nc_new = length(active_cells)
        if nc_new < nc
            println("Filtering mesh to cells with volume >= $min_porevolume. Keeping $(nc_new) out of $(nc) cells.")
            g = extract_submesh(g, active_cells)
            new_reservoir = reservoir_domain(g)
            for (k, v_and_e) in pairs(reservoir)
                v, e = v_and_e
                if e == Cells()
                    if v isa AbstractMatrix
                        new_reservoir[k] = v[:, active_cells]
                    elseif v isa AbstractVector
                        new_reservoir[k] = v[active_cells]
                    else
                        @debug "Skipping property $k in submesh..."
                    end
                else
                    @debug "Skipping property $k since it is defined on $e, not cells."
                end
            end
            reservoir = new_reservoir
        elseif nc_new == nc
            @debug "All cells have volume >= $min_porevolume. No mesh filtering applied."
        else
            error("No cells have volume >= min_pore_volume=$min_porevolume. No mesh left after filtering.")
        end
    end

    if has_nnc
        reservoir[:nnc, nothing] = nnc
    end

    if !ismissing(transmissibility_multiplier)
        if has_nnc && length(transmissibility_multiplier) == nf0
            # Expand to include NNC connections
            for _ in 1:length(nnc.cells)
                push!(transmissibility_multiplier, 1.0)
            end
        end
        reservoir[:transmissibility_multiplier, Faces()] = transmissibility_multiplier
    end
    if !ismissing(transmissibility_override)
        if has_nnc && length(transmissibility_override) == nf0
            # Expand to include NNC connections
            for _ in 1:length(nnc.cells)
                push!(transmissibility_override, NaN)
            end
        end
        reservoir[:transmissibility_override, Faces()] = transmissibility_override
    end
    if include_bounds
        d = dim(g)
        bounds = map(c -> cell_node_bounds(g, c), 1:nc)
        min_bounds = zeros(dim(g), nc)
        max_bounds = zeros(dim(g), nc)
        for c in 1:nc
            for j in 1:d
                m, M = bounds[c]
                min_bounds[j, c] = m[j]
                max_bounds[j, c] = M[j]
            end
        end
        reservoir[:min_coordinate, Cells()] = min_bounds
        reservoir[:max_coordinate, Cells()] = max_bounds
    end
    return reservoir
end

function permeability_diagonal_rows(permeability::AbstractMatrix, dimension)
    if dimension == 2 && size(permeability, 1) == 3
        return (1, 3) # xx, yy
    elseif dimension == 3 && size(permeability, 1) == 6
        return (1, 4, 6) # xx, yy, zz
    else
        return axes(permeability, 1)
    end
end

"""
    reservoir_domain(m::Union{SimulationModel, MultiModel})

Get reservoir domain embedded in model.
"""
function reservoir_domain(m::Union{SimulationModel, MultiModel})
    d = reservoir_model(m).data_domain
    return d::DataDomain
end

"""
    reservoir_domain(case::JutulCase)

Get reservoir domain from a reservoir simulation case.
"""
function reservoir_domain(case::JutulCase)
    return reservoir_domain(case.model)
end

function reservoir_system(flow::MultiPhaseSystem; kwarg...)
    reservoir_system(;flow = flow, kwarg...)
end

export get_model_wells

function get_model_wells(case::JutulCase; data_domain = false)
    return get_model_wells(case.model; data_domain = data_domain)
end

"""
    get_model_wells(model_or_case)

Get a `OrderedDict` containing all wells in the model or simulation case.
"""
function get_model_wells(model::MultiModel; data_domain = false)
    wells = OrderedDict{Symbol, Any}()
    for (k, m) in pairs(model.models)
        if model_or_domain_is_well(m)
            wd = m.data_domain
            w = physical_representation(wd)
            if !(w isa Union{SimpleWell, MultiSegmentWell}) || isnothing(w.multiwell)
                if data_domain
                    wells[k] = wd
                else
                    wells[k] = w
                end
            else
                for (i, name) in enumerate(w.multiwell.names)
                    d = w.multiwell.domains[i]
                    if data_domain
                        wells[name] = d
                    else
                        wells[name] = physical_representation(d)
                    end
                end
            end
        end
    end
    return wells
end

# Names of the wells controlled by the facility for a well domain. Merged wells
# (e.g. from `merge_well_domains`) keep the names of the original wells.
function well_domain_names(w::WellDomain)
    if !(w isa Union{SimpleWell, MultiSegmentWell}) || isnothing(w.multiwell)
        return Symbol[w.name]
    end
    return collect(Symbol, w.multiwell.names)
end

"""
    model = setup_reservoir_model(reservoir, system; wells = [], <keyword arguments>)
    model = setup_reservoir_model(reservoir, system; wells = [w1, w2], backend = :csr, <keyword arguments>)
    model, parameters = setup_reservoir_model(reservoir, system; extra_out = true, <keyword arguments>)

Set up a reservoir `MultiModel` for a given reservoir `DataDomain` typically set
up from  [`reservoir_domain`](@ref) and an optional vector of wells that are
created using [`setup_vertical_well`](@ref) and  [`setup_well`](@ref).

The routine automatically sets up a facility and couples the wells with the
reservoir and that facility.

# Keyword arguments


## Basic model setup

- `normalize_model = false` optionally adds a zero-compressibility law for constant
  fluid volume and zero capillary pressure for multiphase flow when absent.

- `wells=[]`: Vector of wells (e.g. from [`setup_well`](@ref)) that are to be
  used in the model. Each well must have a unique name.
- `facility_system=nothing`: System for the well controllers and surface
  flashes. Defaults to `FacilitySystem(system)`.
- `extra_out=false`: Return both the model and the parameters instead of just the
  model.
- `thermal = false`: Add additional equations for conservation of energy and
  temperature as a primary variable.
- `energy_formulation = :thermal`: Energy formulation used for the reservoir
  and wells when `thermal = true`. Either `:thermal` (conservation of thermal
  energy) or `:total` (conservation of thermal and gravitational potential
  energy). See [`add_thermal_to_model!`](@ref).
- `kgrad=nothing`: Type of spatial discretization to use:
    - `:tpfa` or `nothing` gives standard two-point flux approximation (TPFA) with hard-coded
      two-point assembly
    - `:tpfa_test` gives TPFA with specialized finite-volume assembly. Should be
      similar in performance to `:tpfa`, but does not make use of threads.
    - `:avgmpfa` gives a consistent linear MPFA scheme that is more accurate for
      meshes with anisotropic perm or non-orthogonal cells than `:tpfa`.
    - `:ntpfa` gives a consistent nonlinear MPFA scheme (nonlinear version of
      `:avgmpfa` that preserves monotonicity)
- `upwind=nothing`: Type of upwinding to use. Can be `:spu` or `nothing` for
  standard upwinding or `:weno` for a second-order weighted essentially
  non-oscillatory scheme.
- `extra_outputs`: Extra output variables for the reservoir model. The default
  includes phase mass fractions, black-oil ratios, saturations, and flash
  results where those variables are defined. These are either kept in memory, or
  written to disk. Options:
    - Pass a vector of variable names as `Symbols`: `[:Saturations, :Rs]`
    - `true` for all variables known to the model (may be a lot of variables!)
    - `false` for the minimum outputs that define the mode l(typically only
      primary variables).
- `diffusion=true`: Enable molecular diffusion when coefficients are present in
  the reservoir domain. Set to `false` to omit diffusion from the model.

## Advanced model setup
Advanced options govern internals of the simulator, like type of automatic
differentation, how equations are linearized and so on. These should not impact
simulation results beyond what is allowed for the model tolerances, but can
impact simulation speed.

- `split_wells=false`: Add a facility model for each well instead of one
  facility model that controls all wells. This must be set to `true` if you want
  to use MPI or nonlinear domain decomposition.
- `backend=:csr`: Backend to use. Can be `:csc` for serial compressed sparse
  column CSC matrix, `:csr` for parallel compressed sparse row matrix. `:csr` is
  a bit faster and is recommended when using MPI, HYPRE or multiple threads.
  `:csc` uses the default Julia format and is interoperable with other Julia
  libraries.
- `context=DefaultContext()`: Context used for entire model. Not recommended to
  set up manually, use `backend` instead.
- `secondary_scheme=:fused`: CPU secondary-variable scheduling. Use `:flat` for
  contiguous worker batches, `:fused` for cache-sized tiles of dependent variables,
  or `:strided` for interleaved worker batches. Explicit `context` and
  `reservoir_context` settings take precedence.
- `assemble_wells_together=true`: Assemble wells in a single big matrix rather
  than many small matrices.
- `block_backend=true`: Use block sparse representation. This is needed by the
  iterative solvers and corresponding preconditioners. Setting this to `false`
  will result in a direct solver being used. In addition, equations will be
  assembled in an order similar to that of MRST (equation major instead of cell
  major).
- `general_ad=false`: Use more general form of AD. Will result in slower
  execution speed than if set to true, but can be useful when working with
  custom discretizations.
- `discretization_arg=NamedTuple()`: Additional keyword arguments passed onto
  `discretized_domain_tpfv_flow` when setting up discretizations.

## Increment and variable options
These options govern the range of values and the maximum allowable change of
properties over a single Newton iteration. Changing values for maximum change
will not change the equations themselves, but the values will change the rate of
nonlinear solver convergence. Typically, smaller values are more conservative
and reduce numerical difficulties, but can significantly increase the number of
iterations and the reduce the length of the average time-step. Setting very
small values can make it infeasible to solve the problems in a reasonable time.

Note that relative values are usually given relative to the cell value. If your
expected output values are close to zero (e.g. for near-atmospheric pressure)
low values can lead to slow convergence.

- `dp_max_abs=nothing`: Maximum allowable pressure change in SI units (Pa)
- `dp_max_rel=0.2`: Maximum allowable relative pressure change (default is 20%)
- `dp_max_abs_well=convert_to_si(50, :bar)`: Maximum allowable pressure change
  for wells in SI units (Pa)
- `dp_max_rel_well=nothing`: Maximum allowable relative pressure change in well
- `ds_max=0.2`: Maximum change in saturations
- `dz_max=0.2`: Maximum change in composition (for compositional models only)
- `p_min=JutulDarcy.DEFAULT_MINIMUM_PRESSURE`: Minimum pressure in model (hard limit)
- `p_max=Inf`: Maximum pressure in model (hard limit)
- `dr_max=Inf`: Maximum change in Rs/Rv for blackoil models over a Newton
  iteration. Taken relative to the saturated value of the cell.
- `dT_max_rel=nothing`: Maximum relative change in temperature (JutulDarcy uses Kelvin,
  so comments about changing limits near zero above does not apply to typical
  reservoir temperatures)
- `dT_max_abs=50.0`: Maximum absolute change in temperature (in °K/°C)
- `T_min=0.0`: Minimum absolute temperature in Kelvin (hard limit)
- `fast_flash=false`: Shorthand to enable `flash_reuse_guess` and
  `flash_stability_bypass`. These options can together speed up the time spent
  in flash solver for compositional models. Options are based on "Increasing the
  Computational Speed of Flash Calculations With Applications for Compositional,
  Transient Simulations" by Rasmussen et al (2006).
- `flash_reuse_guess=fast_flash`: Reuse previous flash guess when a cell remains
  in two-phase.
- `warm_ssi=5`: Maximum successive substitution iterations for a reused flash guess.
- `warm_newton=3`: Maximum safeguarded Newton steps if the reused flash guess
  still needs work after successive substitution. Set either budget to `0` to
  skip that stage.
- `flash_stability_bypass=fast_flash`: Bypass stability testing for cells
  outside the two-phase and shadow region. Disabled on GPU backends for more
  than three EOS components, where the eigenvalue calculation requires LAPACK.
- `can_shut_wells=true`: Configure facility to allow shutting wells that
  repeatedly get rates with the wrong side. Disabling this can make certain
  models infeasible to simulate, but it can be useful to do so for simple models
  where you know that the wells should be operational.
- `well_groups=Dict{Symbol, Vector{Symbol}}()`: Named groups for group rate targets.
- `group_use_potentials=Dict{Symbol, Bool}()`: Use potential weighting for each
  group (default `true`). Set a group to `false` for equal allocation.

"""
function setup_reservoir_model(reservoir::DataDomain, system::JutulSystem;
        normalize_model::Bool = false,
        wells = [],
        tracers = [],
        secondary_scheme = :fused,
        context = DefaultContext(secondary_scheme = secondary_scheme),
        reservoir_context = nothing,
        general_ad = false,
        backend = :csr,
        thermal = false,
        energy_formulation = :thermal,
        diffusion::Bool = true,
        extra_outputs = [:LiquidMassFractions, :VaporMassFractions, :Rs, :Rv, :Saturations, :FlashResults],
        split_wells = false,
        assemble_wells_together = true,
        extra_out = false,
        dp_max_abs = nothing,
        dp_max_rel = 0.2,
        dp_max_abs_well = convert_to_si(50, :bar),
        dp_max_rel_well = nothing,
        ds_max = 0.2,
        dz_max = 0.2,
        p_min = DEFAULT_MINIMUM_PRESSURE,
        p_max = Inf,
        dr_max = Inf,
        dT_max_rel = nothing,
        dT_max_abs = 50.0,
        T_min = minimum_value(Temperature()),
        fast_flash = false,
        can_shut_wells = true,
        flash_reuse_guess = true,
        flash_stability_bypass = fast_flash,
        warm_ssi = DEFAULT_FLASH_WARM_SSI,
        warm_newton = DEFAULT_FLASH_WARM_NEWTON,
        parameters = Dict{Symbol, Any}(),
        block_backend = true,
        nthreads = Threads.nthreads(),
        minbatch = 1000,
        kgrad = nothing,
        upwind = nothing,
        immutable_model = false,
        wells_systems = missing,
        facility_system = nothing,
        wells_as_cells = false,
        discretization_arg = NamedTuple(),
        groups = missing,
        well_groups::Dict{Symbol, Vector{Symbol}} = Dict{Symbol, Vector{Symbol}}(),
        group_use_potentials::Dict{Symbol, Bool} = Dict{Symbol, Bool}()
    )
    # Deal with wells, make sure that multisegment wells come last.
    if !(wells isa AbstractArray)
        wells = [wells]
    end
    if !(tracers isa AbstractArray) && !(tracers isa Tracers.TracerFluxType)
        tracers = [tracers]
    end
    mswells = []
    stdwells = []
    for (i, w) in enumerate(wells)
        model_or_domain_is_well(w) || throw(ArgumentError("Well $i was not a WellDomain instance (SimpleWell/MultiSegmentWell)."))
        if w isa SimpleWell
            push!(stdwells, w)
        else
            push!(mswells, w)
        end
    end
    wells = []
    for w in stdwells
        push!(wells, w)
    end
    for w in mswells
        push!(wells, w)
    end
    # List of models (order matters)
    models = OrderedDict{Symbol, Jutul.AbstractSimulationModel}()
    if isnothing(context)
        if backend == :csr
            context = ParallelCSRContext(secondary_scheme = secondary_scheme)
        else
            context = DefaultContext(minbatch = minbatch, secondary_scheme = secondary_scheme)
        end
    end
    if isnothing(reservoir_context)
        layout = ifelse(block_backend, BlockMajorLayout(), EquationMajorLayout())
        if backend == :csr
            reservoir_context = ParallelCSRContext(nthreads;
                matrix_layout = layout, minbatch = minbatch,
                secondary_scheme = secondary_scheme)
        elseif backend == :csc
            @assert context isa DefaultContext
            reservoir_context = DefaultContext(;
                matrix_layout = layout, minbatch = minbatch, nthreads = nthreads,
                secondary_scheme = secondary_scheme)
        else
            error("Unsupported context type $backend")
        end
    end
    # We first set up the reservoir
    rmodel = SimulationModel(
        reservoir,
        system;
        context = reservoir_context,
        general_ad = general_ad,
        kgrad = kgrad,
        upwind = upwind,
        discretization_arg...
    )
    system = rmodel.system
    if thermal
        rmodel = add_thermal_to_model!(rmodel, energy_formulation = energy_formulation)
    end
    set_discretization_variables!(rmodel)
    set_reservoir_variable_defaults!(rmodel,
        dp_max_abs = dp_max_abs,
        dp_max_rel = dp_max_rel,
        p_min = p_min,
        p_max = p_max,
        dr_max = dr_max,
        ds_max = ds_max,
        dz_max = dz_max,
        dT_max_rel = dT_max_rel,
        dT_max_abs = dT_max_abs,
        T_min = T_min,
        flash_reuse_guess = flash_reuse_guess,
        flash_stability_bypass = flash_stability_bypass,
        warm_ssi = warm_ssi,
        warm_newton = warm_newton
    )

    if normalize_model
        parameters = copy(parameters)
        if haskey(parameters, :Reservoir)
            parameters[:Reservoir] = copy(parameters[:Reservoir])
        end
        normalize_reservoir_variables!(rmodel; parameters = get(parameters, :Reservoir, nothing))
    end
    if extra_outputs isa Bool
        if extra_outputs
            for k in keys(rmodel.secondary_variables)
                push!(rmodel.output_variables, k)
            end
            unique!(rmodel.output_variables)
        end
    else
        for k in extra_outputs
            if haskey(rmodel.secondary_variables, k)
                push!(rmodel.output_variables, k)
            end
            unique!(rmodel.output_variables)
        end
    end
    if diffusion
        set_diffusivity_parameters!(rmodel)
    end
    models[:Reservoir] = rmodel
    # Then we set up all the wells
    if isnothing(facility_system)
        facility_system = FacilitySystem(system)
    end
    if split_wells && length(keys(well_groups)) > 0
        error("Split wells is enabled but well groups are defined. This combination is not supported.")
    end
    encountered_wells = Dict{Symbol, Bool}()
    if length(wells) > 0
        facility_to_add = OrderedDict()
        for (well_no, w_domain) in enumerate(wells)
            w_domain::DataDomain
            w = physical_representation(w_domain)
            wname = w.name::Symbol
            if haskey(encountered_wells, wname)
                throw(ArgumentError("Well with name $wname encountered multiple times. Each well must have a unique name."))
            end
            encountered_wells[wname] = true
            if ismissing(wells_systems)
                wsys = system
            else
                wsys = wells_systems[well_no]
                if wsys isa Symbol
                    # Could be a magic symbol (e.g. :co2brine), then we will
                    # have to take whatever is initialized in the reservoir
                    # model.
                    wsys = system
                end
            end
            if wells_as_cells && w isa SimpleWell
                well_context = reservoir_context
            else
                well_context = context
            end
            c = map_well_nodes_to_reservoir_cells(w, reservoir)
            for propk in [:temperature, :pvtnum]
                if haskey(reservoir, propk)
                    w_domain[propk] = reservoir[propk][c]
                end
            end
            wmodel = SimulationModel(w_domain, wsys, context = well_context)
            if thermal
                wmodel = add_thermal_to_model!(wmodel, energy_formulation = energy_formulation)
            end
            set_reservoir_variable_defaults!(wmodel,
                dp_max_abs = dp_max_abs_well,
                dp_max_rel = dp_max_rel_well,
                p_min = p_min,
                p_max = p_max,
                dr_max = dr_max,
                ds_max = ds_max,
                dz_max = dz_max,
                dT_max_rel = dT_max_rel,
                dT_max_abs = dT_max_abs,
                flash_reuse_guess = flash_reuse_guess,
                flash_stability_bypass = flash_stability_bypass,
                warm_ssi = warm_ssi,
                warm_newton = warm_newton
            )
            models[wname] = wmodel
            if split_wells
                wg = WellGroup(well_domain_names(w), can_shut_wells = can_shut_wells)
                F = SimulationModel(wg, facility_system, context = context, data_domain = DataDomain(wg))
                if thermal
                    add_thermal_to_facility!(F)
                end
                facility_to_add[Symbol(string(wname)*string(:_ctrl))] = F
            end
        end
        # Add facility that groups the wells
        if split_wells
            # We have been gathering these above, put them at the end.
            for (k, v) in pairs(facility_to_add)
                models[k] = v
            end
        else
            wnames = reduce(vcat, map(x -> well_domain_names(physical_representation(x)), wells))
            wg = WellGroup(
                wnames,
                can_shut_wells = can_shut_wells,
                groups = well_groups,
                use_potentials = group_use_potentials
            )
            F = SimulationModel(wg, facility_system, context = context, data_domain = DataDomain(wg))
            if thermal
                add_thermal_to_facility!(F)
            end
            models[:Facility] = F
        end
    end

    # Put it all together as multimodel
    model = reservoir_multimodel(models,
        split_wells = split_wells,
        assemble_wells_together = assemble_wells_together,
        immutable_model = immutable_model,
        groups = groups,
    )
    if tracers isa Tracers.TracerFluxType || length(tracers) > 0
        add_tracers_to_model!(model, tracers)
    end
    if extra_out
        parameters = setup_parameters(model, parameters)
        out = (model, parameters)
    else
        out = model
    end
    return out
end

function setup_reservoir_model(reservoir::DataDomain, label::Symbol; kwarg...)
    return setup_reservoir_model(reservoir, Val(label); kwarg...)
end


function setup_reservoir_model(model_template::MultiModel; kwarg...)
    return setup_reservoir_model(missing, model_template; kwarg...)
end

"""
    setup_reservoir_model(reservoir::DataDomain, model_template::MultiModel; wells = [])
    setup_reservoir_model(model_template::MultiModel; wells = [])

Set up a reservoir model with another model as a template. The template model is
used to define the parameters and variables so that the resulting model is as
similar to the original model as possible. The main purpose of this model is to
"resetup" a model with for example a new set of wells.

It is also possible to pass a `reservoir` domain to set up the model with a new
domain and new wells, copying over properties and secondary variables.

Note that the transfer process is not perfect and some variables might not be
copied correctly if you are using a highly customized model. For instance, the
treatment of regions is quite simple as it is based on the field name `region`
that is initialized to one for each cell.
"""
function setup_reservoir_model(reservoir::Union{DataDomain, Missing, Nothing}, model_template::MultiModel;
        wells = [],
        extra_out = false,
        thermal = model_is_thermal(model_template),
        normalize_model::Bool = false,
        reservoir_only = missing,
        parameters = missing,
        kwarg...
    )
    rmodel_template = reservoir_model(model_template)
    function welltype(x::SimulationModel)
        repr = x.domain.representation
        repr::WellDomain
        return typeof(repr)
    end

    function all_variable_names(x)
        pvarkeys = keys(Jutul.get_primary_variables(x))
        svarkeys = keys(Jutul.get_secondary_variables(x))
        prmkeys = keys(Jutul.get_parameters(x))
        return Symbol[pvarkeys..., svarkeys..., prmkeys...]
    end
    # Store the wells by type and name for lookup
    wells_by_type = Dict{Type, Any}()
    wells_by_name = Dict{Symbol, Any}()
    for (name, submodel) in pairs(model_template.models)
        if model_or_domain_is_well(submodel)
            dtype = welltype(submodel)
            if !haskey(wells_by_type, dtype)
                wells_by_type[dtype] = submodel
            end
            wells_by_name[name] = submodel
        end
    end
    if ismissing(reservoir_only)
        if length(keys(wells_by_name)) == 0
            reservoir_only = Symbol[]
        else
            present_in_wells = Symbol[]
            for (k, v) in pairs(wells_by_name)
                for name in all_variable_names(v)
                    push!(present_in_wells, name)
                end
            end
            unique!(present_in_wells)
            reservoir_only = setdiff(all_variable_names(rmodel_template), present_in_wells)
        end
        push!(reservoir_only, :FluidVolume)
        push!(reservoir_only, :StaticFluidVolume)
        push!(reservoir_only, :Transmissibilities)
    end
    if ismissing(reservoir) || isnothing(reservoir)
        reservoir = reservoir_domain(rmodel_template)
    end
    sys = rmodel_template.system

    if thermal
        thermal_kwarg = (
            energy_formulation = something(model_energy_formulation(rmodel_template), :thermal),
        )
    else
        thermal_kwarg = NamedTuple()
    end
    model = setup_reservoir_model(reservoir, sys;
        wells = wells,
        thermal = thermal,
        extra_out = false,
        thermal_kwarg...,
        kwarg...
    )

    # Copy over variables and parameters from the template model
    rmodel = reservoir_model(model)
    transfer_variables_and_parameters!(rmodel, rmodel_template)
    normalize_model && normalize_reservoir_variables!(model)

    if length(wells) > 0
        # Rule:
        # 1. If type matches and name matches, use the old well as template
        # 2. If name matches, but type does not, use the well with the same type in old wells
        # 3. Otherwise, if there are wells of the same type, use a sample well of that type
        # 4. If neither apply or there are no wells we should just copy the matching
        #    variables from the reservoir model, taking care to not copy over
        #    FluidVolume since that is strictly speaking a rock property. Other
        #    exceptions could be added to this list.
        for well in wells
            well::DataDomain
            wdomain = physical_representation(well)
            wdomain::WellDomain
            wname = wdomain.name
            wtype = typeof(wdomain)
            if haskey(wells_by_name, wname)
                template = wells_by_name[wname]
                by_name = welltype(template) == wtype
            else
                by_name = false
            end
            add_new = true
            if by_name
                template = wells_by_name[wname]
            elseif haskey(wells_by_type, wtype)
                template = wells_by_type[wtype]
            else
                template = rmodel_template
                add_new = false
            end
            transfer_variables_and_parameters!(model[wname], template,
                add_new = true,
                skip = reservoir_only,
                check_type = add_new
            )
        end
    end
    if extra_out
        prm = setup_parameters(model)
        if !ismissing(parameters)
            for (k, v) in parameters[:Reservoir]
                key = normalize_model && k == :FluidVolume ? :StaticFluidVolume : k
                prm[:Reservoir][key] = deepcopy(v)
            end
        end
        retval = (model, prm)
    else
        retval = model
    end
    return retval
end

function set_reservoir_variable_defaults!(model;
        p_min,
        p_max,
        dp_max_abs,
        dp_max_rel,
        ds_max,
        dz_max,
        dr_max,
        dT_max_rel = nothing,
        dT_max_abs = nothing,
        T_min = minimum_value(Temperature()),
        flash_reuse_guess = false,
        flash_stability_bypass = false,
        warm_ssi = DEFAULT_FLASH_WARM_SSI,
        warm_newton = DEFAULT_FLASH_WARM_NEWTON
    )
    # Replace various variables - if they are available
    replace_variables!(model, OverallMoleFractions = OverallMoleFractions(dz_max = dz_max), throw = false)
    replace_variables!(model, Saturations = Saturations(ds_max = ds_max), throw = false)
    replace_variables!(model, Temperature = Temperature(max_rel = dT_max_rel, max_abs = dT_max_abs, min = T_min), throw = false)
    replace_variables!(model, ImmiscibleSaturation = ImmiscibleSaturation(ds_max = ds_max), throw = false)
    replace_variables!(model, BlackOilUnknown = BlackOilUnknown(ds_max = ds_max, dr_max = dr_max), throw = false)

    rmodel = reservoir_model(model)
    if rmodel isa CompositionalModel
        flash = FlashResults(rmodel, stability_bypass = flash_stability_bypass,
            reuse_guess = flash_reuse_guess, warm_ssi = warm_ssi, warm_newton = warm_newton)
        replace_variables!(rmodel, FlashResults = flash, throw = false)
    end
    p_def = Pressure(
        max_abs = dp_max_abs,
        max_rel = dp_max_rel,
        minimum = p_min,
        maximum = p_max
    )
    replace_variables!(model, Pressure = p_def, throw = false)
    return model
end

function setup_reservoir_model_from_blackoil_tables(reservoir;
        pvto::Union{PVTO, Missing} = missing,
        pvdo::Union{PVDO, Missing} = missing,
        pvtg::Union{PVTG, Missing} = missing,
        pvdg::Union{PVDG, Missing} = missing,
        pvtw::Union{PVTW, PVTW_EXTENDED, Missing} = missing,
        reference_densities,
        extra_out = false,
        kwarg...
    )

    has_pvto = !ismissing(pvto)
    has_pvdo = !ismissing(pvdo)
    if has_pvto && has_pvdo
        throw(ArgumentError("Both PVTO and PVDO tables provided. Only one of these should be provided for a blackoil model."))
    elseif !(has_pvto || has_pvdo)
        throw(ArgumentError("At least one of PVTO and PVDO tables must be provided."))
    end

    has_pvtg = !ismissing(pvtg)
    has_pvdg = !ismissing(pvdg)
    if has_pvtg && has_pvdg
        throw(ArgumentError("Both PVTG and PVDG tables provided. Only one of these should be provided for a blackoil model."))
    elseif !(has_pvtg || has_pvdg)
        throw(ArgumentError("At least one of PVTG and PVDG tables must be provided."))
    end

    disgas = has_pvto
    vapoil = has_pvtg

    water = !ismissing(pvtw)

    pvt = []
    if water
        push!(pvt, pvtw)
        phases = (AqueousPhase(), LiquidPhase(), VaporPhase())
    else
        phases = (LiquidPhase(), VaporPhase())
    end
    length(phases) == length(reference_densities) || throw(ArgumentError("Length of reference_densities $(length(phases)) must match the active phases implied by the tables $phases."))

    is_bo = disgas || vapoil
    if is_bo
        rs_max = rv_max = nothing
        if disgas
            push!(pvt, pvto)
            rs_max = map(
                tab -> get_1d_interpolator(tab.sat_pressure, tab.rs),
                pvto.tab
            )
        else
            push!(pvt, pvdo)
        end
        if vapoil
            push!(pvt, pvtg)
            rv_max = map(
                tab -> get_1d_interpolator(tab.pressure, tab.sat_rv),
                pvtg.tab
            )
        else
            push!(pvt, pvdg)
        end
        system = StandardBlackOilSystem(
            rs_max = rs_max,
            rv_max = rv_max,
            phases = phases,
            reference_densities = reference_densities
        )
    else
        push!(pvt, pvdo)
        push!(pvt, pvdg)
        system = ImmiscibleSystem(phases, reference_densities = reference_densities)
    end

    bfn = DeckShrinkageFactors(pvt)
    mufn = DeckPhaseViscosities(pvt)
    rhofn = DeckPhaseMassDensities(pvt)

    model = setup_reservoir_model(reservoir, system;
        extra_out = false,
        kwarg...
    )
    for (k, submodel) in pairs(model.models)
        if model_or_domain_is_well(submodel) || k == :Reservoir || k == :Fractures
            if is_bo
                set_secondary_variables!(submodel,
                    ShrinkageFactors = bfn
                )
            end
            set_secondary_variables!(submodel,
                ShrinkageFactors = bfn,
                PhaseViscosities = mufn,
                PhaseMassDensities = rhofn
            )
        end
    end

    if extra_out
        out = (model, setup_parameters(model))
    else
        out = model
    end
    return out
end

function setup_reservoir_model_from_blackoil_tables(reservoir, tables;
        vapoil = false, # !isnothing(tables.pvtg),
        disgas = !isnothing(tables.pvto),
        water = true,
        water_density = convert_to_si(1000.0, "kilogram/meter^3"),
        water_compressibility = 1e-5/si_unit(:bar),
        water_viscosity = convert_to_si(1.0, :centipoise),
        water_viscosibility = 0.0,
        reference_densities = missing,
        kwarg...
    )
    if vapoil
        isnothing(tables.pvtg) && throw(ArgumentError("PVTG table must be present in tables if vapoil is true. Are you sure that the oil sample was a volatile oil."))
        jutul_message("Blackoil from tables", "Disgas support was explicitly enabled. This is experimental. Make sure to check that the tables are correct and that the results are reasonable.")
        pvtg = PVTG(PVTGTable(tables.pvtg))
        pvdg = missing
    else
        pvtg = missing
        pvdg = PVDG(MuBTable(tables.pvdg))
    end
    if disgas
        isnothing(tables.pvto) && throw(ArgumentError("PVTO table must be present in tables if disgas is true. Are you sure that the oil sample was a black oil with dissolved gas?"))
        pvto = PVTO(PVTOTable(tables.pvto))
        pvdo = missing
    else
        pvto = missing
        pvdo = PVDO(MuBTable(tables.pvdo))
    end
    if water
        pvtw = PVTW(ConstMuBTable(si_unit(:atm), 1.0, water_compressibility, water_viscosity, water_viscosibility))
    else
        pvtw = missing
    end

    if ismissing(reference_densities)
        rhoos = tables.surface_densities.oil
        rhogs = tables.surface_densities.gas
        if water
            reference_densities = [water_density, rhoos, rhogs]
        else
            reference_densities = [rhoos, rhogs]
        end
    end

    return setup_reservoir_model_from_blackoil_tables(reservoir;
        pvto = pvto,
        pvdo = pvdo,
        pvtg = pvtg,
        pvdg = pvdg,
        pvtw = pvtw,
        reference_densities = reference_densities,
        kwarg...
    )
end


"""
    setup_reservoir_simulator(models, initializer, parameters = nothing; <keyword arguments>)

# Arguments
- `models`: either a single model or a Dict with the key :Reservoir for multimodels
- `initializer`: used to setup state0, must be compatible with `model`
- `parameters`: initialized parameters, must be compatible with `model` if provided

# Keyword arguments
- `split_wells`: Add facility model to each well (needed for domain decomposition and MPI solves)
- `assemble_wells_together`: Option to split wells into multiple sparse matrices (false argument experimental)
- `specialize=false`: use deep specialization of storage for faster execution, but significantly more compile time

Additional keyword arguments are documented in the version of this function that uses `JutulCase` as the input.
"""
function setup_reservoir_simulator(models, initializer, parameters = nothing;
        specialize = false,
        split_wells = false,
        assemble_wells_together = true,
        kwarg...
    )
    if isa(models, SimulationModel)
        DT = Dict{Symbol, Any}
        models = DT(:Reservoir => models)
        initializer = DT(:Reservoir => initializer)
        if !isnothing(parameters)
            parameters = DT(:Reservoir => parameters)
        end
    end
    # Convert to multi model
    mmodel = reservoir_multimodel(models, specialize = specialize, split_wells = split_wells, assemble_wells_together = assemble_wells_together)
    if isnothing(parameters)
        parameters = setup_parameters(mmodel)
    end
    # Set up simulator itself, containing the initial state
    state0 = setup_state(mmodel, initializer)

    case = JutulCase(mmodel, state0 = state0, parameters = parameters)
    return setup_reservoir_simulator(case; kwarg...)
end

function mode_to_backend(mode::Symbol)
    if mode == :mpi
        mode = MPI_PArrayBackend()
    elseif mode == :parray
        mode = Jutul.JuliaPArrayBackend()
    else
        @assert mode == :debug "Mode must be one of :mpi, :parray, :debug, was :$mode"
        mode = Jutul.DebugPArrayBackend()
    end
end

function mode_to_backend(mode::Jutul.PArrayBackend)
    return mode
end

"""
    setup_reservoir_simulator(case::JutulCase; <keyword arguments>)

The initial TUNING settings in `case.input_data`, when present, supply defaults
for timesteps and convergence tolerances. Explicit keyword arguments override
these settings. Later TUNING changes in the schedule are ignored.

# Keyword arguments

- `method=:newton`: Can be `:newton`, `:nldd` or `:aspen`. Newton is the most
  tested approach and `:nldd` can speed up difficult models. The `:nldd` option
  enables a host of additional options (look at the simulator config for more
  details).
- `presolve_wells=false`: Solve wells before each linearization. Can improve
  convergence for models with multisegment wells.

## Linear solver options

- `linear_solver=:gmres`: iterative solver to use (provided model supports it).
  Typical options are `:bicgstab`, `:fgmres` or `:gmres` Can alternatively pass
  a linear solver instance.
- `precond=:cprw`: preconditioner for iterative solver. For larger problems, CPR
  variants are recommended. Scalar systems use the system smoother alone. In
  order of strength and cost:
     - `:cprw` CPRW with ILU(0) second stage. Faster for problems with wells
     (strong preconditioner)
   - `:cpr` standard Constrained-Pressure-Residual with ILU(0) second stage
     (strong preconditioner)
   - `:ilu0` block-incomplete-LU (intermediate strength preconditioner)
   - `:spai0`: Sparse Approximate Inverse of lowest order (weak preconditioner)
   - `jacobi`: Jacobi preconditioner (weak preconditioner)
- `rtol=nothing`: relative tolerance for linear solver. If set to `nothing`, the
  default tolerance for the preconditioner is used, which is 5e-3 for CPR
  variants and 1e-2 for smoothers.
- `linear_solver_backend=:auto`: Select the backend-native Krylov and
  preconditioner path. KernelAbstractions simulator modes automatically use
  the KA AMG and smoother implementations. Set this explicitly to `:cpu`,
  `:ka`, or the legacy `:cuda` transfer path to override the default.
- `linear_solver_arg`: `Dict` containing additional linear solver arguments that
  are passed onto [`select_reservoir_linear_solver`](@ref).

## Timestepping options

- `initial_dt=si_unit(:day)`: initial timestep in seconds (one day by default)
- `target_ds=Inf`: target saturation change over a timestep used by timestepper.
- `target_dz=Inf`: target mole fraction change over a timestep used by
  timestepper (compositional only).
- `target_its=8`: target number of nonlinear iterations per time step
- `offset_its=1`: dampening parameter for time step selector where larger values
  lead to more pessimistic estimates.
- `timesteps=:auto`: Set to `:auto` to use automatic timestepping, `:none` for
  no automatic timestepping (i.e. try to solve exact report steps)
- `max_timestep=si_unit(:year)`: Maximum internal timestep used in solver.
- `min_timestep=0.0`: Minimum internal timestep used in solver.
- `max_dt`: Legacy alias for `max_timestep`. If both are provided, the smaller
  value is used.
- `timestep_decrease_on_cut=2.0`: Divide the timestep by this factor after a convergence
  failure. TUNING supplies the reciprocal of `TSFCNV`.

## Convergence criterions
The main numerical tolerances that govern the accuracy of the simulation. The
default values are quite strict and can be relaxed for faster simulation. The
main tolerance to adjust is the `tol_cnv` value, which is the maximum point-wise
error allowed for the volume balance. The mass-balance tolerance (`tol_mb`) is
typically much smaller and should not be adjusted unless you have a very good
reason to do so.

Pressure tolerances are at the moment only implemented for compositional and
pressure models. The default value is `Inf` for compositional, and sensible
values for pressure models.

### Mass conservation
- `tol_cnv=1e-3`: maximum allowable point-wise error (volume-balance)
- `tol_mb=1e-7`: maximum alllowable integrated error (mass-balance)
- `tol_cnv_well=10*tol_cnv`: maximum allowable point-wise error for well node
  (volume-balance)
- `tol_mb_well=1e4*tol_mb`: maximum alllowable integrated error for well node
  (mass-balance)
- `inc_tol_dp_abs=missing`: Maximum allowable pressure change (absolute)
- `inc_tol_saturation=Inf`: Maximum allowable saturation change.
- `inc_tol_dp_rel=missing`: Maximum allowable pressure change (relative)
- `inc_tol_dz=Inf`: Maximum allowable composition change (compositional only).
- `tolerances=(tol_control=...)`: Absolute facility control tolerance. The
  default is `1e-3`, or `1e-2` for Float32 assembly to account for rate
  rounding after per-day scaling.

## Convergence criterions (energy conservation)
- `tol_cnve=tol_cnv`: Maximum allowable point-wise error
- `tol_eb=tol_mb`: Maximum allowable integrated error
- `tol_cnve_well=10*tol_cnve`: Maximum allowable point-wise error for well node
- `tol_eb_well=1e4*tol_eb`: Maximum allowable integrated error for well node
- `inc_tol_dT=Inf`: Maximum allowable temperature change (absolute)

## GPU and parallel acceleration
- `mode` defaults to the project setting (see [`JutulDarcy.set_default_mode`](@ref)). Use `:mpi` for MPI
  with HYPRE, PartitionedArrays and MPI loaded.
  GPU/KernelAbstractions execution is selected with `:ka` (`:ka_cpu`), or a
  backend-specific mode that matches your hardware: `:ka_cuda` (for CUDA/NVIDIA
  GPUs) or `:ka_amd` for AMD GPUs. You must load the required backend for GPU
  execution (`using CUDA` for NVIDIA GPUs, `using AMDGPU` for AMD GPUs).
- `group_execution=missing`: Per-model `DeviceExecutionMode` policy for KA
  modes, supplied as a function or keyed collection. By default the reservoir
  uses `SolveFullyOnDevice` and wells/facility use `AssembleOnDevice`.
- `float_type=Float64`, `index_type=Int`: Override the floating-point and
  sparse-index types used by the `KernelAbstractionsContext`. These options are
  only valid for KA modes; omitted values inherit the CPU model's context.
- `linear_float_type=float_type`, `linear_index_type=index_type`: Override the KA
  linear system and solver types independently. Each defaults to its
  corresponding assembly type.
- `reduce_memory=true`: For KA modes, use fused equation assembly for TPFA
  conservation laws without face-variable fluxes instead of storing cell
  half-face AD flux values on the backend. This typically gives some speedup on
  CPU, and substantial speedup on GPU.
- `ka_workgroupsize=nothing`: Workgroup size used for KA execution. This controls the
  number of threads per workgroup on the selected backend.
- `single_precision_linear_solver = false`: Use single precision for the linear
  solver if set to `true`, otherwise use the explicit options passed in
  `linear_float_type` and `linear_index_type`. Enabling this option forces a
  switch to FGMRES.

## Inherited keyword arguments

Additional keyword arguments come from the base Jutul simulation framework. We
list a few of the most relevant entries here for convenience:
- `info_level = 0`: Output level. Set to 0 for minimal output, -1 for no output
  and 1 or more for increasing verbosity.
- `output_path`: Path to write output to.
- `max_nonlinear_iterations=15`: Maximum Newton iterations before a time-step is
  cut.
- `min_nonlinear_iterations=1`: Minimum number of Newtons to perform before
  checking convergence.
- `relaxation=Jutul.NoRelaxation()`: Dampening used for solves. Can be set to
  `Jutul.SimpleRelaxation()` for difficult models. Equivialent option is to set
  `true` for relaxation and `false` for no relaxation.
- `failure_cuts_timestep=true`: Cut timestep instead of throwing an error when
  numerical issues are encountered (e.g. linear solver divergence).
- `max_timestep_cuts=25`: Maximum number of timestep cuts before a solver gives
  up. Note that when using dynamic timestepping, this in practice defines a
  minimal timestep, with more than the prescribed number of cuts being allowed
  if the timestep is dynamically increased after cutting.
- `timestep_max_increase=10.0`: Max allowable factor to increase time-step by.
  Overrides any choices made in dynamic step selection.
- `timestep_max_decrease=0.1`: Max allowable factor to decrease time-step by.
  Overrides any choices made in dynamic step selection.
- `tol_factor_final_iteration=1.0`: If set to a value larger than 1.0, the final
  convergence check before a time-step is cut is relaxed by multiplying all
  tolerances with this value. Warning: Setting it to a large value can have
  severe impact on numerical accuracy. A value of 1 to 10 is typically safe if
  your default tolerances are strict.
- `wells_on_device=false`: Evaluate wells on the device if set to `true`,
  otherwise on the host. Wells are very small and the cost of kernel launches
  typically outweighs any potential speedup from evaluating them on the device
  unless `merge_similar_wells` has been used.
- `mixed_cross_terms_on_host=wells_on_device`: Evaluate cross terms between host- and
  device-evaluated models on the host after copying back only the current
  device state. Set to `false` to evaluate these cross terms on the backend.
"""
function setup_reservoir_simulator(case::JutulCase;
        mode = default_mode(),
        ka_backend = missing,
        method = :newton,
        precond = missing,
        linear_solver = ifelse(mode == :parray, :bicgstab, :gmres),
        linear_solver_backend = :auto,
        max_dt = missing,
        max_timestep = ifelse(ismissing(max_dt), reservoir_simulation_input_defaults(case, :max_timestep), max_dt),
        min_timestep = reservoir_simulation_input_defaults(case, :min_timestep),
        rtol = missing,
        initial_dt = reservoir_simulation_input_defaults(case, :initial_dt),
        timestep_max_increase = reservoir_simulation_input_defaults(case, :timestep_max_increase),
        timestep_max_decrease = reservoir_simulation_input_defaults(case, :timestep_max_decrease),
        timestep_decrease_on_cut = reservoir_simulation_input_defaults(case, :timestep_decrease_on_cut),
        target_ds = Inf,
        target_dz = Inf,
        target_its = 8,
        offset_its = 1,
        tol_cnv = reservoir_simulation_input_defaults(case, :tol_cnv),
        tol_mb = reservoir_simulation_input_defaults(case, :tol_mb),
        info_level = 0,
        tol_cnv_well = 10*tol_cnv,
        tol_mb_well = 1e4*tol_mb,
        tol_dp_well = 1e-3,
        inc_tol_dp_abs = missing,
        inc_tol_dp_rel = missing,
        inc_tol_dz = Inf,
        inc_tol_saturation = Inf,
        tol_cnve = tol_cnv,
        tol_eb = tol_mb,
        tol_cnve_well = 10*tol_cnve,
        tol_eb_well = 1e4*tol_eb,
        inc_tol_dT = Inf,
        tolerances = NamedTuple(),
        failure_cuts_timestep = true,
        max_timestep_cuts = 25,
        timesteps = :auto,
        relaxation = false,
        presolve_wells = false,
        set_linear_solver = missing,
        transport_scheme = :ppu,
        extra_timing_setup = false,
        nldd_partition = missing,
        linear_solver_arg = Dict{Symbol, Any}(),
        parray_arg = Dict{Symbol, Any}(),
        nldd_arg = Dict{Symbol, Any}(),
        group_execution = missing,
        ka_workgroupsize = nothing,
        wells_on_device::Bool = false,
        mixed_cross_terms_on_host::Bool = wells_on_device,
        float_type = Float64,
        index_type = Int,
        linear_float_type = float_type,
        linear_index_type = index_type,
        single_precision_linear_solver = false,
        reduce_memory = true,
        kwarg...
    )
    if ismissing(precond)
        rmodel = reservoir_model(case)
        is_csr = rmodel.context isa ParallelCSRContext
        is_single_node = mode != :mpi
        is_newton = method == :newton
        is_multimodel = case.model isa MultiModel
        is_tracer = haskey(rmodel.equations, :tracers)
        if is_multimodel
            has_groups = case.model.groups isa AbstractVector && maximum(case.model.groups) > 1
        else
            has_groups = false
        end
        # CPR requires a block Jacobian. For scalar cells use the system smoother alone.
        if degrees_of_freedom_per_entity(rmodel, Cells()) == 1
            precond = :ilu0
        elseif is_multimodel && is_newton && is_csr && is_single_node && has_groups && !is_tracer
            precond = :cprw
        else
            precond = :cpr
        end
    end
    warn_unsupported_tuning(case.input_data)
    ka_mode = mode isa Symbol && (mode == :ka || startswith(String(mode), "ka_"))
    sim_type_overridden = float_type != Float64 || index_type != Int
    lsolve_type_overridden = linear_float_type != float_type || linear_index_type != index_type
    if (sim_type_overridden || lsolve_type_overridden) && !ka_mode
        throw(ArgumentError(
            "Numeric type overrides are only supported for KernelAbstractions (:ka) modes"))
    end
    if ismissing(set_linear_solver)
        set_linear_solver = linear_solver isa Symbol || ismissing(linear_solver)
    end
    # Handle old kwarg...
    if !ismissing(max_dt)
        max_timestep = min(max_dt, max_timestep)
    end
    extra_kwarg = Dict{Symbol, Any}()
    # Setup simulator
    sim_kwarg = Dict{Symbol, Any}()
    sim_kwarg[:extra_timing] = extra_timing_setup
    if single_precision_linear_solver
        ka_mode || error("Single precision linear solver is only supported in KernelAbstractions (:ka) modes")
        linear_float_type = Float32
        linear_index_type = Int32
        linear_solver = :fgmres
    end
    if presolve_wells
        sim_kwarg[:prepare_step_handler] = PrepareStepWellSolver()
    end
    if ka_mode
        if wells_on_device != mixed_cross_terms_on_host
            @warn "wells_on_device and mixed_cross_terms_on_host are inconsistent. This may lead to large copies or errors."
        end
        method == :newton || throw(ArgumentError(
            "KernelAbstractions modes currently support method=:newton"))
        if ismissing(ka_backend)
            ka_backend = kernel_abstractions_backend(mode)
        end
        sim_cpu = Simulator(case; sim_kwarg...)
        ka_context = Jutul.KernelAbstractionsContext(ka_backend;
            float_type = float_type,
            index_type = index_type,
            linear_float_type = linear_float_type,
            linear_index_type = linear_index_type,
            matrix_layout = Jutul.matrix_layout(sim_cpu.model.context),
            secondary_scheme = Jutul.secondary_scheme(reservoir_model(sim_cpu.model)),
            workgroupsize = ka_workgroupsize,
            reduce_memory = reduce_memory)
        if ismissing(group_execution)
            is_cpu = ka_backend isa Jutul.KernelExecution.KernelAbstractions.CPU
            if is_cpu
                group_execution = Dict{Symbol, Jutul.DeviceExecutionMode}(
                    :default => Jutul.SolveFullyOnDevice
                )
            else
                group_execution = Dict{Symbol, Jutul.DeviceExecutionMode}()
                group_execution[:Reservoir] = Jutul.SolveFullyOnDevice
                group_execution[:default] = Jutul.AssembleOnDevice
                if wells_on_device
                    # The execution policy uses model keys, including merged wells.
                    for (key, submodel) in pairs(case.model.models)
                        if model_or_domain_is_well(submodel)
                            group_execution[key] = Jutul.SolveFullyOnDevice
                        end
                    end
                end
            end
        end
        sim = transfer_to_backend(sim_cpu, ka_context;
            group_execution = group_execution,
            mixed_cross_terms_on_host = mixed_cross_terms_on_host,
            do_copy = false
        )
    elseif mode == :default
        # Single-process solve
        if method == :newton
            sim = Simulator(case; sim_kwarg...)
        elseif method == :sequential || method == :si || method == :sfi
            if method == :si || method == :sfi
                extra_kwarg[:sfi] = method == :sfi
            end
            sim = JutulDarcy.Sequential.SequentialSimulator(case; transport_scheme = transport_scheme, sim_kwarg...)
        else
            extra_kwarg[:method] = method
            sim = NLDD.NLDDSimulator(case, nldd_partition; nldd_arg..., sim_kwarg...)
        end
    else
        # MPI/PArray solve
        if method == :newton
            make_sim = (m; kwarg...) -> Simulator(m; sim_kwarg..., kwarg...)
            pbuffer = false
        else
            make_sim = (m; kwarg...) -> NLDD.NLDDSimulator(m; nldd_arg..., sim_kwarg..., kwarg...)
            pbuffer = true
        end
        b = mode_to_backend(mode)
        sim = setup_reservoir_simulator_parray(case, b;
            simulator_constructor = make_sim,
            primary_buffer = pbuffer,
            parray_arg...
        )
    end

    t_base = TimestepSelector(initial_absolute = initial_dt, max = max_timestep,
        decrease = timestep_decrease_on_cut)
    sel = Vector{Any}()
    push!(sel, t_base)
    if timesteps == :auto || timesteps == :iteration
        if isfinite(target_its)
            t_its = IterationTimestepSelector(target_its, offset = offset_its)
            push!(sel, t_its)
        end

        if isfinite(target_ds)
            @assert mode == :default "target_ds is only supported in serial."
            t_sat = VariableChangeTimestepSelector(
                :Saturations, target_ds, relative = false, reduction = :max, model = :Reservoir
                )
            push!(sel, t_sat)
        end
        if isfinite(target_dz)
            @assert mode == :default "target_dz is only supported in serial."
            t_sat = VariableChangeTimestepSelector(
                :OverallMoleFractions, target_dz, relative = false, reduction = :max, model = :Reservoir
                )
            push!(sel, t_sat)
        end
    else
        @assert isnothing(timesteps) || timesteps == :none
    end
    # Config: Linear solver, timestep selection defaults, etc...
    if set_linear_solver
        if info_level < 1
            v = -1
        elseif info_level > 4
            v = 1
        else
            v = 0
        end
        if linear_solver isa Symbol
            extra_ls = (solver = linear_solver,)
        else
            extra_ls = NamedTuple()
        end
        if linear_solver_backend == :auto
            if ka_mode
                linear_solver_backend = :ka
            else
                linear_solver_backend = :cpu
            end
        end
        # KA models have been transferred at this point, so select against the
        # simulator model to make device-specific defaults available. Keep the
        # established model selection for all other execution modes.
        if ka_mode
            solver_model = sim.model
        else
            solver_model = case.model
        end
        extra_kwarg[:linear_solver] = select_reservoir_linear_solver(solver_model, precond;
            backend = linear_solver_backend,
            rtol = rtol,
            extra_ls...,
            linear_solver_arg...,
        )
    elseif isnothing(linear_solver)
        # Nothing
    else
        extra_kwarg[:linear_solver] = linear_solver
    end
    if relaxation isa Bool
        if relaxation
            relaxation = SimpleRelaxation()
        else
            relaxation = NoRelaxation()
        end
    end
    cfg = simulator_config(sim;
        extra_kwarg...,
        timestep_selectors = sel,
        info_level = info_level,
        relaxation = relaxation,
        max_timestep = max_timestep,
        min_timestep = min_timestep,
        timestep_max_increase = timestep_max_increase,
        timestep_max_decrease = timestep_max_decrease,
        failure_cuts_timestep = failure_cuts_timestep,
        max_timestep_cuts = max_timestep_cuts,
        kwarg...
    )
    set_default_cnv_mb!(cfg, sim;
        tol_cnv = tol_cnv,
        tol_mb = tol_mb,
        tol_cnv_well = tol_cnv_well,
        tol_mb_well = tol_mb_well,
        tol_dp_well = tol_dp_well,
        inc_tol_dp_abs = inc_tol_dp_abs,
        inc_tol_dp_rel = inc_tol_dp_rel,
        inc_tol_saturation = inc_tol_saturation,
        inc_tol_dz = inc_tol_dz,
        tol_cnve = tol_cnve,
        tol_eb = tol_eb,
        tol_cnve_well = tol_cnve_well,
        tol_eb_well = tol_eb_well,
        inc_tol_dT = inc_tol_dT,
        tolerances...,
    )
    return (sim, cfg)
end


"""
    simulate_reservoir(state0, model, dt;
        parameters = setup_parameters(model),
        restart = false,
        forces = setup_forces(model),
        validate = true,
        kwarg...
    )
    simulate_reservoir(case;
        kwarg...
    )

Convenience function for simulating a reservoir model. This function internally
calls [`setup_reservoir_simulator`](@ref), simulates the problem and returns a
[`ReservoirSimResult`](@ref). Keyword arguments are passed onto
[`setup_reservoir_simulator`](@ref) and are documented in that function.

You can optionally unpack this result into the most typical desired outputs:

`wellsols, states = simulate_reservoir(...)`

where `wellsols` contains the well results and `states` the reservoir results
(pressure, saturations and so on, in each cell of the reservoir domain).

# Examples
You can restart/resume simulations by both providing the `output_path` argument
and the `restart` argument:
```
# Automatically restart from last solved step and returning the outputs if the simulation was already solved.
result = simulate_reservoir(state0, model, dt, output_path = "/some/path", restart = true)

# Restart from step 5
result = simulate_reservoir(state0, model, dt, output_path = "/some/path", restart = 5)

# Start from the beginning (default)
result = simulate_reservoir(state0, model, dt, output_path = "/some/path", restart = false)
```

"""
function simulate_reservoir(state0, model, dt;
        parameters = setup_parameters(model),
        forces = setup_forces(model),
        kwarg...
    )
    case = JutulCase(model, dt, forces, state0 = state0, parameters = parameters)
    return simulate_reservoir(case; kwarg...)
end

"""
    reservoir_simulation_input_defaults(case_or_input_data, key::Symbol)

Return the default for a simulator keyword from a case's original input data.
Supported keys are `initial_dt`, `max_timestep`, `min_timestep`,
`timestep_max_increase`, `timestep_max_decrease`, `timestep_decrease_on_cut`, `tol_cnv`
and `tol_mb`. Overload this function for other input formats. Without recognized
settings, the normal `setup_reservoir_simulator` defaults apply. Eclipse TUNING
contributes the initial timestep and convergence settings; subsequent schedule
changes are not supported.
"""
function reservoir_simulation_input_defaults(case::JutulCase, key::Symbol)
    return reservoir_simulation_input_defaults(case.input_data, key)
end

function reservoir_simulation_input_defaults(input_data, key::Symbol)
    return reservoir_simulation_input_defaults(nothing, key)
end

function reservoir_simulation_input_defaults(::Nothing, key::Symbol)
    defaults = (
        initial_dt = si_unit(:day),
        max_timestep = si_unit(:year),
        min_timestep = 0.0,
        timestep_max_increase = 10.0,
        timestep_max_decrease = 0.1,
        timestep_decrease_on_cut = 2.0,
        tol_cnv = 1e-3,
        tol_mb = 1e-7,
    )
    return defaults[key]
end

function reservoir_simulation_input_defaults(input_data::AbstractDict, key::Symbol)
    default = reservoir_simulation_input_defaults(nothing, key)
    schedule = get(input_data, "SCHEDULE", nothing)
    isnothing(schedule) && return default
    steps = get(schedule, "STEPS", [])
    isempty(steps) && return default
    tuning = get(first(steps), "TUNING", nothing)
    isnothing(tuning) && return default
    record, item = (
        initial_dt = (1, 1),
        max_timestep = (1, 2),
        min_timestep = (1, 3),
        timestep_max_increase = (1, 5),
        timestep_max_decrease = (1, 6), # TSFMIN
        timestep_decrease_on_cut = (1, 7), # TSFCNV
        tol_cnv = (2, 2), # TRGCNV
        tol_mb = (2, 3), # TRGMBE
    )[key]
    # Older GeoEnergyIO versions only retained the first record as a flat vector.
    if first(tuning) isa Number
        record == 1 || return default
    else
        record <= length(tuning) || return default
        tuning = tuning[record]
    end
    item <= length(tuning) || return default
    value = tuning[item]
    if key == :timestep_decrease_on_cut
        # TSFCNV multiplies a failed timestep; TimestepSelector divides by decrease.
        value = 1/value
    end
    return value
end

warn_unsupported_tuning(input_data) = nothing

function warn_unsupported_tuning(input_data::AbstractDict)
    schedule = get(input_data, "SCHEDULE", nothing)
    isnothing(schedule) && return nothing
    steps = get(schedule, "STEPS", [])
    if any(step -> haskey(step, "TUNING"), Iterators.drop(steps, 1))
        jutul_message("TUNING", "Only initial timestep and convergence settings are supported; later TUNING changes are ignored.", color = :yellow)
    end
    return nothing
end

function simulate_reservoir(case::JutulCase;
        config = missing,
        restart = false,
        simulator = missing,
        states = Vector{Jutul.JUTUL_OUTPUT_TYPE}(),
        reports = [],
        validate = true,
        wells_on_device::Bool = false,
        merge_wells::Bool = wells_on_device,
        kwarg...
    )
    if merge_wells
        case = merge_similar_wells(case)
    end
    (; model, forces, dt) = case
    if ismissing(simulator)
        sim, config_new = setup_reservoir_simulator(case;
            wells_on_device = wells_on_device,
            kwarg...
        )
        if ismissing(config)
            config = config_new
        end
        extra_arg = NamedTuple()
    else
        sim = simulator
        # May have been passed kwarg that should be accounted for
        if length(kwarg) > 0
            config = copy(config)
            for (k, v) in kwarg
                config[k] = v
            end
        end
        extra_arg = (state0 = case.state0, parameters = case.parameters)
        @assert !ismissing(config) "If simulator is provided, config must also be provided"
    end
    if validate
        CaseValidation.validate(case, info_level = config[:info_level]-1)
    end
    result = simulate!(sim, dt;
        forces = forces,
        config = config,
        restart = restart,
        start_date = case.start_date,
        states = states,
        reports = reports,
        extra_arg...,
    )
    if sim isa Jutul.PArraySimulator && sim.storage[:number_of_processes] > 1 && isnothing(config[:output_path])
        # Without output_path each rank only holds its own cells and wells, so
        # there are no global states to build well results from.
        if sim.storage[:is_main_process] && length(result.states) > 0
            jutul_message("MPI", "States and well results are only available when output_path is set.", color = :yellow)
        end
        empty!(result.states)
    end
    return ReservoirSimResult(model, result, forces; simulator = sim, config = config, start_date = case.start_date)
end

system_uses_cnv_mb(system::JutulSystem) = false
system_uses_cnv_mb(system::SinglePhaseSystem) = true
system_uses_cnv_mb(system::ImmiscibleSystem) = true
system_uses_cnv_mb(system::BlackOilSystem) = true
system_uses_cnv_mb(system::CompositionalSystem) = true

function set_default_cnv_mb!(cfg::JutulConfig, sim::JutulSimulator; kwarg...)
    set_default_cnv_mb!(cfg, sim.model; kwarg...)
end

function set_default_cnv_mb!(cfg, model; kwarg...)
    set_default_cnv_mb_inner!(cfg[:tolerances], model; kwarg...)
end

function set_default_cnv_mb_inner!(tol, model;
        tol_cnv = 1e-3,
        tol_mb = 1e-7,
        tol_mb_well = 1e-3,
        tol_cnv_well = 1e-2,
        tol_dp_well = 1e-3,
        tol_control = missing,
        inc_tol_dz = Inf,
        inc_tol_saturation = Inf,
        tol_cnve = tol_cnv,
        tol_eb = tol_mb,
        tol_cnve_well = 10*tol_cnve,
        tol_eb_well = 1e4*tol_eb,
        inc_tol_dp_rel = missing,
        inc_tol_dp_abs = missing,
        inc_tol_dT = Inf,
    )
    is_pressure_model = haskey(model.equations, :pressure)
    if is_pressure_model
        label = :pressure
    else
        label = :mass_conservation
    end
    if ismissing(inc_tol_dp_abs)
        if is_pressure_model
            inc_tol_dp_abs = 0.1 # 0.1 MPa = 1 bar
        else
            inc_tol_dp_abs = Inf
        end
    end
    if ismissing(inc_tol_dp_rel)
        if is_pressure_model
            inc_tol_dp_rel = 1e-3
        else
            inc_tol_dp_rel = Inf
        end
    end
    sys = model.system
    if sys isa FacilitySystem && haskey(model.equations, :control_equation)
        if ismissing(tol_control)
            # A surface rate in Float32 can have a few milliday units of
            # roundoff after the control equation's per-day scaling.
            if Jutul.float_type(model.context) === Float32
                tol_control = 1e-2
            else
                tol_control = 1e-3
            end
        end
        tol[:control_equation] = (Abs = tol_control,)
    end
    if system_uses_cnv_mb(sys)
        is_well = model_or_domain_is_well(model)
        if is_well
            if physical_representation(model) isa SimpleWell
                mb, eb = Inf, Inf
            else
                tol[:potential_balance] = (AbsMax = tol_dp_well,)
                mb, eb = tol_mb_well, tol_eb_well
            end
            cnv, cnve = tol_cnv_well, tol_cnve_well
        else
            cnv, cnve = tol_cnv, tol_cnve
            mb, eb = tol_mb, tol_eb
        end

        tol[:mass_conservation] = (
            CNV = cnv,
            MB = mb,
            increment_dp_abs = inc_tol_dp_abs,
            increment_dp_rel = inc_tol_dp_rel,
            increment_dz = inc_tol_dz,
            increment_saturation = inc_tol_saturation,
        )
        if haskey(model.equations, :energy_conservation)
            tol[:energy_conservation] = (
                CNV = cnve,
                EB = eb,
                increment_dT = inc_tol_dT
            )
        end
    end
end

function set_default_cnv_mb!(cfg, model::MultiModel; kwarg...)
    for (k, m) in pairs(model.models)
        set_default_cnv_mb_inner!(cfg[:tolerances][k], m; kwarg...)
    end
end

function setup_reservoir_cross_terms!(model::MultiModel)
    rmodel = reservoir_model(model)
    has_flow = rmodel.system isa MultiPhaseSystem
    has_thermal = haskey(rmodel.equations, :energy_conservation)
    conservation = :mass_conservation
    energy = :energy_conservation
    handled_closed_loops = Vector{String}(undef, 0)
    for (k, m) in pairs(model.models)
        if k == :Reservoir
            # These are set up from wells via symmetry
        elseif m.domain isa WellGroup
            well_groups = Dict{Symbol, Vector{Symbol}}()
            for target_well in m.domain.well_symbols
                resolved_target_well = WellMerging.merged_well_key(model, target_well)
                names = get!(well_groups, resolved_target_well, Symbol[])
                push!(names, target_well)
            end
            for (resolved_target_well, names) in pairs(well_groups)
                resolved_target_model = model.models[resolved_target_well]
                resolved_target_domain = physical_representation(resolved_target_model)
                facility_cells = [get_well_position(m.domain, name) for name in names]
                well_cells = [WellMerging.well_top_node(resolved_target_domain, name) for name in names]
                if has_flow
                    ct = WellFromFacilityFlowCT(names, facility_cells, well_cells)
                    add_cross_term!(model, ct, target = resolved_target_well, source = k, equation = conservation)

                    ct = FacilityFromWellBottomHolePressureCT(names, facility_cells, well_cells)
                    add_cross_term!(model, ct, target = k, source = resolved_target_well, equation = :bottom_hole_pressure_equation)

                    ct = FacilityFromWellSurfaceComponentRatesCT(names, facility_cells, well_cells)
                    add_cross_term!(model, ct, target = k, source = resolved_target_well, equation = :surface_component_rates_equation)
                end
                if has_thermal
                    ct = WellFromFacilityThermalCT(names, facility_cells, well_cells)
                    add_cross_term!(model, ct, target = resolved_target_well, source = k, equation = energy)

                    ct = FacilityFromWellTemperatureCT(names, facility_cells, well_cells)
                    add_cross_term!(model, ct, target = k, source = resolved_target_well, equation = :temperature_equation)

                    ct = FacilityFromWellEnthalpyCT(names, facility_cells, well_cells)
                    add_cross_term!(model, ct, target = k, source = resolved_target_well, equation = :enthalpy_equation)
                end
            end
        else
            g = physical_representation(m.domain)
            if g isa WellDomain
                # WI = vec(g.perforations.WI)
                rc = vec(g.perforations.reservoir)
                wc = vec(g.perforations.self)
                # Put these over in cross term
                if has_flow
                    ct = ReservoirFromWellFlowCT(rc, wc)
                    add_cross_term!(model, ct, target = :Reservoir, source = k, equation = conservation)
                end
                if has_thermal
                    ct = ReservoirFromWellThermalCT(rc, wc)
                    add_cross_term!(model, ct, target = :Reservoir, source = k, equation = energy)
                    if model_energy_formulation(m) != model_energy_formulation(rmodel)
                        throw(ArgumentError("Well $k and the reservoir must use the same energy formulation."))
                    end
                end
                is_closed_loop = g isa MultiSegmentWell &&
                    m.data_domain.representation.type == :closed_loop
                if is_closed_loop
                    # Deprecated: Closed-loop wells should be set up as a
                    # single merged well (see `merge_well_domains`), where
                    # the supply and return parts are connected by a well
                    # segment instead of these cross terms.
                    # TODO: Avoid hard-coded index for BTES bottom cell
                    name = string(k)
                    if !contains(name, "_supply")
                        continue
                    end
                    cl_name = replace(name, "_supply" => "")
                    if cl_name in handled_closed_loops
                        continue
                    end
                    Base.depwarn("Coupling closed-loop wells of type :closed_loop \
                        ($(cl_name)_supply and $(cl_name)_return) by cross terms is \
                        deprecated and will be removed in a future release. Set up \
                        closed-loop wells as a single merged well (see \
                        `JutulDarcy.WellMerging.merge_well_domains`) where the supply \
                        and return parts are connected by a well segment.",
                        :setup_reservoir_cross_terms!, force = true)

                    supply_well = Symbol(cl_name*"_supply")
                    return_well = Symbol(cl_name*"_return")
                    supply_nodes = g.end_nodes
                    g_return = physical_representation(model.models[return_well])
                    return_nodes = g_return.end_nodes
                    wc_return = vec(g_return.perforations.self)
                    ct_mass = JutulDarcy.ClosedLoopSupplyToReturnMassCT(supply_nodes, return_nodes)
                    ct_energy = JutulDarcy.ClosedLoopSupplyToReturnEnergyCT(supply_nodes, return_nodes)
                    add_cross_term!(model, ct_mass, target = return_well, source = supply_well, equation = conservation)
                    add_cross_term!(model, ct_energy, target = return_well, source = supply_well, equation = energy)

                    push!(handled_closed_loops, cl_name)
                end
            end
        end
    end
end

function reservoir_multimodel(model::MultiModel; kwarg...)
    # The multimodel is a reservoir multimodel if there exists a submodel named Reservoir
    @assert haskey(model.models, :Reservoir)
    return model
end

function reservoir_multimodel(models::AbstractDict;
        specialize = false,
        split_wells = false,
        immutable_model = false,
        assemble_wells_together = haskey(models, :Facility),
        groups = missing
    )
    res_model = models[:Reservoir]
    secondary_scheme = Jutul.secondary_scheme(res_model)
    is_block(x) = Jutul.is_cell_major(matrix_layout(x.context))
    block_backend = is_block(res_model)
    n = length(models)
    if ismissing(groups)
        if block_backend && n > 1
            if  !(split_wells == true) || assemble_wells_together
                groups = repeat([2], n)
                for (i, k) in enumerate(keys(models))
                    m = models[k]
                    if is_block(m)
                        groups[i] = 1
                    end
                end
            else
                groups = repeat([1], n)
                gpos = 1
                pos = 2
                wno = 1
                mkeys = collect(keys(models))
                nw = 1
                for (k, m) in models
                    if endswith(String(k), "_ctrl")
                        nw += 1
                    end
                end
                if split_wells == :threads
                    npartition = Threads.nthreads()
                else
                    npartition = nw
                end
                p = Jutul.partition_linear(npartition, nw)
                for (k, m) in models
                    if k != :Reservoir
                        sk = String(k)
                        if endswith(sk, "_ctrl")
                            wk = Symbol(sk[1:end-5])
                            wpos = findfirst(isequal(wk), mkeys)
                            if false
                                g = pos
                            else
                                g = p[wno]+1
                            end
                            groups[wpos] = g
                            groups[gpos] = g
                            pos += 1
                            wno += 1
                        end
                    end
                    gpos += 1
                end
            end
            red = :schur_apply
            outer_context = DefaultContext(secondary_scheme = secondary_scheme)
        else
            outer_context = models[:Reservoir].context
            groups = nothing
            red = nothing
        end
    else
        outer_context = DefaultContext(secondary_scheme = secondary_scheme)
        red = :schur_apply
    end
    models = convert_to_immutable_storage(models)
    model = MultiModel(models, groups = groups, context = outer_context,
        reduction = red, specialize = specialize)
    setup_reservoir_cross_terms!(model)
    if immutable_model
        model = convert_to_immutable_storage(model)
    end
    return model
end

"""
    setup_reservoir_forces(model; control = nothing, limits = nothing, set_default_limits = true, <keyword arguments>)

Set up driving forces for a reservoir model with wells
"""
function setup_reservoir_forces(model::MultiModel;
        control = nothing,
        limits = nothing,
        set_default_limits = true,
        bc = nothing,
        sources = nothing,
        kwarg...
    )
    submodels = model.models
    has_facility = any(x -> isa(x.domain, WellGroup), values(submodels))
    has_no_controls = isnothing(control) || isempty(control)
    has_no_limits = isnothing(limits) || isempty(limits)
    no_well_controls = has_no_controls && has_no_limits
    if !isnothing(bc) && !(bc isa AbstractVector)
        bc = [bc]
    end
    if !isnothing(sources) && !(sources isa AbstractVector)
        sources = [sources]
    end
    validate_source_terms(sources)
    reservoir_forces = (bc = bc, sources = sources)
    (no_well_controls || has_facility) || error("Model must have facility when well controls are provided.")
    if haskey(submodels, :Facility)
        # Unified facility for all wells
        facility = model.models.Facility

        surface_forces = setup_forces(facility,
            control = control,
            limits = limits,
            set_default_limits = set_default_limits
        )
        # Set up forces for the whole model.
        out = setup_forces(model, Facility = surface_forces; kwarg..., Reservoir = reservoir_forces)
    else
        new_forces = Dict{Symbol, Any}()
        for k in well_symbols(model)
            if !isnothing(control)
                ctrl_symbol = Symbol("$(k)_ctrl")
                @assert haskey(submodels, ctrl_symbol) "Controller for well $k must be present with the name $ctrl_symbol"
                subctrl = Dict{Symbol, Any}()
                subctrl[k] = control[k]
                sublimits = Dict{Symbol, Any}()
                if !isnothing(limits) && haskey(limits, k)
                    sublimits[k] = limits[k]
                else
                    sublimits[k] = nothing
                end
                facility = submodels[ctrl_symbol]
                new_forces[ctrl_symbol] = setup_forces(facility,
                    control = subctrl,
                    limits = sublimits,
                    set_default_limits = set_default_limits,
                    check = true
                )
            end
        end
        out = setup_forces(model; pairs(new_forces)..., kwarg..., Reservoir = reservoir_forces)
    end
    return out
end


"""
    full_well_outputs(model, states, forces; targets = available_well_targets(model.models.Reservoir))

Get the full set of well outputs after a simulation has occurred, for plotting or other post-processing.
"""
function full_well_outputs(model, states, forces; targets = missing)
    rmodel = reservoir_model(model)
    if ismissing(targets)
        targets = available_well_targets(rmodel)
    end
    cnames = component_names(rmodel.system)
    has_temperature = length(states) > 0 && haskey(first(states)[:Reservoir], :Temperature)
    well_t = Dict{Symbol, AbstractVector}
    out = Dict{Symbol, well_t}()
    for w in well_symbols(model)
        outw = well_t()
        for t in targets
            outw[translate_target_to_symbol(t(1.0))] = well_output(model, states, w, forces, t)
        end
        outw[:mass_rate] = well_output(model, states, w, forces, :TotalSurfaceMassRate)
        outw[:control] = well_output(model, states, w, forces, :control)
        outw[:factor] = well_output(model, states, w, forces, :factor)
        if has_temperature
            key = WellMerging.merged_well_key(model, w)
            cell = WellMerging.well_top_node(physical_representation(model.models[key]), w)
            outw[:temperature] = map(s -> s[key][:Temperature][cell], states)
        end
        for (i, cname) in enumerate(cnames)
            outw[Symbol("$(cname)_mass_rate")] = well_output(model, states, w, forces, i)
        end
        if haskey(outw, :lrat) && haskey(outw, :wrat)
            outw[:wcut] = outw[:wrat]./outw[:lrat]
        end
        if haskey(outw, :orat) && haskey(outw, :grat)
            outw[:gor] = ifelse.(abs.(outw[:orat]) .> 1e-12,
                abs.(outw[:grat])./max.(abs.(outw[:orat]), 1e-12), 0.0)
        end
        out[w] = outw
    end
    return out
end

"""
    well_output(model, states, well_symbol, forces, target = BottomHolePressureTarget)

Get a specific well output from a valid operational target once a simulation is completed an `states` are available.
"""
function well_output(model::MultiModel, states, well_symbol, forces, target = BottomHolePressureTarget)
    n = length(states)

    if haskey(model.models, :Facility)
        well_number = get_well_position(model.models[:Facility].domain, well_symbol)
    else
        well_number = 1
    end
    well_key = WellMerging.merged_well_key(model, well_symbol)
    well_model = model.models[well_key]
    top_node = WellMerging.well_top_node(physical_representation(well_model), well_symbol)
    rhoS_o = reference_densities(well_model.system)

    to_target(t::DataType) = t(1.0)
    to_target(t::Type) = t(1.0)
    to_target(t::Symbol) = t
    to_target(t::Int) = t

    target_limit = to_target(target)
    if target == :control
        d = Symbol[]
        for (i, state) = enumerate(states)
            ctrl_grp = Symbol("$(well_symbol)_ctrl")
            if haskey(state, ctrl_grp)
                cfg = state[ctrl_grp][:WellGroupConfiguration]
            else
                cfg = state[:Facility][:WellGroupConfiguration]
            end
            ctrl = cfg.operating_controls[well_symbol]
            if ctrl isa DisabledControl
                t = :disabled
            else
                t = translate_target_to_symbol(ctrl.target)
            end
            push!(d, t)
        end
    else
        d = zeros(n)
        for (i, state) = enumerate(states)
            well_state = state[well_key]
            well_state = convert_to_immutable_storage(well_state)
            ctrl_grp = Symbol("$(well_symbol)_ctrl")
            if haskey(state, ctrl_grp)
                fstate = convert_to_immutable_storage(state[ctrl_grp])
                fmodel = model.models[ctrl_grp]
                q_t = only(fstate[:TotalSurfaceMassRate])
            else
                fstate = convert_to_immutable_storage(state[:Facility])
                fmodel = model.models[:Facility]
                q_t = fstate[:TotalSurfaceMassRate][well_number]
            end
            if forces isa AbstractVector
                force = forces[i]
            else
                force = forces
            end
            if haskey(force, :outer)
                force = force.outer
            end
            if haskey(force, :Facility)
                gforce = force[:Facility]
            else
                gforce = force[Symbol("$(well_symbol)_ctrl")]
            end
            control = gforce.control[well_symbol]
            if target == :TotalSurfaceMassRate
                d[i] = q_t
            elseif target == :factor
                d[i] = value(effective_surface_rate(1.0, control))
            elseif target isa Int
                # Shorthand for component mass rate
                pos = get_well_position(fmodel.domain, well_symbol)
                d[i] = fstate[:SurfaceComponentRates][target, pos]
            else
                if q_t == 0 || control isa DisabledControl
                    current_control = DisabledControl()
                    if target == BottomHolePressureTarget
                        v = well_state.Pressure[top_node]
                    else
                        v = 0.0
                    end
                    d[i] = v
                else
                    current_control = replace_target(control, target_limit)
                    cond = FacilityVariablesForWell(fmodel, fstate, well_symbol, drop_ad = true)
                    v = well_target_value(current_control, target_limit, cond, well_model, fmodel, fstate)
                    d[i] = v
                end
            end
        end
    end
    return d
end

"""
    well_symbols(model::MultiModel)

Get the keys of a `MultiModel` models that correspond to well models.
"""
function well_symbols(model::MultiModel)
    models = model.models
    symbols = Vector{Symbol}()
    for (k, m) in pairs(models)
        D = m.domain
        if isa(physical_representation(D), WellDomain)
            w = physical_representation(D)
            if !(w isa Union{SimpleWell, MultiSegmentWell}) || isnothing(w.multiwell)
                push!(symbols, k)
            else
                append!(symbols, w.multiwell.names)
            end
        end
    end
    return symbols
end

function wellgroup_symbols(model::MultiModel)
    models = model.models
    symbols = Vector{Symbol}()
    for (k, m) in pairs(models)
        D = m.domain
        if isa(D, WellControllerDomain)
            push!(symbols, k)
        end
    end
    return symbols
end

function available_well_targets(model)
    phases = get_phases(model.system)
    targets = [BottomHolePressureTarget, SurfaceLiquidRateTarget, TotalRateTarget, TotalMassRateTarget]
    if AqueousPhase() in phases
        push!(targets, SurfaceLiquidRateTarget)
        push!(targets, SurfaceWaterRateTarget)
    end
    if LiquidPhase() in phases
        push!(targets, SurfaceLiquidRateTarget)
        push!(targets, SurfaceOilRateTarget)
    end
    if VaporPhase() in phases
        push!(targets, SurfaceGasRateTarget)
    end
    return unique(targets)
end

function partitioner_input(model_or_domain::Union{JutulModel, DataDomain}, parameters = missing;
        conn = :trans,
        preserve_faults = true,
        well_padding = 0
    )
    res = reservoir_domain(model_or_domain)
    N = res[:neighbors]
    if ismissing(parameters)
        trans = ones(Float64, size(res[:neighbors], 2))
        else
        if haskey(parameters, :Reservoir)
            parameters = parameters[:Reservoir]
        end
        trans = parameters[:Transmissibilities]
    end
    nf = size(N, 2)
    length(trans) == nf || error("Transmissibilities must have length equal to number of neighbor connections in reservoir domain. Found $(length(trans)) transmissibilities and $nf neighbor connections.")
    if preserve_faults
        mesh = reservoir_mesh(res)
        faults = get_faults(mesh)
        if !ismissing(faults)
            keep = [true for i in 1:nf]
            for (name, fault) in faults
                keep[fault] .= false
            end
            N = N[:, keep]
            trans = trans[keep]
        end
    end
    if conn == :unit
        T = ones(Int, size(N, 2))
    else
        trans = max.(trans, 1e-20)
        if conn == :trans
            T = Base.copy(trans)
            T = length(T)*T./sum(T)
            T = Int.(ceil.(T))
        elseif conn == :logtrans
            T = log10.(trans)
            offset = maximum(abs, T) + 1
            @. T += offset
            T = Int.(ceil.(T))
        else
            error("conn must be one of :trans, :unit or :logtrans, was $conn")
        end
    end
    groups = partitioner_well_groups(model_or_domain)
    groups = pad_partitioner_groups(groups, N, well_padding)
    return (N, T, groups)
end

"""
    pad_partitioner_groups(groups, N, layers)

Extend each group of cells with `layers` layers of neighboring cells in the
graph given by the neighbor list `N`. Groups that overlap after padding are
merged into one group. Used to keep wells away from the boundaries of the
blocks of a partition.
"""
function pad_partitioner_groups(groups, N, layers::Int)
    if layers < 1 || isempty(groups)
        return groups
    end
    nc = maximum(N)
    ng = length(groups)
    # Cell connectivity, including the cell itself
    l, r = N[1, :], N[2, :]
    M = sparse(vcat(l, r, 1:nc), vcat(r, l, 1:nc), 1, nc, nc)
    # Column g of V indicates the cells of group g
    rows = reduce(vcat, groups)
    cols = reduce(vcat, [fill(g, length(c)) for (g, c) in enumerate(groups)])
    V = sparse(rows, cols, 1, nc, ng)
    for _ in 1:layers
        V = Int.(M*V .> 0)
    end
    # Merge groups that share cells: C[i, j] is true if group i and j are
    # connected through overlapping groups (transitive closure).
    C = V'*V .> 0
    while true
        C_next = C*C .> 0
        C_next == C && break
        C = C_next
    end
    return unique([findall(V*C[:, g] .> 0) for g in 1:ng])
end

function partitioner_well_groups(model::MultiModel)
    groups = Vector{Vector{Int}}()
    for (k, m) in pairs(model.models)
        wg = physical_representation(m.domain)
        if wg isa WellDomain
            rcells = vec(Int.(wg.perforations.reservoir))
            push!(groups, rcells)
        end
    end
    return groups
end

function partitioner_well_groups(model_or_domain)
    return Vector{Vector{Int}}()
end

function reservoir_partition(model::MultiModel, p)
    !haskey(model.models, :Facility) || throw(ArgumentError("Cannot partition model if split_wells = false in setup_reservoir_model"))
    p_res = SimplePartition(p)
    models = model.models
    function model_is_well(m)
        d = physical_representation(m.domain)
        return isa(d, JutulDarcy.WellDomain)
    end
    wpart = Dict()
    for key in keys(models)
        m = models[key]
        if model_is_well(m)
            wg = physical_representation(m.domain)
            wc = wg.perforations.reservoir
            unique_part_wcells = unique(p[wc])
            @assert length(unique_part_wcells) == 1 "All cells of well $key must be in the same partitioned block. Found: $unique_part_wcells for cells $wc = $(p[wc])"
            wpart[key] = first(unique_part_wcells)
        end
    end
    part = Dict{Symbol, Any}()
    for key in keys(models)
        m = models[key]
        if key == :Reservoir
            part[key] = p_res
        elseif model_is_well(m)
            part[key] = wpart[key]
        else
            # Well group, probably?
            s = Symbol(string(key)[1:end-5])
            part[key] = wpart[s]
        end
    end
    return SimpleMultiModelPartition(part, :Reservoir)
end

function reservoir_partition(model, p)
    return SimplePartition(p)
end

function Base.iterate(t::ReservoirSimResult)
    return (t.wells, :wells)
end

function Base.iterate(t::ReservoirSimResult, state)
    if state == :states
        return (t.time, nothing)
    else
        @assert state == :wells "Unapck syntax: ws, states, t = res_result"
        return (t.states, :states)
    end
end

Base.lastindex(t::ReservoirSimResult) = :states

function Base.show(io::IO, ::MIME"text/plain", sr::ReservoirSimResult)
    # return 
    function print_keys(prefix, el)
        for k in keys(el)
            v = el[k]
            if v isa AbstractDict
                print(io, "$prefix:$k\n")
                print_keys("  $prefix", v)
            else
                if v isa AbstractVecOrMat
                    s = " of size $(size(v))"
                else
                    s = ""
                end
                print(io, "$prefix:$k => $(typeof(v))$s\n")
            end
        end
    end
    # fmt = raw"u. dd Y H:mm"

    states = sr.states
    n = length(states)
    print(io, sr)
    print(io, ":\n")
    if n > 0
        wells = sr.wells.wells
        wk = keys(wells)
        nw = length(wk)
        print(io, "\n  wells ($nw present):\n")
        if nw > 0
            for k in wk
                print(io, "    :$k\n")
            end
            print(io, "    Results per well:\n")
            print_keys("       ", wells[first(wk)])
        end
        el = first(states)
        print(io, "\n  states (Vector with $n entries, reservoir variables for each state)\n")
        print_keys("    ", el)
    end
    print(io, "\n  time (report time for each state)\n     $(typeof(sr.time)) of length $n\n")
    print(io, "\n  result (extended states, reports)\n     $(sr.result)\n")
    extra_keys = keys(sr.extra)
    print(io, "\n  extra\n     $(typeof(sr.extra)) with ")
    if length(extra_keys) == 0
        print(io, "with no data.\n")
    else
        ek = join(extra_keys, ", :")
        print(io, "keys :$ek\n")
    end
    Jutul.print_sim_result_timing(io, sr.result)
end

function Base.show(io::IO, sr::ReservoirSimResult)
    n = length(sr.states)
    if n == 1
        s = "entry"
    else
        s = "entries"
    end
    print(io, "ReservoirSimResult with $n $s")
end

"""
    generate_phase_indices(phases, canonical = (a = AqueousPhase(), l = LiquidPhase(), v = VaporPhase()))

Generate mapping for canonical ordering of phases.
"""
function generate_phase_indices(phases, canonical = (a = AqueousPhase(), l = LiquidPhase(), v = VaporPhase()))
    phase_ind_dict = OrderedDict()
    for (s, ph) in pairs(canonical)
        pos = findfirst(isequal(ph), phases)
        if !isnothing(pos)
            phase_ind_dict[s] = pos
        end
    end
    return NamedTuple(pairs(phase_ind_dict))
end

"""
    reservoir_groups_for_printing(model::MultiModel)

Break down the standard reservoir simulator model into groups based on if they
are the reservoir, wells, facility or something else.
"""
function reservoir_groups_for_printing(model::MultiModel)
    groups = Vector{Tuple{Symbol, Vector{Symbol}}}()

    rgroup = (:Reservoir, [:Reservoir])
    wgroup = (:Wells, Symbol[])
    fgroup = (:Facility, Symbol[])

    push!(groups, rgroup)
    push!(groups, wgroup)
    push!(groups, fgroup)

    for (k, m) in pairs(model.models)
        d = m.domain
        if d isa Jutul.DiscretizedDomain
            d = m.domain.representation
        end
        if k == :Reservoir
            continue
        elseif d isa JutulDarcy.WellDomain
            push!(wgroup[2], k)
        elseif d isa JutulDarcy.WellControllerDomain
            push!(fgroup[2], k)
        else
            push!(groups, (k, [k]))
        end
    end
    return groups
end

"""
    reservoir_transmissibility(d::DataDomain)
    reservoir_transmissibility(d::DataDomain; version = :xyz)

Special transmissibility function for reservoir simulation that handles
additional complexity present in industry grade models such as fault
multipliers, net-to-gross etc. The input should be a `DataDomain` instance
returned from [`reservoir_domain`](@ref)

The keyword argument `version` can be `:xyz` for permeability tensors that are
aligned with coordinate directions or `:ijk` to interpreted the permeability as
a diagonal tensor aligned with the logical grid directions. The latter choice is
only meaningful for a diagonal tensor. The `:ijk` option will be automatically
selected automatically if the `:ijk_permeability` flag is set in the domain
(`d[:ijk_permeability, NoEntity()] = true`).
"""
function reservoir_transmissibility(d::DataDomain; version = missing)
    if ismissing(version)
        if get(d, :ijk_permeability, false)
            version = :ijk
        else
            version = :xyz
        end
    end
    nf = number_of_faces(d)
    has_nnc = haskey(d, :nnc)
    if has_nnc
        nnc = d[:nnc]
        nnc::NonNeighboringConnections
        num_nnc = length(nnc.trans_flow)
    else
        nnc = missing
        num_nnc = 0
    end

    function apply_ntg!(T_hf, ntg, facepos, face_is_vertical)
        for (c, ntg) in enumerate(ntg)
            for fp in facepos[c]:(facepos[c+1]-1)
                if face_is_vertical[faces[fp]]
                    T_hf[fp] *= ntg
                end
            end
        end
    end
    function fig_negative_trans!(T_hf, faceno)
        neg_count = 0
        for (i, T_hf_i) in enumerate(T_hf)
            if faceno[i] > nf - num_nnc
                continue
            end
            neg_count += T_hf_i < 0
            T_hf[i] = abs(T_hf_i)
        end
        # We only warn for significant amounts of negative transmissibilities, since
        # a few negative values is normal for reservoir grids.
        if neg_count > 0.1*length(T_hf)
            tran_tot = length(T_hf)
            perc = round(100*neg_count/tran_tot, digits = 2)
            jutul_message("Transmissibility", "Replaced $neg_count negative half-transmissibilities (out of $tran_tot, $perc%) with their absolute value.")
        end
        return T_hf
    end
    function fix_bad_trans!(T_hf, faceno)
        bad_count = 0
        for (i, T_hf_i) in enumerate(T_hf)
            if faceno[i] > nf - num_nnc
                continue
            end
            i_is_bad = !isfinite(T_hf_i)
            T_hf[i] = ifelse(i_is_bad, 0.0, T_hf_i)
            bad_count += i_is_bad
        end
        if bad_count > 0
            tran_tot = length(T_hf)
            perc = round(100*bad_count/tran_tot, digits = 2)
            jutul_message("Transmissibility", "Replaced $bad_count non-finite half-transmissibilities (out of $tran_tot, $perc%) with zero.")
        end
        return T_hf
    end
    g = physical_representation(d)
    N = d[:neighbors]
    nc = number_of_cells(d)
    faces, facepos = get_facepos(N, nc)
    facesigns = Jutul.get_facesigns(N, faces, facepos, nc)

    if version == :ijk
        face_dir = get_ijk_face_dir(g, N)
    else
        face_dir = missing
    end
    T_hf = compute_half_face_trans(
        d[:cell_centroids],
        d[:face_centroids],
        d[:normals],
        d[:areas],
        d[:permeability],
        faces, facepos, facesigns,
        version = version,
        face_dir = face_dir,
        half_face_centroids = get(d, :half_face_centroids, missing)
    )
    nf = number_of_faces(d)
    fig_negative_trans!(T_hf, faces)
    fix_bad_trans!(T_hf, faces)
    if haskey(d, :net_to_gross)
        # Net to gross applies to vertical trans only
        otag = get_mesh_entity_tag(g, Faces(), :orientation, throw = false)
        if !ismissing(otag)
            # Use tags if provided
            face_is_vertical = map(1:nf) do face
                return mesh_entity_has_tag(g, Faces(), :orientation, :vertical, face)
            end
        elseif g isa CartesianMesh
            # Cartesian mesh is simple
            k_index = map(c -> cell_ijk(g, c), 1:nc)
            face_is_vertical = map(1:nf) do face
                l, r = N[:, face]
                return k_index[l] == k_index[r]
            end
        else
            # Fall back to normals
            normals = d[:normals]
            face_is_vertical = map(1:nf) do face
                nx, ny, nz = normals[:, face]
                return abs(nz) < max(abs(nx), abs(ny))
            end
        end
        apply_ntg!(T_hf, d[:net_to_gross], facepos, face_is_vertical)
    end
    T = compute_face_trans(T_hf, N)
    if haskey(d, :transmissibility_multiplier, Faces())
        tm = d[:transmissibility_multiplier]
        @. T *= tm
    end
    if haskey(d, :transmissibility_override, Faces())
        for (f, v) in enumerate(d[:transmissibility_override])
            if isfinite(v)
                T[f] = v
            end
        end
    end
    if haskey(d, :numerical_aquifers)
        aquifers = d[:numerical_aquifers]
        bnd_areas = d[:boundary_areas]
        bnd_centroids = d[:boundary_centroids]
        cell_centroids = d[:cell_centroids]
        D = size(cell_centroids, 1)
        point_t = SVector{D, eltype(cell_centroids)}

        if haskey(d, :net_to_gross)
            ntg = d[:net_to_gross]
        else
            ntg = ones(nc)
        end
        T, num_aquifer_faces = set_aquifer_transmissibilities!(
            T,
            g, d[:permeability], ntg,
            aquifers,
            reinterpret(point_t, cell_centroids),
            reinterpret(point_t, bnd_centroids),
            d[:boundary_neighbors],
            bnd_areas
        )
    else
        num_aquifer_faces = 0
    end

    if has_nnc
        # NNC come at the end.
        offset = nf - num_nnc
        for (i, T_nnc) in enumerate(nnc.trans_flow)
            T[i + offset] = T_nnc
        end
    end
    return T
end

function set_aquifer_transmissibilities!(T, mesh, perm, ntg, aquifers, cell_centroids, bnd_centroids, bnd_neighbors, bnd_areas)
    num_aquifer_faces = 0
    # Connections to the reservoir
    for (aq_id, aquifer) in pairs(aquifers)
        aqprm = aquifer.aquifer_cells[1]
        aquifer_cell = aqprm.cell
        R = aqprm.length/2.0
        for (bface, face, opt, tmult) in zip(
                aquifer.boundary_faces,
                aquifer.added_faces,
                aquifer.trans_option,
                aquifer.boundary_transmult
            )
            area_reservoir = bnd_areas[bface]
            reservoir_cell = bnd_neighbors[bface]
            dist = norm(bnd_centroids[bface] - cell_centroids[reservoir_cell])
            num_aquifer_faces += 1
            is_vertical = mesh_entity_has_tag(mesh, BoundaryFaces(), :orientation, :vertical, bface)

            if mesh_entity_has_tag(mesh, BoundaryFaces(), :ijk_orientation, :j, bface)
                dir = 2
            elseif mesh_entity_has_tag(mesh, BoundaryFaces(), :ijk_orientation, :k, bface)
                dir = 3
            else
                dir = 1
            end
            if is_vertical
                ntg_face = ntg[reservoir_cell]
            else
                ntg_face = 1.0
            end
            T_reservoir = perm[dir, reservoir_cell]*area_reservoir*ntg_face/dist

            if opt == 0
                area_aquifer = aqprm.area
            else
                @assert opt == 1 "Option for aquifer transmissibility expected to be 1 or 0, was $opt"
                area_aquifer = area_reservoir
            end
            T_aquifer = area_aquifer*aqprm.permeability/R
            effective_trans = tmult/(1.0/T_reservoir + 1.0/T_aquifer)
            if isfinite(effective_trans)
                T[face] = effective_trans
            else
                @error "Non-finite aquifer transmissibility for numerical aquifer $aq_id, setting to zero" T_aquifer T_reservoir aqprm
                T[face] = 0.0
            end
        end
    end
    # Aquifer internal connections
    for (aq_id, aquifer) in pairs(aquifers)
        aqprms = aquifer.aquifer_cells
        @assert length(aquifer.aquifer_faces) == length(aqprms)-1
        for (i, face) in enumerate(aquifer.aquifer_faces)
            num_aquifer_faces += 1
            curr = aqprms[i]
            next = aqprms[i+1]
            T_c = curr.area*curr.permeability/(curr.length/2.0)
            T_n = next.area*next.permeability/(next.length/2.0)
            T[face] = 1.0/(1.0/T_c + 1.0/T_n)
        end
    end
    return (T, num_aquifer_faces)
end

function get_ijk_face_dir(g, N)
    nf = number_of_faces(g)
    face_dir = ones(Int, nf)
    ijk_c = map(i -> cell_ijk(g, i), 1:number_of_cells(g))
    gdim = dim(g)
    for i in 1:nf
        l, r = N[:, i]
        ijk_l = ijk_c[l]
        ijk_r = ijk_c[r]
        for j in 1:gdim
            if ijk_l[j] != ijk_r[j]
                face_dir[i] = j
                break
            end
        end
    end
    return face_dir
end

function reservoir_regions(m::MultiModel, arg...; kwarg...)
    rm = reservoir_model(m)
    return reservoir_regions(rm, arg...; kwarg...)
end

function reservoir_regions(m::SimulationModel, arg...; kwarg...)
    return reservoir_regions(m.data_domain, arg...; kwarg...)
end

"""
    reservoir_regions(d::DataDomain, type = :pvtnum)

Get regions stored in `DataDomain`, returning `nothing` if the field is not
found.
"""
function reservoir_regions(d::DataDomain, type = :pvtnum)
    if haskey(d, type, Cells())
        out = d[type]
    else
        out = nothing
    end
    return out
end

function set_discretization_variables!(model::MultiModel)
    set_discretization_variables!(reservoir_model(model))
    return model
end

function set_discretization_variables!(model; ntpfa_potential = true)
    flow = model.domain.discretizations.mass_flow
    if flow isa PotentialFlow
        if eltype(flow.kgrad) != TPFA
            has_pc = !isnothing(get_variable(model, :CapillaryPressure, throw = false))
            # Potential, z on faces
            xyz = model.data_domain[:cell_centroids]
            if size(xyz, 1) == 3
                z = xyz[3, :]
                zmin, zmax = extrema(z)
                has_gravity = abs(zmax - zmin) > 1e-10
            else
                has_gravity = false
            end
            if ntpfa_potential || has_gravity || has_pc
                pp = PhasePotentials()
                acd = AdjustedCellDepths()
                set_secondary_variables!(model, PhasePotentials = pp)
                set_parameters!(model, AdjustedCellDepths = acd)
            end
        end
    end
    return model
end

export co2_inventory

"""
    inventory = co2_inventory(model, ws, states, t; cells = missing, co2_name = "CO2")
    inventory = co2_inventory(model, result::ReservoirSimResult; cells = missing)

Compute CO2 inventory for each step for a given `model`, well results `ws` and
reporting times t. If provided, the keyword argument `cells` will compute
inventory inside the region defined by the cells, and let any additional CO2 be
categorized as "outside region".

The inventory will be a Vector of Dicts where each entry contains a breakdown of
the status of the CO2 at that time, including residual and dissolution trapping.
"""
function co2_inventory(model, ws, states, t; cells = missing, co2_name = "CO2")
    dt = diff(vcat(0, t))
    @assert all(dt .> 0.0) "Fourth argument t should be time from simulation start. Maybe you passed timesteps?"
    rmodel = reservoir_model(model)
    domain = reservoir_domain(rmodel)
    nc = number_of_cells(domain)
    if ismissing(cells)
        cells = 1:nc
    end
    # Map component to index and do some checking on system
    sys = rmodel.system
    # Figure out phases
    phases = get_phases(sys)
    @assert length(phases) == 2 "This routine is only implemented for two phases"
    vapor = findfirst(isequal(VaporPhase()), phases)
    @assert !isnothing(vapor) "Did not find VaporPhase in get_phases: $phases"
    aqua = findfirst(isequal(AqueousPhase()), phases)
    liq = findfirst(isequal(LiquidPhase()), phases)
    if isnothing(aqua)
        aqua = liq
    end
    @assert !isnothing(aqua)
    phasepair = (aqua, vapor)

    immiscible = sys isa ImmiscibleSystem
    if immiscible
        cnames = component_names(sys)
        co2_index = vapor
        co2_name = cnames[co2_index]
    else
        cnames = component_names(sys)
        co2_index = findfirst(isequal(co2_name), cnames)
        @assert !isnothing(co2_index) "Did not find $co2_name in component_names: "
    end
    rate_name = Symbol("$(co2_name)_mass_rate")
    # Accumulate up well results
    nstep = length(dt)
    injected = zeros(nstep)
    produced = zeros(nstep)
    for (wk, wres) in pairs(ws.wells)
        q_co2 = wres[rate_name]
        for (i, v) in enumerate(q_co2)
            if v > 0
                injected[i] += v
            else
                injected[i] += abs(v)
            end
        end
    end
    relperm = rmodel[:RelativePermeabilities]
    relperm::ReservoirRelativePermeabilities

    return map(
        i -> co2_inventory_for_step(states, dt, injected, produced, i, relperm, co2_name, co2_index, phasepair, cells),
        eachindex(states, dt)
    )
end

function co2_inventory(model, result::ReservoirSimResult; kwarg...)
    ws, states, t = result
    return co2_inventory(model, ws, states, t; kwarg...)
end

function co2_inventory_for_step(states, timesteps, injected, produced, step_no, relperm, co2_name, co2_c_index, phases, cells)
    liquid, vapor = phases
    is_hyst = hysteresis_is_active(relperm)
    state = states[step_no]
    dt = timesteps[step_no]
    # Sum up injected up to this point
    inj_tot = 0.0
    # Sum up produced up to this point
    prod_tot = 0.0
    for i in 1:step_no
        dt_i = timesteps[i]
        inj_tot += injected[i]*dt_i
        prod_tot += produced[i]*dt_i
    end

    S = state[:Saturations]
    rho = state[:PhaseMassDensities]
    immiscible = !haskey(state, :LiquidMassFractions) && !haskey(state, :VaporMassFractions)
    if immiscible
        X = Y = missing
    else
        X = state[:LiquidMassFractions]
        Y = state[:VaporMassFractions]
    end
    total_masses = state[:TotalMasses]

    krg = relperm.krg
    regions = relperm.regions

    residual_trapped, mobile, dissolution_trapped, mass_inside = sum_co2_inventory(total_masses, krg, regions, X, Y, S, rho, cells, is_hyst, immiscible, liquid, vapor, co2_c_index, step_no)

    total_co2_mass = sum(view(total_masses, co2_c_index, :))
    return Dict(
        :residual => residual_trapped,
        :mobile => mobile,
        :dissolved => dissolution_trapped,
        :inside_total => mass_inside,
        :outside_total => total_co2_mass - mass_inside,
        :domain_total => total_co2_mass,
        :outside_domain => inj_tot - total_co2_mass - prod_tot,
        :injected => inj_tot,
        :produced => prod_tot
    )
end

function sum_co2_inventory(total_masses, krg, regions, X, Y, S, rho, cells, is_hyst, immiscible, liquid, vapor, co2_c_index, step_no)
    mass_inside = 0.0
    mass_outside = 0.0
    residual_trapped = 0.0
    dissolution_trapped = 0.0
    mobile = 0.0

    bad_cells = Int[]
    for c in cells
        res, free, diss, total, val = co2_inventory_for_cell(total_masses, krg, regions, X, Y, S, rho, c, is_hyst, immiscible, liquid, vapor, co2_c_index)
        if total > 1e-3 && abs(val - total)/max(total, 1e-3) > 1e-3
            push!(bad_cells, c)
        end

        residual_trapped += res
        mobile += free
        dissolution_trapped += diss
        mass_inside += total
    end
    if length(bad_cells) > 0
        jutul_message("CO2 Inventory", "Inconsistent masses in $(length(bad_cells)) cells for step $step_no. Maybe tolerances were relaxed?", color = :yellow)
    end
    return (residual_trapped, mobile, dissolution_trapped, mass_inside)
end

function co2_inventory_for_cell(total_masses, krg, regions, X, Y, S, rho, c, is_hyst, immiscible, liquid, vapor, co2_c_index)
    total_mass = 0.0
    for i in axes(total_masses, 1)
        total_mass += total_masses[i, c]
    end
    reg = region(regions, c)
    if is_hyst
        krg_cell = imbibition_table_by_region(krg, reg)
    else
        krg_cell = table_by_region(krg, reg)
    end
    # Liquid values
    sl = S[liquid, c]
    rho_l = rho[liquid, c]

    # Gas values
    sg_crit = krg_cell.critical
    sg = S[vapor, c]
    rho_v = rho[vapor, c]
    if immiscible
        Y_co2 = 1.0
        X_co2 = 0.0
    else
        Y_co2 = Y[co2_c_index, c]
        X_co2 = X[co2_c_index, c]
    end

    # Estimate PV from total mass + 2 phase assumption
    pv = total_mass/(sg*rho_v + sl*rho_l)

    sg_r = min(sg, sg_crit)
    sg_m = sg - sg_r

    # Trapped but in vapor phase
    co2_density_in_vapor = rho_v*Y_co2*pv
    res = sg_r*co2_density_in_vapor
    free = sg_m*co2_density_in_vapor
    # Solubility
    diss = rho_l*X_co2*sl*pv
    # Total and check
    total = total_masses[co2_c_index, c]
    val = free + res + diss
    return (res, free, diss, total, val)
end

export generate_jutuldarcy_examples

"""
    generate_jutuldarcy_examples(
        pth = pwd(),
        name = "jutuldarcy_examples";
        makie = nothing,
        project = true,
        print = true,
        force = false
    )

Make a copy of all JutulDarcy examples in `pth` in a subfolder
`jutuldarcy_examples`. An error is thrown if the folder already exists, unless
the `force=true`, in which case the folder will be overwritten and the existing
contents will be permanently lost. If `project=true`, a `Project.toml` file will
be generated with the same dependencies as that of the doc build system that
contains everything needed to run the examples.

The `makie` argument allows replacing the calls to GLMakie in the examples with
another backend specified by a `String`. There are no checks performed if the
replacement is the name of a valid Makie backend.
"""
function generate_jutuldarcy_examples(
        pth = pwd(),
        name = "jutuldarcy_examples";
        makie = nothing,
        project = false,
        print = true,
        force = false
    )
    if !ispath(pth)
        error("Destination $pth does not exist. Specify a folder.")
    end
    dest = joinpath(pth, name)
    jdir, = splitdir(pathof(JutulDarcy))
    ex_dir = realpath(joinpath(jdir, "..", "examples"))

    if ispath(dest)
        if !force
            error("Folder $name already already exists in $pth. Specify force = true, or choose another name.")
        end
    end
    cp(ex_dir, dest, force = force)
    if !isnothing(makie)
        replace_makie_calls!(dest, makie)
    end
    proj_location = realpath(joinpath(jdir, "..", "docs", "Project.toml"))
    if project
        cp(proj_location, joinpath(dest, "Project.toml"), force = true)
    end
    if print
        jutul_message("Examples", "Examples successfully written! Path to examples:\n\t$ex_dir", color = :green)
        println("The examples may require additional packages to run. If you want to add all packages required by any example you may run the following Julia command:\n")
        modules = String[]
        for line in readlines(proj_location)
            modname = line |> split |> first
            if startswith(modname, '[')
                continue
            end
            if !isnothing(makie) && modname == "GLMakie"
                modname = makie
            end
            push!(modules, modname)
        end
        modules_str = join(map(x -> "\"$x\"", modules), ',')
        println("using Pkg; Pkg.add([$modules_str])\n")
    end
    println("You can also manually add the modules required by any given example by looking at the using statement at top of each file.")
    chmod(dest, 0o777, recursive = true)
    return dest
end

function replace_makie_calls!(dest, makie)
    makie::Union{Symbol, AbstractString}
    makie_str = "$makie"
    for (root, dirs, files) in walkdir(dest)
        for ex in files
            if !endswith(lowercase(ex), ".jl")
                # Don't mess with Project.toml
                continue
            end
            ex_pth = joinpath(root, ex)
            ex_lines = readlines(ex_pth, keep=true)
            f = open(ex_pth, "w")
            for line in ex_lines
                newline = replace(line, "GLMakie" => makie_str)
                print(f, newline)
            end
            close(f)
        end
        for dir in dirs
            replace_makie_calls!(joinpath(root, dir), makie)
        end
    end
end

export reservoir_measurables

function reservoir_measurables(case::JutulCase, ws, states; kwarg...)
    return reservoir_measurables(case.model, ws, states; kwarg...)
end

function reservoir_measurables(case::JutulCase, result::ReservoirSimResult; kwarg...)
    ws, states = result
    return reservoir_measurables(case.model, ws, states; kwarg...)
end

function reservoir_measurables(model, result::ReservoirSimResult; kwarg...)
    ws, states = result
    return reservoir_measurables(model, ws, states; kwarg...)
end

function reservoir_measurables(model, wellresult, states = missing;
        type::Symbol = :field,
        wells = missing,
        include_reservoir = !ismissing(states) && type == :field,
        units = :si,
        prefix_str = missing
    )
    if wells isa Symbol
        wells = [wells]
    elseif ismissing(wells)
        wells = keys(wellresult.wells)
    elseif wells isa String
        wells = [Symbol(wells)]
    end
    if type == :field
        prefix = 'f'
        include_reservoir = !ismissing(states)
        if ismissing(prefix_str)
            prefix_str = "Field"
        end
    elseif type == :group
        prefix = 'g'
        if ismissing(prefix_str)
            prefix_str = "Group"
        end
    elseif type == :well
        prefix = 'w'
        if ismissing(prefix_str)
            prefix_str = "Well"
        end
        !ismissing(wells) || error("Well subset must be provided for prefix = 'w'")
        length(wells) == 1 || error("Well subset must be a single well for prefix = 'w'")
    elseif type == :region
        error("Region not yet supported.")
        prefix = 'r'
        if ismissing(prefix_str)
            prefix_str = "Region"
        end
    else
        type == :value || error("Unknown type $type")
        # Used for whatever else
        prefix = 'x'
        if ismissing(prefix_str)
            prefix_str = "Value"
        end
    end
    ws = wellresult.wells
    for w in wells
        haskey(ws, w) || error("Well $w not found in well results")
    end
    time = wellresult.time
    dt = diff([0.0, time...])

    out = Dict{Symbol, Any}(:time => time)

    model = reservoir_model(model)
    reservoir = reservoir_domain(model)
    pv = pore_volume(reservoir)
    pv_t = sum(pv)
    sys = model.system
    is_blackoil = sys isa ImmiscibleSystem || sys isa StandardBlackOilSystem
    phases = get_phases(model.system)
    wix = findfirst(isequal(AqueousPhase()), phases)
    oix = findfirst(isequal(LiquidPhase()), phases)
    gix = findfirst(isequal(VaporPhase()), phases)
    rhoS = reference_densities(model.system)

    has_water = !isnothing(wix)
    has_oil = !isnothing(oix)
    has_gas = !isnothing(gix)
    n = length(time)

    lookup = summary_key_lookup()

    function add_entry(name::Symbol)
        values = zeros(n)
        name = Symbol(prefix, name)
        ek = uppercase(string(name))
        info = get(lookup, ek, missing)
        if ismissing(info)
            error("No summary key found for $ek in summary_key_lookup()")
        end
        out[name] = (values = values, info.legend, info.unit_type, is_rate = info.is_rate)
        return values
    end
    # Production of different types
    flpr = add_entry(:lpr)
    fwpr = add_entry(:wpr)
    fopr = add_entry(:opr)
    fgpr = add_entry(:gpr)

    # Injection types
    flir = add_entry(:lir)
    fwir = add_entry(:wir)
    foir = add_entry(:oir)
    fgir = add_entry(:gir)

    function sum_well_rates!(vals, k::Symbol; is_prod::Bool)
        for (wk, wval) in pairs(ws)
            if !ismissing(wells) && wk ∉ wells
                continue
            end
            factor = 1.0
            if prefix != 'w'
                factor = get(wval, :factor, 1.0)
            end
            if is_prod
                vals .-= factor .* min.(0.0, wval[k])
            else
                vals .+= factor .* max.(0.0, wval[k])
            end
        end
        return vals
    end
    if has_water
        sum_well_rates!(flpr, :wrat, is_prod = true)
        sum_well_rates!(fwpr, :wrat, is_prod = true)
        sum_well_rates!(fwir, :wrat, is_prod = false)
        sum_well_rates!(flir, :wrat, is_prod = false)
    end
    if has_oil
        sum_well_rates!(flpr, :orat, is_prod = true)
        sum_well_rates!(fopr, :orat, is_prod = true)
        sum_well_rates!(foir, :orat, is_prod = false)
        sum_well_rates!(flir, :orat, is_prod = false)
    end
    if has_gas
        sum_well_rates!(fgpr, :grat, is_prod = true)
        sum_well_rates!(fgir, :grat, is_prod = false)
    end
    # Reservoir values
    if include_reservoir
        if is_blackoil
            fwip = add_entry(:wip)
            foip = add_entry(:oip)
            fgip = add_entry(:gip)
        end

        fwipr = add_entry(:wipr)
        foipr = add_entry(:oipr)
        fgipr = add_entry(:gipr)

        fprh = add_entry(:prh)
        fpr = add_entry(:pr)
        pres = add_entry(:prp)

        if length(states) > 0 && haskey(states[1], :Reservoir)
            states = map(x -> x[:Reservoir], states)
        end
        for (i, state) in enumerate(states)
            p = state[:Pressure]
            if haskey(state, :Saturations)
                s = state[:Saturations]
            else
                s = ones(length(phases), length(p))
            end
            tm = state[:TotalMasses]
            if has_water
                fwipr[i] = sum(ix -> pv[ix]*s[wix, ix], eachindex(pv))
                if is_blackoil
                    fwip[i] = sum(tm[wix, :])/rhoS[wix]
                end
            end
            if has_oil
                foipr[i] = sum(ix -> pv[ix]*s[oix, ix], eachindex(pv))
                if is_blackoil
                    foip[i] = sum(tm[oix, :])/rhoS[oix]
                end
            end
            if has_gas
                fgipr[i] = sum(ix -> pv[ix]*s[gix, ix], eachindex(pv))
                if is_blackoil
                    fgip[i] = sum(tm[gix, :])/rhoS[gix]
                end
            end

            mean_p = sum(ix -> pv[ix]*p[ix], eachindex(p, pv))/pv_t
            if has_water
                hc_p = sum(ix -> pv[ix]*p[ix]*(1.0 - s[wix, ix]), eachindex(p, pv))
                pv_hc = sum(ix -> pv[ix]*(1.0 - s[wix, ix]), eachindex(p, pv))
                hc_mean_p = hc_p/pv_hc
            else
                hc_mean_p = mean_p
            end
            fprh[i] = hc_mean_p
            fpr[i] = hc_mean_p
            pres[i] = mean_p
        end
    end
    # Well values
    if prefix == 'w'
        bhp = add_entry(:bhp)
        bhp .= ws[only(wells)][:bhp]
    end

    dt_for_cumsum = dt
    if units != :si
        # TODO: These should be exported + documented.
        usys_from = GeoEnergyIO.InputParser.DeckUnitSystem(:si)
        usys_to = GeoEnergyIO.InputParser.DeckUnitSystem(units)
        systems = (to = usys_to, from = usys_from)
        time_unit = usys_to.time
        for (k, x) in pairs(out)
            if x isa Vector
                continue
            end
            GeoEnergyIO.InputParser.swap_unit_system!(x.values, systems, x.unit_type)
            if x.is_rate
                @. x.values *= time_unit
            end
        end
        dt_for_cumsum = dt/time_unit
    end

    # Derived quantities - done at the end to avoid double unit conversion
    fwct = add_entry(:wct)
    @. fwct = abs(fwpr)/max.(abs(flpr), 1e-12)
    fgor = add_entry(:gor)
    @. fgor = ifelse(abs(fopr) > 1e-12, abs(fgpr)/max(abs(fopr), 1e-12), 0.0)
    fwgr = add_entry(:wgr)
    @. fwgr = abs(fwpr)/max.(abs(fgpr), 1e-12)
    fglr = add_entry(:glr)
    @. fglr = abs(fgpr)/max.(abs(flpr), 1e-12)

    flpt = add_entry(:lpt)
    if prefix == 'w'
        dt_for_cumsum = dt_for_cumsum .* get(ws[only(wells)], :factor, 1.0)
    end
    flpt .= cumsum(flpr.*dt_for_cumsum)
    fwit = add_entry(:wit)
    fwit .= cumsum(fwir.*dt_for_cumsum)
    foit = add_entry(:oit)
    foit .= cumsum(foir.*dt_for_cumsum)
    fgit = add_entry(:git)
    fgit .= cumsum(fgir.*dt_for_cumsum)

    flit = add_entry(:lit)
    flit .= cumsum(flir.*dt_for_cumsum)
    fwit = add_entry(:wpt)
    fwit .= cumsum(fwpr.*dt_for_cumsum)
    foit = add_entry(:opt)
    foit .= cumsum(fopr.*dt_for_cumsum)
    fgit = add_entry(:gpt)
    fgit .= cumsum(fgpr.*dt_for_cumsum)

    return out
end

function summary_key_lookup()
    out = Dict{String, Any}()

    function add_entry(name::Symbol, legend, type = :id; is_rate = false, prefix = "")
        key = uppercase("$prefix$name")
        if prefix == "w"
            legend_prefix = "well "
        elseif prefix == "g"
            legend_prefix = "group "
        elseif prefix == "f"
            legend_prefix = "field "
        else
            legend_prefix = ""
        end
        out[key] = (legend = "$legend_prefix$legend", unit_type = type, is_rate = is_rate)
    end

    for prefix in ["f", "g", "w"]
        add_entry(:lpr, "liquid production rate (oil + water)", :liquid_volume_surface, is_rate = true, prefix = prefix)
        add_entry(:wpr, "water production rate", :liquid_volume_surface, is_rate = true, prefix = prefix)
        add_entry(:opr, "oil production rate", :liquid_volume_surface, is_rate = true, prefix = prefix)
        add_entry(:gpr, "gas production rate", :gas_volume_surface, is_rate = true, prefix = prefix)

        add_entry(:lir, "liquid injection rate (oil + water)", :liquid_volume_surface, is_rate = true, prefix = prefix)
        add_entry(:wir, "water injection rate", :liquid_volume_surface, is_rate = true, prefix = prefix)
        add_entry(:oir, "oil injection rate", :liquid_volume_surface, is_rate = true, prefix = prefix)
        add_entry(:gir, "gas injection rate", :gas_volume_surface, is_rate = true, prefix = prefix)

        add_entry(:wct, "production water cut", prefix = prefix)
        add_entry(:gor, "gas-oil production ratio", :u_rs, prefix = prefix)
        add_entry(:wgr, "water-gas production ratio", :u_rv, prefix = prefix)
        add_entry(:glr, "gas-liquid production ratio", :u_rs, prefix = prefix)

        add_entry(:wit, "water injection total", :liquid_volume_surface, is_rate = false, prefix = prefix)
        add_entry(:oit, "oil injection total", :liquid_volume_surface, is_rate = false, prefix = prefix)
        add_entry(:git, "gas injection total", :gas_volume_surface, is_rate = false, prefix = prefix)
        add_entry(:lit, "liquid injection total", :liquid_volume_surface, is_rate = false, prefix = prefix)

        add_entry(:wpt, "water production total", :liquid_volume_surface, is_rate = false, prefix = prefix)
        add_entry(:opt, "oil production total", :liquid_volume_surface, is_rate = false, prefix = prefix)
        add_entry(:gpt, "gas production total", :gas_volume_surface, is_rate = false, prefix = prefix)
        add_entry(:lpt, "liquid production total", :liquid_volume_surface, is_rate = false, prefix = prefix)

        if prefix == "w"
            add_entry(:bhp, "bottom-hole pressure", :pressure, prefix = prefix)
        elseif prefix != "g"
            add_entry(:prh, "average pressure (hydrocarbon volume weighted)", :pressure, prefix = prefix)
            add_entry(:pr, "average pressure (hydrocarbon volume weighted)", :pressure, prefix = prefix)
            add_entry(:prp, "average pressure", :pressure, prefix = prefix)
            add_entry(:wip, "water component in place (surface volumes)", :liquid_volume_surface, prefix = prefix)
            add_entry(:oip, "oil component in place (surface volumes)", :liquid_volume_surface, prefix = prefix)
            add_entry(:gip, "gas component in place (surface volumes)", :gas_volume_surface, prefix = prefix)
            add_entry(:wipr, "water in place (reservoir volumes)", :liquid_volume_reservoir, prefix = prefix)
            add_entry(:oipr, "oil in place (reservoir volumes)", :liquid_volume_reservoir, prefix = prefix)
            add_entry(:gipr, "gas in place (reservoir volumes)", :gas_volume_reservoir, prefix = prefix)
        end
    end
    add_entry(:none, "", :id, prefix = "")
    return out
end

# Utility to transfer one type of variables or parameters from one model to another
function transfer_variables_or_parameters!(vars, new_model::SimulationModel, replacements; skip = Symbol[], add_new = true)
    for (varname, vardef) in pairs(replacements)
        if !haskey(vars, varname) && !add_new
            continue
        end
        if varname in skip
            continue
        end
        Jutul.delete_variable!(new_model, varname)
        vardef = deepcopy(vardef)
        if hasproperty(vardef, :regions) && !isnothing(vardef.regions)
            entity = Jutul.associated_entity(vardef)
            n = count_entities(new_model.domain.representation, entity)
            empty!(vardef.regions)
            for i in 1:n
                push!(vardef.regions, 1)
            end
        end
        vars[varname] = vardef
    end
    return vars
end

# Utility to transfer variables and parameters from one model to another
function transfer_variables_and_parameters!(new_model,
        old_model::SimulationModel{O, S, F, C};
        primary = true,
        secondary = true,
        parameters = true,
        add_new = true,
        check_type = true,
        skip = Symbol[]
    ) where {O, S, F, C}
    if check_type
        matching_type = new_model isa SimulationModel{O, S, F, C}
        @assert matching_type "Models must have matching domains, systems, formulations and contexts"
    end
    function transfer!(x)
        transfer_variables_or_parameters!(
            getproperty(new_model, x),
            new_model,
            getproperty(old_model, x),
            skip = skip,
            add_new = add_new
        )
    end
    if primary
        transfer!(:primary_variables)
    end
    if secondary
        transfer!(:secondary_variables)
    end
    if parameters
        transfer!(:parameters)
    end
    return new_model
end

function normalize_reservoir_variables!(model; parameters = nothing)
    reservoir = reservoir_model(model)
    if haskey(reservoir.parameters, :FluidVolume)
        set_rock_compressibility!(reservoir; compressibility = 0.0)
        if !isnothing(parameters) && haskey(parameters, :FluidVolume)
            parameters[:StaticFluidVolume] = pop!(parameters, :FluidVolume)
        end
    end
    nph = number_of_phases(reservoir.system)
    if nph > 1 && isnothing(Jutul.get_variable(reservoir, :CapillaryPressure; throw = false))
        regions = reservoir_regions(reservoir, :satnum)
        pc = SimpleCapillaryPressure(ntuple(_ -> nothing, nph - 1); regions)
        Jutul.set_secondary_variables!(reservoir; CapillaryPressure = pc)
    end
    return model
end

function set_rock_compressibility!(model::MultiModel; kwarg...)
    set_rock_compressibility!(reservoir_model(model); kwarg...)
    return model
end

function set_rock_compressibility!(model; reference_pressure = 1*si_unit(:atm), compressibility = 1e-10)
    pv = LinearlyCompressiblePoreVolume(reference_pressure = reference_pressure, expansion = compressibility)
    param = Jutul.get_parameters(model)
    if haskey(param, :FluidVolume)
        static = param[:FluidVolume]
        delete!(param, :FluidVolume)
        param[:StaticFluidVolume] = static
    end
    set_secondary_variables!(model, FluidVolume = pv)
    return model
end

function reservoir_fluxes(model::SimulationModel, states::AbstractVector, kind = :volumetric; kwarg...)
    return map(x -> reservoir_fluxes(model, x, kind; kwarg...), states)
end

function reservoir_fluxes(model::MultiModel, state_or_states, kind = :volumetric;
        parameters = setup_parameters(model),
        simulator = missing,
        kwarg...
    )
    function get_rstate(x)
        if haskey(x, :Reservoir)
            return x[:Reservoir]
        else
            return x
        end
    end
    if state_or_states isa AbstractVector
        state_or_states = map(get_rstate, state_or_states)
        single_state = state_or_states[1]
    else
        state_or_states = get_rstate(state_or_states)
        single_state = state_or_states
    end
    rmodel = reservoir_model(model)
    rparam = parameters[:Reservoir]
    if ismissing(simulator)
        simulator = HelperSimulator(rmodel, state0 = single_state, parameters = rparam)
    end
    return reservoir_fluxes(rmodel, state_or_states, kind; parameters = rparam, simulator = simulator, kwarg...)
end

function reservoir_fluxes(model, state, kind = :volumetric;
        parameters = setup_parameters(model),
        total = false,
        internal = true,
        dt = NaN,
        forces = setup_forces(model),
        extra_out = false,
        simulator = HelperSimulator(model, state0 = state, parameters = parameters)
    )
    storage = Jutul.get_simulator_storage(simulator)
    update_state_dependents!(storage, model, dt, forces; update_secondary = true)
    if kind == :volumetric
        is_mass = false
    elseif kind == :mass
        is_mass = true
    else
        error("Unknown flux kind $kind. Supported kinds are :volumetric and :mass")
    end
    internal || error("Boundary fluxes not supported in this function yet, set internal = true to compute internal fluxes")
    if total
        V = Sequential.store_total_fluxes(model, storage.state, is_mass)
    else
        V = Sequential.store_phase_fluxes(model, storage.state, is_mass)
    end
    if extra_out
        rdomain = reservoir_domain(model)
        rmesh = physical_representation(rdomain)
        out = (V, get_neighborship(rmesh))
    else
        out = V
    end
    return out
end

function insert_nnc_face!(m::UnstructuredMesh, l::Int, r::Int)
    nf = number_of_faces(m)
    push!(m.faces.neighbors, (l, r))
    npos = m.faces.faces_to_nodes.pos
    push!(npos, npos[end])
    @assert number_of_faces(m) == nf + 1
    return m
end

function cell_node_bounds(G::DataDomain, cell, idx = missing)
    G_u = physical_representation(G)
    return cell_node_bounds(G_u, cell, idx)
end

function cell_node_bounds(G::CartesianMesh, cell, idx = missing)
    G_u = UnstructuredMesh(G)
    return cell_node_bounds(G_u, cell, idx)
end

function cell_node_bounds(G::CoarseMesh, cell, idx = missing)
    T = Jutul.float_type(G)
    D = Jutul.dim(G)
    cmin = @MVector fill(typemax(T), D)
    cmax = @MVector fill(typemin(T), D)
    for (idx, cblock) in enumerate(G.partition)
        if cblock == cell
            minval, maxval = cell_node_bounds(G.parent, idx)
            for i in 1:D
                cmin[i] = min(cmin[i], minval[i])
                cmax[i] = max(cmax[i], maxval[i])
            end
        end
    end
    if ismissing(idx)
        out = (SVector{D, T}(cmin), SVector{D, T}(cmax))
    else
        out = (cmin[idx], cmax[idx])
    end
    return out
end

function cell_node_bounds(G, cell, idx = missing)
    D = Jutul.dim(G)
    T = Jutul.float_type(G)
    T_s = SVector{D, T}
    cmin = @MVector fill(typemax(T), D)
    cmax = @MVector fill(typemin(T), D)
    for (e, mapper) in [(Faces(), G.faces), (BoundaryFaces(), G.boundary_faces)]
        for f in mapper.cells_to_faces[cell]
            c, _ = Jutul.compute_centroid_and_measure(G, e, f)
            for i in 1:D
                cmin[i] = min(cmin[i], c[i])
                cmax[i] = max(cmax[i], c[i])
            end
        end
    end
    if ismissing(idx)
        return (T_s(cmin), T_s(cmax))
    else
        return (cmin[idx], cmax[idx])
    end
end

function tag_fault!(x, fault_faces::Vector{Int}, name = missing)
    if ismissing(name)
        n = length(Jutul.get_mesh_entity_tag(x, Faces(), :faults))
        name = "fault_$(n+1)"
    end
    g = reservoir_mesh(x)
    set_mesh_entity_tag!(g, Faces(), :faults, Symbol(name), fault_faces)
    return x
end

function get_faults(x::DataDomain)
    g = reservoir_mesh(x)
    return get_faults(g)
end

function get_faults(g::JutulMesh)
    faults = Jutul.get_mesh_entity_tag(g, Faces(), :faults, throw = false)
    if ismissing(faults)
        faults = Dict{Symbol, Vector{Int}}()
    end
    return faults
end

function get_faults(g::MinimalTPFATopology)
    return Dict{Symbol, Vector{Int}}()
end

function well_unit_conversion(unit_sys, lbl, info)
    t = info.unit_type
    return unit_system_unit_conversion(unit_sys, lbl, t)
end

function unit_system_unit_conversion(unit_sys, lbl, t)
    unit_sys = lowercase(unit_sys)
    @assert unit_sys in ("metric", "si", "field")
    u = 1.0
    if unit_sys == "metric"
        if t == :gas_volume_surface
            lbl = "m³"
        elseif t == :gas_volume_reservoir
            lbl = "m³"
        elseif t == :liquid_volume_surface
            lbl = "m³"
        elseif t == :liquid_volume_reservoir
            lbl = "m³"
        elseif t == :pressure
            u = :bar
            lbl = "bar"
        elseif t == :relative_temperature
            u = :Celsius
            lbl = "°C"
        elseif t == :absolute_temperature
            u = :Kelvin
            lbl = "°K"
        elseif t == :permeability
            u = :millidarcy
            lbl = "mD"
        elseif t == :length
            u = :meters
            lbl = "m"
        elseif t == :viscosity
            u = :centipoise
            lbl = "cP"
        elseif t == :volume
            lbl = "m³"
        elseif t == :mass
            u = :kilogram
            lbl = "kg"
        end
    elseif unit_sys == "field"
        if t == :gas_volume_surface
            u = inv(si_unit(:kilo)*si_unit(:feet)^3)
            lbl = "MScf"
        elseif t == :gas_volume_reservoir
            u = :stb
            lbl = "bbl"
        elseif t == :liquid_volume_surface
            u = :stb
            lbl = "bbl"
        elseif t == :liquid_volume_reservoir
            u = :stb
            lbl = "bbl"
        elseif t == :pressure
            u = :psi
            lbl = "psi"
        elseif t == :absolute_temperature
            u = :Rankine
            lbl = "°R"
        elseif t == :relative_temperature
            u = :Fahrenheit
            lbl = "°F"
        elseif t == :mass
            u = :pound
            lbl = "pound"
        elseif t == :permeability 
            u = :millidarcy
            lbl = "mD"
        elseif t == :length
            u = :feet
            lbl = "ft"
        elseif t == :viscosity
            u = :centipoise
            lbl = "cP"
        elseif t == :volume
            u = inv(si_unit(:feet)^3)
            lbl = "ft³"
        elseif t == :mass
            u = :pound
            lbl = "pound"
        end
    elseif unit_sys == "si"
        if t == :gas_volume_surface
            lbl = "m³"
        elseif t == :gas_volume_reservoir
            lbl = "m³"
        elseif t == :liquid_volume_surface
            lbl = "m³"
        elseif t == :liquid_volume_reservoir
            lbl = "m³"
        elseif t == :pressure
            lbl = "Pa"
        elseif t == :absolute_temperature
            lbl = "°K"
        elseif t == :relative_temperature
            lbl = "°C"
        elseif t == :mass
            lbl = "kg"
        elseif t == :permeability
            lbl = "m²"
        elseif t == :length
            lbl = "m"
        elseif t == :viscosity
            lbl = "Pa·s"
        elseif t == :volume
            lbl = "m³"
        elseif t == :mass
            lbl = "kg"
        end
    end
    return (u, lbl)
end

function convert_for_plotting(x::DataDomain; kwarg...)
    cell_data = Dict{Any, Any}()
    for (k, (v, e)) in pairs(x)
        if e == Cells()
            cell_data[k] = v
        end
    end
    return convert_for_plotting(cell_data; kwarg...)
end

function convert_for_plotting(states::AbstractVector; kwarg...)
    return map(x -> convert_for_plotting(x; kwarg...), states)
end

function convert_for_plotting(x::Missing; kwarg...)
    return x
end

function convert_for_plotting(s::Union{AbstractDict, JutulStorage};
        units = "metric",
        source_units = "si",
        append_unit = true,
        keytype = Symbol,
        unit_lookup = Dict(),
        convert_units = true,
        variant = :values
    )
    if !convert_units
        return s
    end
    is_sens = variant == :sens
    variant in (:values, :sens) || error("Unsupported variant: $variant")
    conv_to_si(x, t) = GeoEnergyIO.convert_between_unit_systems(x, t; from = source_units, to = "si")
    conv_from_si(x, t) = GeoEnergyIO.convert_between_unit_systems(x, t; from = "si", to = units)
    conv(x, t) = GeoEnergyIO.convert_between_unit_systems(x, t; from = source_units, to = units)
    conv(x, ::Missing) = x
    function add!(k, v, value_type = missing; do_convert = true)
        override = get(unit_lookup, k, missing)
        lbl = missing
        if !ismissing(override)
            if override isa Real
                fact = override
            elseif override isa Tuple
                fact, lbl = override
            else
                error("Unsupported override type for key $k: $override. Value should be either be a numeric conversion_factor or a Tuple (conversion_factor, unit_label)")
            end
            if do_convert
                if is_sens
                    v = v./fact
                else
                    v *= fact
                end
            end
        elseif !ismissing(value_type)
            if do_convert
                if is_sens
                    u = conv(1.0, value_type)
                    v = v./u
                else
                    v = conv(v, value_type)
                end
            end
            _, lbl = unit_system_unit_conversion("$units", missing, value_type)
        end
        if append_unit && !ismissing(lbl)
            k = "$k / $lbl"
        end
        out[keytype(k)] = v
    end

    function dim_name(k, d, depth = false)
        if d == 1
            s = 'x'
        elseif d == 2
            s = 'y'
        elseif d == 3
            if depth
                s = "depth"
            else
                s = 'z'
            end
        else
            s = "$d"
        end
        return "$(k)_$(s)"
    end
    function add_spatial!(k, v, value_type, is_depth = false)
        if v isa AbstractMatrix && size(v, 1) > 1
            for d in axes(v, 1)
                v_d = view(v, d, :)
                new_name = dim_name(k, d, is_depth)
                add!(new_name, v_d, value_type)
            end
        else
            add!(k, v, value_type)
        end
    end
    conversion = Dict(
        :Pressure => :pressure,
        :CapillaryPressure => :pressure,
        :TotalMasses => :mass,
        :PhaseViscosities => :viscosity,
        :volumes => :volume,
        :StaticFluidVolume => :volume,
        :FluidVolume => :volume
    )
    out = Dict{keytype, Any}()
    for (k, val) in pairs(s)
        if k == :permeability
            add_spatial!(k, val, :permeability)
        elseif k == :cell_centroids
            add_spatial!(:center, val, :length, true)
        elseif k == :Temperature
            add!(k, val, :absolute_temperature)
            if !is_sens
                is_imperial = source_units == "field"
                if is_imperial
                    T_K = convert_to_si.(val, :Rankine)
                else
                    T_K = val
                end
                # Now in Kelvin
                val_C = conv_to_si(val, :absolute_temperature) .- 273.15
                if is_imperial
                    val_rel = convert_from_si.(val, :Rankine)
                else
                    val_rel = val_C
                end
                add!(:Temperature_relative, val_rel, :relative_temperature, do_convert = false)
            end
        else
            u_type = get(conversion, k, missing)
            add!(k, val, u_type)
        end
    end
    return out
end
