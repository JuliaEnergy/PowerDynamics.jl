initialize_from_pf_docstring = raw"""
    initialize_from_pf[!](
        nw::Network;
        default_overrides=nothing,
        verbose = true,
        subverbose = false,
        pfnw = powerflow_model(nw),
        pfs0 = NWState(pfnw),
        pfs = solve_powerflow(nw; pfnw, pfs0, verbose),
        sparsepf = nv(nw) > 50,
        check = :error,
        kwargs...
    )

Initialize a dynamic network model from a power flow solution.

This function performs a two-step initialization process:
1. Solve the power flow equations for the network
2. Use the power flow solution to initialize the dynamic model

Per default, the powerflow solution is computed as

```julia
pfnw = powerflow_model(nw)                     # get powerflow network model
pfs0 = NWState(pfnw)                           # initial condition for network model
pfs = solve_powerflow(nw; pfnw, pfs0, verbose) # solve powerflow
```

You can override any of these steps by providing `pfnw`, `pfs0`, or `pfs` directly as a keyword argument.

There are two versions of this function: a mutating one (!-at the end of name) and a non-mutating version.
The mutating version uses `initialize_componentwise!` internally, the non-mutating one `initialize_componentwise`.
When the mutating version is used, `NWState(nw)` after initialization will return the same initialized
state again, as it is stored in the metadata.

## Parameters
- `nw`: The dynamic network model to initialize
- `default_overrides`: Is added *in addition* to the interface values extracted from the power flow solution. This allows you to change parameters for example.
- `verbose`: Whether to print information about the power flow solution (default: true)
- `subverbose`: Whether to print detailed information during component initialization (default: false). Can be Vector [VIndex(1), EIndex(3), ...] for selective output
- `pfnw`: Power flow network model (default: created from `nw` using `powerflow_model`)
- `pfs0`: Initial state for power flow calculation (default: created from `pfnw`)
- `pfs`: Power flow solution (default: calculated using `solve_powerflow`)
- `sparsepf`: Whether to use a sparse solver for power flow (default: for networks with more than 50 buses)
- `check`: Check per-unit base consistency by applying [`check_base_consistency`](@ref) to
  the initialized state. Either `:error` (default), `:warn` or `:none`.
- Additional keyword arguments are passed to `initialize_componentwise[!]`

## Returns
- A fully initialized network state

See also: [`solve_powerflow`](@ref), [`initialize_componentwise`](@extref NetworkDynamics.initialize_componentwise), [`interface_values`](@extref NetworkDynamics.interface_values)
"""
@doc initialize_from_pf_docstring
initialize_from_pf(nw; kw...) = _init_from_pf(initialize_componentwise, nw; kw...)
@doc initialize_from_pf_docstring
initialize_from_pf!(nw; kw...) = _init_from_pf(initialize_componentwise!, nw; kw...)
function _init_from_pf(
    initf, nw;
    verbose = true,
    subverbose = false,
    pfnw = nothing,
    pfs0 = nothing,
    pfs = nothing,
    sparsepf = nv(nw) > 50,
    check = :error,
    kwargs...
)
    if isnothing(pfs)
        pfnw = isnothing(pfnw) ? powerflow_model(nw) : pfnw
        pfs0 = isnothing(pfs0) ? NWState(pfnw) : pfs0
        pfs = solve_powerflow(nw; pfnw, pfs0, verbose, sparse=sparsepf)
    end

    interface_vals = interface_values(pfs)
    pfinitconstraints = specialize_pfinitconstraints(nw, pfs)
    pfinitformulas = specialize_pfinitformulas(nw, pfs)

    if haskey(kwargs, :additional_initconstraint)
        throw(ArgumentError("Cannot pass `additional_initconstraint` keyword down to \
            `initialize_componentwise[!]`! It is used internally to pass powerflow initconstraints. \
            If you need this functionality, please use `initialize_componentwise[!]` directly!"))
    end
    if haskey(kwargs, :additional_initformula)
        throw(ArgumentError("Cannot pass `additional_initformula` keyword down to \
            `initialize_componentwise[!]`! It is used internally to pass powerflow initformula. \
            If you need this functionality, please use `initialize_componentwise[!]` directly!"))
    end
    if haskey(kwargs, :default_overrides)
        default_overrides = merge(interface_vals, kwargs[:default_overrides])
        kwargs = filter(p -> p.first != :default_overrides, kwargs)
    else
        default_overrides = interface_vals
    end

    s0 = initf(
        nw;
        default_overrides,
        additional_initconstraint = pfinitconstraints,
        additional_initformula = pfinitformulas,
        verbose, subverbose, kwargs...
    )

    check_base_consistency(s0; check)

    s0
end
