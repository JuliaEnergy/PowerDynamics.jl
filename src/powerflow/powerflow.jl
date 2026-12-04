"""
    pfShunt(; B, G=0, name=:Shunt)

Create a bus with pure static shunt admittance for power flow analysis.
"""
function pfShunt(; B, G=0, name=:Shunt, kwargs...)
    @named shunt = Library.StaticShunt(; B, G)
    mtkbus = MTKBus(shunt; name)
    b = compile_bus(mtkbus; kwargs...)
    set_voltage!(b; mag=1, arg=0)
    set_current!(b, -(G + im*B))
    b
end

"""
    ispfmodel(cf::NetworkDynamics.ComponentModel)

Check if a component model is suitable for power flow analysis.

A component model is considered a valid power flow model if it has no dynamics,
i.e., either no states or a zero mass matrix.

## Returns
- `true` if the component is suitable for power flow analysis
- `false` otherwise
"""
function ispfmodel(cf::NetworkDynamics.ComponentModel)
    # no states or mass matrix 0
    if NetworkDynamics.dim(cf) == 0 || cf.mass_matrix==LinearAlgebra.UniformScaling(0)
        return true
    end
    return false
end

"""
    powerflow_model(cf::NetworkDynamics.ComponentModel; check=:error)

Extract or create a power flow component model from a dynamic component model.

1. If the component has `:pfmodel` metadata, use that model (after validation)
2. If the component is already a valid power flow model (i.e. no ODE, just constraints), return it as-is

## Parameters
- `cf`: The component model to extract/create a power flow model from
- `check`: Validation behavior (`:error`, `:warn`, or `:none`) when model validation fails

## Returns
- A component model suitable for power flow analysis (no dynamics)

## Validation
The returned model must satisfy [`ispfmodel`](@ref) criteria:
- Either no states or zero mass matrix (no dynamics)

See also: [`ispfmodel`](@ref), [`pfSlack`](@ref), [`pfPV`](@ref), [`pfPQ`](@ref)
"""
function powerflow_model(cf::NetworkDynamics.ComponentModel; check=:error)
    if has_pfmodel(cf)
        pfm = get_pfmodel(cf)
        if !ispfmodel(pfm)
            str = "Provided :pfmodel for :$(cf.name) is no valid powerflow model! You may overwrite this check by passing `check=:warn/:none`."
            check == :error && error(str)
            check == :warn && @warn str
        end
        return pfm
    end
    if !ispfmodel(cf)
        str = "Cannot create PF component model from :$(cf.name)! Please provide :pfmodel metadata! You may overwrite this check by passing `check=:warn/:none`."
        check == :error && error(str)
        check == :warn && @warn str
    end
    return cf
end

"""
    powerflow_model(nw::Network; check=:error)

Create a power flow network model from a dynamic network model.

This method applies [`powerflow_model`](@ref) to all vertex and edge components
in the network, creating a new network suitable for steady-state power flow analysis.

## Parameters
- `nw`: The network to create a power flow model from
- `check`: Validation behavior (`:error`, `:warn`, or `:none`) passed to component-level `powerflow_model` calls

## Returns
- A new `Network` with the same graph structure but power flow component models

See also: [`solve_powerflow`](@ref)
"""
function powerflow_model(nw::Network; check=:error)
    g = nw.im.g
    vfs = powerflow_model.(nw.im.vertexm; check);
    efs = powerflow_model.(nw.im.edgem; check);
    # graph elements like :bus1 => :bus2 might be wrong since the powerflow models
    # might have different names
    Network(g, vfs, efs; check_graphelement=false)
end
