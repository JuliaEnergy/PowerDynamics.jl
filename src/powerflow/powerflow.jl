"""
    pfSlack(; V=missing, δ=missing, u_r=missing, u_i=missing, name=:slackbus)

Create a slack bus for power flow analysis.

A slack bus maintains constant voltage magnitude and phase angle (or real and imaginary voltage components).
Either provide voltage magnitude `V` and phase angle `δ`, or provide real and imaginary voltage components `u_r` and `u_i`.
"""
function pfSlack(; V=missing, δ=missing, u_r=missing, u_i=missing, name=:slackbus, kwargs...)
    if !ismissing(V) && ismissing(u_r) && ismissing(u_i)
        δ = ismissing(δ) ? 0 : δ
        @named slack = Library.VδConstraint(; V, δ)
        u_r = V * cos(δ)
        u_i = V * sin(δ)
    elseif ismissing(V) && ismissing(δ) && !ismissing(u_r) && !ismissing(u_i)
        @named slack = Library.UrUiConstraint(; u_r, u_i)
    else
        throw(ArgumentError("Either Provide V or δ, or u_r and u_i. But not both!"))
    end

    mtkbus = MTKBus(slack; name)
    b = compile_bus(mtkbus; kwargs...)
    set_voltage!(b, u_r + im * u_i)
    set_current!(b, -1.0) # probably injection
    b
end

"""
    pfPV(; P, V, name=:pvbus)

Create a PV bus for power flow analysis.

A PV bus maintains constant active power injection and voltage magnitude.
The reactive power and voltage phase angle are determined by the power flow solution.
"""
function pfPV(; P, V, name=:pvbus, kwargs...)
    @named pv = Library.PVConstraint(; P, V)
    mtkbus = MTKBus(pv; name)
    b = compile_bus(mtkbus; kwargs...)
    set_voltage!(b; mag=V, arg=0)
    i = P/V
    set_current!(b, -i)
    set_default!(b, :pv₊terminal₊i_r, i) # necessary for current source
    set_default!(b, :pv₊terminal₊i_i, 0)
    b
end

"""
    pfPQ(; P=0, Q=0, name=:pqbus)

Create a PQ bus for power flow analysis.

A PQ bus has specified active and reactive power injections.
The voltage magnitude and phase angle are determined by the power flow solution.
"""
function pfPQ(; P=0, Q=0, name=:pqbus, kwargs...)
    @named pq = Library.PQConstraint(; P, Q)
    mtkbus = MTKBus(pq; name)
    b = compile_bus(mtkbus; kwargs...)
    set_voltage!(b; mag=1, arg=0)
    set_current!(b; P, Q)
    b
end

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
