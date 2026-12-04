"""
    powerflow_model(nw::Network; external_angle_ref=false, warn=true) -> Network

The powerflow network of `nw`. It is just another NetworkDynamics `Network` on
the same graph, derived from the dynamic one: dynamic models are replaced by
static ones where the powerflow needs it, so a generator becomes a PV unit, a
dynamic load a PQ unit, and so on.

The powerflow network is never simulated in time, it is only used to find a
steady state. The dynamic network shares this steady state, so it can be
initialized at the operating point found by the powerflow, see
[`solve_powerflow`](@ref) and [`initialize_from_pf`](@ref).

Some models, such as pi lines or static shunts, need no special treatment:
their equations are equally valid during transients and in the powerflow. Other
models are replaced according to their `:pfmodel` metadata, see
[`set_pfmodel!`](@ref). How the static model is derived from the dynamic one can
be defined either on the bus level or on the injector level:
```julia
set_pfmodel!(bus, pfPQ(; P=-1.0, Q=0))         # the whole bus acts as PQ
set_pfmodel!(bus, :gen => pfPV(; P=1.0, V=1))  # injector `gen` is replaced by PV, the rest stays
```

Any model with the same interface is a valid replacement. The common ones come as presets,
[`pfPQ`](@ref), [`pfPV`](@ref) and [`pfSlack`](@ref), which also bring things like reactive
limits, see [`PowerflowSpec`](@ref).

## Keyword Arguments
- `external_angle_ref=false`: set to `true` if a model of your own fixes the angle. Otherwise a
  network in which no preset fixes the angle warns.
- `warn=true`: `false` silences all warnings
"""
function powerflow_model(nw::Network; external_angle_ref=false, warn=true)
    lowered = lower_specs(nw; external_angle_ref, warn)
    vfs = map(eachindex(lowered)) do i
        # a satellite sits on a loopback edge, so it has to output current
        compile_spec(lowered[i], nw.im.vertexm[i]; current_source=is_injector(nw, i), warn)
    end
    efs = powerflow_model.(nw.im.edgem)
    Network(nw.im.g, vfs, efs; check_graphelement=false)
end

# The explicit powerflow model of a component, or the component itself
powerflow_model(cm::NetworkDynamics.ComponentModel) = has_pfmodel(cm) ? get_pfmodel(cm) : cm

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
