####
#### Presets
####

"""
    pfPQ(;
        P, Q,
        Sn=nothing,
        Pshare=nothing, Pmin=nothing, Pmax=nothing,  # opt into distributed slack share
        k=nothing, V=1, Qmin=nothing, Qmax=nothing,  # opt into Q-V droop Q + k*(V - |u|)
        capability=nothing,                          # instead of Qmin and Qmax, see CapabilityCurve
    )

Fixed active and reactive power. With a `Pshare` the unit takes part in the distributed slack,
a load for example, see [`Sharedδ`](@ref). With a droop gain `k` the reactive power follows the
voltage, see [`QVDroop`](@ref).
"""
function pfPQ(; P, Q, Pshare=nothing, Pmin=nothing, Pmax=nothing, k=nothing, V=1,
              Qmin=nothing, Qmax=nothing, capability=nothing, Sn=nothing, kwargs...)
    _refuse_compile_kw(:pfPQ, kwargs)
    p = isnothing(Pshare) ? HoldP(; P) : Sharedδ(; P, Pshare, Pmin, Pmax)
    q = isnothing(k) ? HoldQ(; Q) : QVDroop(; Q, k, V, Qmin, Qmax, capability)
    PowerflowSpec(p, q; Sn)
end

"""
    pfPV(;
        P, V,
        Sn=nothing,
        Q=0, Qshare=1, Qmin=nothing, Qmax=nothing,        # share and limits within the voltage group
        target=:self,                                     # the bus whose voltage the group holds
        Pshare=1, Pmin=nothing, Pmax=nothing, δ=nothing,  # distributed slack, Pshare=nothing opts out
        capability=nothing,                               # instead of Qmin and Qmax, see CapabilityCurve
    )

Regulates the voltage magnitude of its bus, or of `target`, to `V`, see [`SharedV`](@ref), and
takes part in the distributed slack, see [`Sharedδ`](@ref). With `δ` the unit's bus becomes the
angle reference of the slack.
"""
function pfPV(; P, V, Q=0, Pshare=1, Pmin=nothing, Pmax=nothing, Qshare=1,
              Qmin=nothing, Qmax=nothing, capability=nothing, target=:self, δ=nothing, Sn=nothing,
              kwargs...)
    _refuse_compile_kw(:pfPV, kwargs)
    if isnothing(Pshare) && !isnothing(δ)
        throw(ArgumentError("A unit with Pshare = nothing does not share the active power, so it cannot declare the angle δ for the distributed slack."))
    end
    p = isnothing(Pshare) ? HoldP(; P) : Sharedδ(; P, Pshare, Pmin, Pmax, δ)
    q = SharedV(; V, Q, Qshare, Qmin, Qmax, capability, target)
    PowerflowSpec(p, q; Sn)
end

"""
    pfSlack(; V, δ=0)

Fixed voltage magnitude and angle, see [`Refδ`](@ref) and [`RefV`](@ref).
"""
function pfSlack(; V, δ=0, kwargs...)
    _refuse_compile_kw(:pfSlack, kwargs)
    PowerflowSpec(Refδ(; δ), RefV(; V))
end

# A preset is no compiled bus, so keywords meant for compile_bus get a hint instead of a
# MethodError. The names are in the message, since a misspelled keyword lands here too.
function _refuse_compile_kw(preset, kwargs)
    if !isempty(kwargs)
        names = join(keys(kwargs), ", ")
        throw(ArgumentError("$preset got keywords it does not take: $names. It returns a powerflow \
                             spec, not a compiled bus, so it no longer passes keywords on to \
                             compile_bus. Settings like current_source, assume_io_coupling or \
                             Vbase are not needed, the powerflow builds the model to match the \
                             dynamic bus."))
    end
end

####
#### Specs
####

abstract type PChannel end
abstract type QChannel end

# The control of a group. It is no part of an injector: it sits on a bus as a model of its own.
abstract type PFControl end

"""
    PowerflowSpec(p, q; Sn=nothing)

Declares how an injector behaves in the powerflow. With [`set_pfmodel!`](@ref) a spec takes
the place of a model: of the whole bus model, or of one injector model within the bus.

Each unit only says what it does, and the powerflow works out how the units act together. So
several units can hold the voltage of one bus, the slack can be spread over many units and
limits are respected, without modelling any of that by hand.

A spec is usually made by one of the presets:
- [`pfPQ`](@ref): fixed active and reactive power, optionally with a Q-V droop
- [`pfPV`](@ref): fixed active power and voltage, with reactive limits `Qmin` and `Qmax` or a
  capability curve. PV units on one bus share the reactive power, and they can take a share of
  the distributed slack within `Pmin` and `Pmax`.
- [`pfSlack`](@ref): fixed voltage and angle

```julia
set_pfmodel!(bus, pfPV(; P=1, V=1, Qmin=-0.3, Qmax=0.5))   # replaces the whole bus
set_pfmodel!(bus, :gen => pfPV(; P=1, V=1))                # replaces only the injector `gen`
```

Internally a spec is a pair of channels, `p` for the active and `q` for the reactive power, and
a preset only picks the two. The P channels are [`HoldP`](@ref), [`Sharedδ`](@ref) and
[`Refδ`](@ref), the Q channels [`HoldQ`](@ref), [`SharedV`](@ref), [`RefV`](@ref) and
[`QVDroop`](@ref). They can be combined by hand, `PowerflowSpec(HoldP(; P=1), RefV(; V=1))`.

Powers are injections into the bus in pu of `Sn`, which follows the system base if not given.
Voltages are in pu of the voltage base of the bus. The fields of the channels become parameters
of the powerflow model, `P`, `V`, `Qmax` and so on.
"""
struct PowerflowSpec{P<:PChannel,Q<:QChannel}
    p::P
    q::Q
    Sn::Union{Nothing,Float64}
end
PowerflowSpec(p, q; Sn=nothing) = PowerflowSpec(p, q, isnothing(Sn) ? nothing : Float64(Sn))

# A spec only becomes a model inside the powerflow, so a bus built from one gets a hint.
function compile_bus(::PowerflowSpec; kwargs...)
    throw(ArgumentError("A powerflow spec is no model of its own. Attach it to a dynamic bus with \
                         pf= or set_pfmodel!, or build the bus from a library model such as \
                         SlackAlgebraic."))
end

# Injectors of an MTKBus replaced by name, each by a spec or by an injector model of its own
const Replacements = Vector{Pair{Symbol,Union{PowerflowSpec,System}}}

"""
    PFRecipe(vm, base, replacements, controls)

How to get the powerflow model of a vertex from its dynamic model. It is made from the
`:pfmodel` metadata once, nothing reads that metadata afterwards. Lowering works on the specs
inside the recipes, and `build_pfmodel` then follows each recipe.

`vm` is the dynamic model and `base` is what the powerflow model starts from: `vm` itself, an
explicit powerflow model, or a `PowerflowSpec` which replaces the whole vertex. The base is then
modified: `replacements` swap injectors of the base by name, each for a spec or an injector
model (a `System`), and `controls` are added on top, as `name => control`. Replacements only
occur when `base` is `vm` itself.
"""
struct PFRecipe
    vm::VertexModel
    base::Union{VertexModel,PowerflowSpec}
    replacements::Replacements
    controls::Vector{Pair{Symbol,PFControl}}
end

# A unit is referred to like a subsystem in ND: `VIndex(vertex, terminal)` for a unit which
# replaces a terminal, `VIndex(vertex)` for one which replaces the whole vertex. That one has no
# namespace, its symbols sit on the vertex itself.

# the name of a parameter or variable of a unit within its vertex, and its index
with_namespace(::Nothing, s::Symbol) = s
with_namespace(ns::Symbol, s::Symbol) = Symbol(ns, :₊, s)
append_sym(u::VIndex, s) = VIndex(u.compidx, with_namespace(u.subidx, s))

