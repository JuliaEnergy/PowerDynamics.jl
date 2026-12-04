#=
The Q channels and the models they compile to, built like the P channels in channels_p.jl. A
model which switches modes attaches its powerflow callback itself, through
`ComponentPostprocessing`.
=#

"""
    HoldQ(; Q)

Injects `Q`.
"""
@kwdef struct HoldQ <: QChannel
    Q::Float64
end

spec_model(ch::HoldQ; name) = HoldQModel(; name, ch.Q)

@cached_component function HoldQModel(; name)
    params = @parameters Q [description="Reactive power injection [pu on Sn]"]
    vars = @variables Qinj(t)
    System([Qinj ~ Q], t, vars, params; name)
end

"""
    SharedV(; V, Q=0, Qshare=1, Qmin=nothing, Qmax=nothing, capability=nothing, target=:self)

Holds the voltage magnitude of a bus at `V`, together with all other units which hold the same
bus. They form a voltage group: each unit injects `Q + Qshare*ΔQ`, with one `ΔQ` for the group.

`target` is the bus the unit holds: `:self` for its own bus, a `VIndex` for another one, or
`:hvside` for the one bus its own bus is connected to, the high voltage side of its
transformer. All units of a group have to declare the same `V`. It ends up as `vctrl₊V` on the
target bus, where the control of the group sits. A unit which holds its own bus alone keeps
its `V`. On a bus with a [`RefV`](@ref) there is no group and the units just inject `Q`.

The limits are `Qmin` and `Qmax`, or a `capability` table of points `(P, Qmin, Qmax)`, see
[`CapabilityCurve`](@ref). They are enforced by the mode switching of
[`solve_powerflow`](@ref).
"""
struct SharedV <: QChannel
    V::Float64
    Q::Float64
    Qshare::Float64
    Qlim::Union{StaticLimit,CapabilityCurve}
    target::Union{Symbol,VIndex}
end
function SharedV(; V, Q=0, Qshare=1, Qmin=nothing, Qmax=nothing, capability=nothing, target=:self)
    if target isa Symbol && !(target in (:self, :hvside))
        throw(ArgumentError("The target of a voltage group is :self, :hvside or a VIndex of a bus, not :$target."))
    elseif target isa VIndex && !isnothing(target.subidx)
        throw(ArgumentError("The target of a voltage group is a bus, $target points into one."))
    end
    SharedV(V, Q, Qshare, reactive_limit(Qmin, Qmax, capability), target)
end

lowering_pass(::SharedV) = voltage_groups

# A SharedV whose group is explicit, like PGroupMember. The limits of a member are no part of the
# equations. A unit at a limit is pinned there by the switching loop, so within one solve nothing
# switches.
struct QGroupMember <: QChannel
    Q::Float64
    Qshare::Float64
    Qlim::Union{StaticLimit,CapabilityCurve}
    source::VIndex
end

spec_model(ch::QGroupMember; name) = QGroupMemberModel(; name, ch.Q, ch.Qshare, ch.Qlim, limit_defaults(ch.Qlim, :Q)...)
external_inputs(ch::QGroupMember) = [:ΔQ => ch.source]

@cached_component function QGroupMemberModel(; name, Qlim)
    @structural limit_shape(Qlim)
    limsys, Qmin, Qmax = limit_model(Qlim, :Q)
    params = @parameters begin
        Q, [description="Reactive power injection [pu on Sn]"]
        Qshare, [description="Share of the reactive power mismatch of the bus"]
        _Qpinned=0, [description="+1 if the unit sits at Qmax, -1 at Qmin, 0 if it follows ΔQ"]
    end
    vars = @variables begin
        Qinj(t)
        ΔQ(t), [guess=0, description="Reactive power mismatch per share"]
    end
    eqs = [Qinj ~ ifelse(_Qpinned > 0.5,  # at upper limit, hold there
                      Qmax,
                  ifelse(_Qpinned < -0.5, # at lower limit, hold there
                      Qmin,
                  # else: between limits, follow the group
                      Q + Qshare*ΔQ))
          ]
    sys = System(eqs, t, vars, params; name)
    extend(sys, limsys; name)
end

# A SharedV which is alone on its bus: it holds the voltage at V with whatever Q that takes. At a
# limit the switching loop pins it there and the voltage is free.
struct HoldV <: QChannel
    V::Float64
    Qlim::Union{StaticLimit,CapabilityCurve}
end

function spec_model(ch::HoldV; name)
    model = HoldVModel(; name, ch.V, ch.Qlim, limit_defaults(ch.Qlim, :Q)...)
    attach = (cf, ns) -> add_pfcallback!(cf, HoldVLimiter(isempty(ns) ? nothing : Symbol(ns)))
    setmetadata(model, ComponentPostprocessing, attach)
end

@cached_component function HoldVModel(; name, Qlim)
    @structural limit_shape(Qlim)
    limsys, Qmin, Qmax = limit_model(Qlim, :Q)
    params = @parameters begin
        V, [description="Voltage setpoint of the bus [pu]"]
        _Qpinned=0, [description="+1 if the unit sits at Qmax, -1 at Qmin, 0 if it holds the voltage"]
    end
    # Qinj has to stay a state. Solved out of the current equations it would be divided by a
    # voltage component which is zero at a flat start.
    vars = @variables begin
        Qinj(t), [guess=0, irreducible=true, description="Reactive power injection [pu on Sn]"]
        umag(t)
    end
    # One equation whose role follows the mode: a free unit holds the voltage, a pinned one sits
    # at its limit and leaves the voltage free.
    eqs = [0 ~ ifelse(_Qpinned > 0.5,  # at upper limit, hold there
                   Qinj - Qmax,
               ifelse(_Qpinned < -0.5, # at lower limit, hold there
                   Qinj - Qmin,
               # else: between limits, hold V
                   V^2 - umag^2))
          ]
    sys = System(eqs, t, vars, params; name)
    extend(sys, limsys; name)
end

"""
    HoldVLimiter(unit)

Powerflow callback of a unit which holds the voltage of its bus alone, it enforces the reactive
limits of that unit. `unit` is the terminal the unit replaces, nothing for a unit which replaces
the whole vertex.

Beyond a limit the unit is pinned to it (`_Qpinned`) and gives up the voltage. It asks for the
voltage back once it ends up on the far side of its setpoint.
"""
struct HoldVLimiter
    unit::Union{Nothing,Symbol}
end

function (limiter::HoldVLimiter)(pfs, idx, ctx)
    tol = ctx.tol
    unit(s) = VIndex(idx.compidx, with_namespace(limiter.unit, s))
    Qinj, Qmin, Qmax = pfs[unit(:Qinj)], pfs[unit(:Qmin)], pfs[unit(:Qmax)]
    # Q is on the Sn of the unit, the violation on the system base like tol
    onsystem = pfs[unit(:Sn)] / pfs[unit(:Sbase)]
    above = (Qinj - Qmax) * onsystem
    below = (Qmin - Qinj) * onsystem
    side = round(Int, pfs[unit(:_Qpinned)])
    who = something(limiter.unit, "unit")

    if side != 0
        # at the upper limit a voltage above the setpoint means less would be enough
        excess = side * (pfs[unit(:umag)] - pfs[unit(:V)])
        if excess > tol
            message = "$who back within Q limits, takes up V control again"
            [PFProposal([unit(:_Qpinned) => 0]; violation=excess, message, priority=1)]
        else
            []
        end
    elseif above > tol
        message = "$who at upper Q limit, gives up V control"
        [PFProposal([unit(:_Qpinned) => 1]; violation=above, message, priority=1)]
    elseif below > tol
        message = "$who at lower Q limit, gives up V control"
        [PFProposal([unit(:_Qpinned) => -1]; violation=below, message, priority=1)]
    else
        []
    end
end

"""
    RefV(; V)

Fixes the voltage magnitude of the bus and takes all the reactive power which is left over, so
no other unit on the bus shares it.
"""
@kwdef struct RefV <: QChannel
    V::Float64
end

spec_model(ch::RefV; name) = RefVModel(; name, ch.V)

# Qinj has to stay a state, like in HoldVModel. It does not appear in the voltage equation, so
# `implicit_output` ties it to that equation; otherwise `umag` ends up as a further state.
@cached_component function RefVModel(; name)
    params = @parameters V [description="Voltage magnitude of the bus [pu]"]
    vars = @variables begin
        Qinj(t), [guess=0, irreducible=true, description="Reactive power injection [pu on Sn]"]
        umag(t)
    end
    System([0 ~ V^2 - umag^2 + implicit_output(Qinj)], t, vars, params; name)
end

"""
    QVDroop(; Q, k, V=1, Qmin=nothing, Qmax=nothing, capability=nothing)

Injects `Q + k*(V - |u|)` within `Qmin` and `Qmax`, or within the limits of a `capability`
table as for [`SharedV`](@ref).
"""
struct QVDroop <: QChannel
    Q::Float64
    k::Float64
    V::Float64
    Qlim::Union{StaticLimit,CapabilityCurve}
end
function QVDroop(; Q, k, V=1, Qmin=nothing, Qmax=nothing, capability=nothing)
    QVDroop(Q, k, V, reactive_limit(Qmin, Qmax, capability))
end

spec_model(ch::QVDroop; name) = QVDroopModel(; name, ch.Q, ch.k, ch.V, ch.Qlim, limit_defaults(ch.Qlim, :Q)...)

# The unit stays a PQ unit at its limits, the clamp only bends its Q. So nothing switches and
# there is no pf callback.
@cached_component function QVDroopModel(; name, Qlim)
    @structural limit_shape(Qlim)
    limsys, Qmin, Qmax = limit_model(Qlim, :Q)
    params = @parameters begin
        Q, [description="Reactive power injection at voltage V [pu on Sn]"]
        k, [description="Droop gain [pu on Sn per pu voltage]"]
        V, [description="Voltage at which the unit injects Q [pu]"]
    end
    vars = @variables Qinj(t) umag(t)
    eqs = [Qinj ~ min(max(Q + k*(V - umag), Qmin), Qmax)]
    sys = System(eqs, t, vars, params; name)
    extend(sys, limsys; name)
end
