#=
The P channels and the models they compile to.

A channel brings its struct, a `spec_model` method and the model the method returns. The model
is a cached component which uses the variables of the unit's base (`UnitBusBase` or
`UnitInjectorBase`) by name: a P channel writes `Pinj`, a Q channel writes `Qinj`, and both may
read `umag`, `u_r`, `u_i` and, for a Q channel, `Pinj`. A reference channel writes nothing, it
fixes the angle or `umag` and leaves the injection free. `explicit_power` says which kind a channel is,
the base of the unit picks its equations by it. The fields of the channel arrive as defaults,
so one cached system serves every value. A shared channel has no model, lowering replaces it.
=#

"""
    HoldP(; P)

Injects `P`.
"""
@kwdef struct HoldP <: PChannel
    P::Float64
end

spec_model(ch::HoldP; name) = HoldPModel(; name, ch.P)
explicit_power(::HoldP) = true

@cached_component function HoldPModel(; name)
    params = @parameters P [description="Active power injection [pu on Sn]"]
    vars = @variables Pinj(t)
    System([Pinj ~ P], t, vars, params; name)
end

"""
    Sharedδ(; P, Pshare=1, Pmin=nothing, Pmax=nothing, δ=nothing)

Takes a share of the distributed slack: the unit injects `P + Pshare*ΔP`, with one `ΔP` for
all `Sharedδ` units of the network.

One of the units declares `δ`. Its bus becomes the angle reference of the network and gets the
control of the slack, with the angle as `δctrl₊δ`. Without such a unit, or with a
[`Refδ`](@ref) in the network, there is no slack and every unit just injects `P`.

`P` and `Pshare` are in pu of `Sn`, so `Pshare = 1` shares the mismatch by rating and
`Pshare = P` by dispatch. The limits `Pmin` and `Pmax` are enforced by the mode switching of
[`solve_powerflow`](@ref).
"""
struct Sharedδ <: PChannel
    P::Float64
    Pshare::Float64
    Plim::StaticLimit
    δ::Union{Nothing,Float64}
end
function Sharedδ(; P, Pshare=1, Pmin=nothing, Pmax=nothing, δ=nothing)
    Sharedδ(P, Pshare, StaticLimit(Pmin, Pmax), δ)
end

lowering_pass(::Sharedδ) = slack_groups

# A Sharedδ whose group is explicit: the unit reads ΔP from `source`, the control of its group.
struct PGroupMember <: PChannel
    P::Float64
    Pshare::Float64
    Plim::StaticLimit
    source::VIndex
end

spec_model(ch::PGroupMember; name) = PGroupMemberModel(; name, ch.P, ch.Pshare, ch.Plim, limit_defaults(ch.Plim, :P)...)
explicit_power(::PGroupMember) = true
external_inputs(ch::PGroupMember) = [:ΔP => ch.source]

# ΔP has no equation here, it arrives as an external input. A unit at a limit is pinned there by
# the switching loop.
@cached_component function PGroupMemberModel(; name, Plim)
    @structural limit_shape(Plim)
    limsys, Pmin, Pmax = limit_model(Plim, :P)
    params = @parameters begin
        P, [description="Active power injection [pu on Sn]"]
        Pshare, [description="Share of the active power mismatch of the network"]
        _Ppinned=0, [description="+1 if the unit sits at Pmax, -1 at Pmin, 0 if it follows ΔP"]
    end
    vars = @variables begin
        Pinj(t)
        ΔP(t), [guess=0, description="Active power mismatch per share"]
    end
    eqs = [Pinj ~ ifelse(_Ppinned > 0.5,  # at upper limit, hold there
                      Pmax,
                  ifelse(_Ppinned < -0.5, # at lower limit, hold there
                      Pmin,
                  # else: between limits, follow the slack
                      P + Pshare*ΔP))
          ]
    sys = System(eqs, t, vars, params; name)
    extend(sys, limsys; name)
end

"""
    Refδ(; δ=0)

Fixes the angle of the bus and takes all the active power which is left over, so no other unit
shares it.
"""
@kwdef struct Refδ <: PChannel
    δ::Float64 = 0
end

spec_model(ch::Refδ; name) = RefδModel(; name, ch.δ)
explicit_power(::Refδ) = false
fixes_angle(::Refδ) = true

@cached_component function RefδModel(; name)
    params = @parameters δ [description="Angle of the bus [rad]"]
    vars = @variables u_r(t) u_i(t)
    sys = System([0 ~ angle_diff(δ, u_r, u_i)], t, vars, params; name)
    setmetadata(sys, AngleReference, true)
end

# The angle of the voltage counted from δ, in (-π, π]: the angle of u rotated back by δ. Unlike
# `atan(u_i, u_r) - δ` it is zero only at δ itself, for any δ, and its jump lies opposite of it.
angle_diff(δ, u_r, u_i) = atan(u_i*cos(δ) - u_r*sin(δ), u_r*cos(δ) + u_i*sin(δ))
