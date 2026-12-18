#=
The controls of the groups. A control is a model of its own next to the units of its bus. It owns
the mismatch `ΔP` or `ΔQ` which the members of its group read. Each one brings its `spec_model`
method, the equations which tie it to the busbar (`control_ties`) and the limiter it attaches as
powerflow callback. The pass which forms its group is in lowering.jl.
=#

####
#### The distributed slack
####

# The control of the distributed slack. It sits on the bus whose angle is the reference of the
# network; `members` are the units which read its ΔP.
struct δControl <: PFControl
    δ::Float64
    members::Vector{VIndex}
end

function spec_model(ctrl::δControl; name)
    model = δControlModel(; name, ctrl.δ)
    members = ctrl.members
    attach = (cf, ns) -> add_pfcallback!(cf, δControlLimiter(Symbol(ns), members))
    setmetadata(model, ComponentPostprocessing, attach)
end
control_ties(::δControl, model, busbar) = [model.u_r ~ busbar.u_r, model.u_i ~ busbar.u_i]
fixes_angle(::δControl) = true

# ΔP holds the angle of the bus at δ. The members read ΔP, so it has to stay a state.
@cached_component function δControlModel(; name)
    params = @parameters δ [description="Angle of the bus, the reference of the network [rad]"]
    vars = @variables begin
        u_r(t), [description="Voltage of the bus, real part [pu]"]
        u_i(t), [description="Voltage of the bus, imaginary part [pu]"]
        ΔP(t), [guess=0, irreducible=true, description="Active power mismatch per share"]
    end
    sys = System([0 ~ angle_diff(δ, u_r, u_i)], t, vars, params; name)
    setmetadata(sys, AngleReference, true)
end

"""
    δControlLimiter(control, members)

Powerflow callback of the angle control named `control`, it enforces the active limits of all
`members` of the distributed slack. It sits on the bus of the control.

It works like [`VControlLimiter`](@ref): the active power the units deliver together is
kept, but split within the limits, units beyond a limit get pinned to it (`_Ppinned`). If the
limits of all units together are not enough, nothing can balance the active power and it throws.
"""
struct δControlLimiter
    control::Symbol
    members::Vector{VIndex}
end

function (limiter::δControlLimiter)(pfs, idx, ctx)
    tol = ctx.tol
    bus = idx.compidx
    ctrl(s) = VIndex(bus, Symbol(limiter.control, :₊, s))
    members = limiter.members
    # explicit indices, a vector in pfs.v would act as a filter and lose the order of members
    permember(s) = Dict(zip(members, pfs[[append_sym(u, s) for u in members]]))
    Sn, Sbase = permember(:Sn), permember(:Sbase)
    P, Pshare = permember(:P), permember(:Pshare)
    Pmin, Pmax = permember(:Pmin), permember(:Pmax)
    pinned = Dict(u => round(Int, x) for (u, x) in permember(:_Ppinned))
    # the powers of a unit are on its Sn, the sums and the violation on the system base like tol
    onsystem(u) = Sn[u] / Sbase[u]
    limit(u, side) = side > 0 ? Pmax[u] : Pmin[u]
    # units with Pshare 0 sit at their P whatever happens, the others carry the slack
    sharing = [u for u in members if Pshare[u] > 0]

    p = pfs[ctrl(:ΔP)]
    Pfree(u, p) = P[u] + Pshare[u] * p
    Pnow(u) = pinned[u] == 0 ? Pfree(u, p) : limit(u, pinned[u])
    # what the network needs from the slack, and what the sharing units can deliver at most
    need = sum(u -> Pnow(u) * onsystem(u), members)
    fixed = sum(u -> Pnow(u) * onsystem(u), setdiff(members, sharing); init=0.0)
    capmin = fixed + sum(u -> limit(u, -1) * onsystem(u), sharing; init=0.0)
    capmax = fixed + sum(u -> limit(u, +1) * onsystem(u), sharing; init=0.0)

    if need > capmax + tol || need < capmin - tol
        MW(x) = round(x * Sbase[first(members)]; sigdigits=6)
        error("The distributed slack has to deliver $(MW(need)) MW, but within the limits of all \
               its units it can only deliver between $(MW(capmin)) and $(MW(capmax)) MW, so \
               nothing balances the active power. Widen Pmin or Pmax, or add a slack.")
    else
        units = [(P[u], Pshare[u], limit(u, -1), limit(u, +1), onsystem(u)) for u in sharing]
        pnew = shared_loading(need - fixed, units, p)
        target = Dict(u => pin_at(Pfree(u, pnew), limit(u, -1), limit(u, +1)) for u in sharing)
    end

    Pnew(u) = target[u] == 0 ? Pfree(u, pnew) : limit(u, target[u])
    violation = maximum(u -> abs(Pnew(u) - Pnow(u)) * onsystem(u), sharing; init=0.0)
    changed = [u for u in sharing if target[u] != pinned[u]]
    if isempty(changed) || violation <= tol
        []
    else
        pins = [append_sym(u, :_Ppinned) => target[u] for u in changed]
        npinned = count(!=(0), values(target))
        message = "$npinned of $(length(sharing)) slack units at P limit"
        [PFProposal(pins; guesses=[ctrl(:ΔP) => pnew], violation, message, priority=1)]
    end
end

####
#### The voltage group
####

# The control of a voltage group. It sits on the bus whose voltage it holds; `members` are the
# units which read its ΔQ.
struct VControl <: PFControl
    V::Float64
    members::Vector{VIndex}
end

function spec_model(ctrl::VControl; name)
    model = VControlModel(; name, ctrl.V)
    members = ctrl.members
    attach = (cf, ns) -> add_pfcallback!(cf, VControlLimiter(Symbol(ns), members))
    setmetadata(model, ComponentPostprocessing, attach)
end
control_ties(::VControl, model, busbar) = [model.umag ~ busbar.u_mag]
fixes_voltage(::VControl) = true

# ΔQ holds the voltage at V unless the group is limited. The members read ΔQ, so it has to stay
# a state.
@cached_component function VControlModel(; name)
    params = @parameters begin
        V, [description="Voltage setpoint of the group [pu]"]
        _Qlimited=0, [description="1 if all units are pinned and the group gave up the voltage"]
    end
    vars = @variables begin
        umag(t), [description="Voltage magnitude of the bus [pu]"]
        ΔQ(t), [guess=0, irreducible=true, description="Reactive power mismatch per share"]
    end
    residual = ifelse(_Qlimited > 0.5, ΔQ, V^2 - umag^2)
    System([0 ~ residual], t, vars, params; name)
end

"""
    VControlLimiter(control, members)

Powerflow callback of the voltage control named `control`, it enforces the reactive limits of
all `members` of its group. It sits on the bus of the control.

While the group holds the voltage, the reactive power it delivers is what the bus needs, however
it is split. So the function works out the split within the limits directly: units beyond a limit
get pinned to it (`_Qpinned`), the others share the rest. If the limits of all units together
are not enough, every unit is pinned and the group gives up the voltage (`vctrl₊_Qlimited`). A
limited group asks for the voltage back once it ends up on the far side of its setpoint.

For a limit given as a curve `Qmin` or `Qmax` of a unit is an observable, so the limits read
here are those at the solved active power.
"""
struct VControlLimiter
    control::Symbol
    members::Vector{VIndex}
end

function (limiter::VControlLimiter)(pfs, idx, ctx)
    tol = ctx.tol
    bus = idx.compidx
    ctrl(s) = VIndex(bus, Symbol(limiter.control, :₊, s))
    members = limiter.members
    # explicit indices, a vector in pfs.v would act as a filter and lose the order of members
    permember(s) = Dict(zip(members, pfs[[append_sym(u, s) for u in members]]))
    Sn, Sbase = permember(:Sn), permember(:Sbase)
    Q, Qshare = permember(:Q), permember(:Qshare)
    Qmin, Qmax = permember(:Qmin), permember(:Qmax)
    pinned = Dict(u => round(Int, x) for (u, x) in permember(:_Qpinned))
    # the powers of a unit are on its Sn, the sums and the violation on the system base like tol
    onsystem(u) = Sn[u] / Sbase[u]
    limit(u, side) = side > 0 ? Qmax[u] : Qmin[u]
    # units with Qshare 0 sit at their Q whatever happens, the others carry the group
    sharing = [u for u in members if Qshare[u] > 0]

    if isempty(sharing)
        # nobody carries the group, so there is nothing to switch
        []
    elseif pfs[ctrl(:_Qlimited)] > 0.5
        # at the upper limit a voltage above the setpoint means less would be enough
        side = pinned[first(sharing)]
        excess = side * (pfs.v[bus, :busbar₊u_mag] - pfs[ctrl(:V)])
        if excess > tol
            changes = Pair[append_sym(u, :_Qpinned) => 0 for u in sharing]
            push!(changes, ctrl(:_Qlimited) => 0)
            message = "voltage group back within Q limits, takes up V control again"
            [PFProposal(changes; violation=excess, message, priority=1)]
        else
            []
        end
    else
        q = pfs[ctrl(:ΔQ)]
        Qfree(u, q) = Q[u] + Qshare[u] * q
        Qnow(u) = pinned[u] == 0 ? Qfree(u, q) : limit(u, pinned[u])
        # what the bus needs from the group, and what the sharing units can deliver at most
        need = sum(u -> Qnow(u) * onsystem(u), members)
        fixed = sum(u -> Qnow(u) * onsystem(u), setdiff(members, sharing); init=0.0)
        capmin = fixed + sum(u -> limit(u, -1) * onsystem(u), sharing; init=0.0)
        capmax = fixed + sum(u -> limit(u, +1) * onsystem(u), sharing; init=0.0)

        if need > capmax + tol
            target = Dict(u => 1 for u in sharing)
            qnew = 0.0
        elseif need < capmin - tol
            target = Dict(u => -1 for u in sharing)
            qnew = 0.0
        else
            units = [(Q[u], Qshare[u], limit(u, -1), limit(u, +1), onsystem(u)) for u in sharing]
            qnew = shared_loading(need - fixed, units, q)
            target = Dict(u => pin_at(Qfree(u, qnew), limit(u, -1), limit(u, +1)) for u in sharing)
        end
        limited = all(!=(0), values(target))

        Qnew(u) = target[u] == 0 ? Qfree(u, qnew) : limit(u, target[u])
        violation = maximum(u -> abs(Qnew(u) - Qnow(u)) * onsystem(u), sharing; init=0.0)
        changed = [u for u in sharing if target[u] != pinned[u]]
        if isempty(changed) || violation <= tol
            []
        else
            changes = Pair[append_sym(u, :_Qpinned) => target[u] for u in changed]
            push!(changes, ctrl(:_Qlimited) => limited ? 1 : 0)
            guesses = [ctrl(:ΔQ) => limited ? 0.0 : qnew]
            npinned = count(!=(0), values(target))
            if limited
                side = target[first(sharing)] > 0 ? "upper" : "lower"
                message = "all units of voltage group at $side Q limit, gives up V control"
            else
                message = "$npinned of $(length(sharing)) units of voltage group at Q limit"
            end
            [PFProposal(changes; guesses, violation, message, priority=1)]
        end
    end
end
