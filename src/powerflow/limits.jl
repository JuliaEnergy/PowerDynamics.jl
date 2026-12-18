#=
The limits of the channels, and what the limiters of the groups share.
=#

"""
    StaticLimit(min, max)

A constant lower and upper limit of a channel, `Pmin` and `Pmax` or `Qmin` and `Qmax`.
"""
struct StaticLimit
    min::Float64
    max::Float64
    StaticLimit(min, max) = new(something(min, -Inf), something(max, Inf))
end

"""
    CapabilityCurve(P, Qmin, Qmax)
    CapabilityCurve(points)

The reactive limits of a unit as curves over its active power, given at the points `P` (strictly
ascending, in pu of `Sn`). They are linear between the points and flat beyond the ends. The
second form takes a table of points `(P, Qmin, Qmax)`.
"""
struct CapabilityCurve
    P::Vector{Float64}
    Qmin::Vector{Float64}
    Qmax::Vector{Float64}
    function CapabilityCurve(P, Qmin, Qmax)
        length(P) >= 2 || throw(ArgumentError("A capability curve needs at least two points."))
        length(P) == length(Qmin) == length(Qmax) || throw(ArgumentError("P, Qmin and Qmax of a capability curve need the same length."))
        all(diff(P) .> 0) || throw(ArgumentError("The P of a capability curve has to be strictly ascending."))
        new(P, Qmin, Qmax)
    end
end
function CapabilityCurve(points)
    all(pt -> length(pt) == 3, points) || throw(ArgumentError("The points of a capability table are (P, Qmin, Qmax)."))
    CapabilityCurve([pt[1] for pt in points], [pt[2] for pt in points], [pt[3] for pt in points])
end

# The reactive limit a Q channel gets from the keywords of its constructor
function reactive_limit(Qmin, Qmax, capability)
    if isnothing(capability)
        StaticLimit(Qmin, Qmax)
    elseif !isnothing(Qmin) || !isnothing(Qmax)
        throw(ArgumentError("A capability table gives Qmin and Qmax, they cannot be set as well."))
    else
        capability isa CapabilityCurve ? capability : CapabilityCurve(capability)
    end
end

# A channel model is cached by the shape of its limit, the values come in as defaults. So each
# kind of limit has three parts: its shape, its model, and its values as defaults of that model.
# The model declares `Xmin` and `Xmax` for `X` = :P or :Q and returns them with its system, which
# the channel model merges into itself with `extend`.

limit_shape(::StaticLimit) = StaticLimit
limit_shape(lim::CapabilityCurve) = (CapabilityCurve, length(lim.P))

function limit_model(::StaticLimit, X)
    Xmin, Xmax = Symbol(X, :min), Symbol(X, :max)
    params = @parameters begin
        $Xmin, [description="Lower limit of $X [pu on Sn]"]
        $Xmax, [description="Upper limit of $X [pu on Sn]"]
    end
    sys = System(Equation[], t, [], params; name=:limit)
    (sys, params...)
end
limit_defaults(lim::StaticLimit, X) = [Symbol(X, :min) => lim.min, Symbol(X, :max) => lim.max]

# The limits are the outputs of a table over `Pinj`, so a pinned unit follows the curve within the
# solve.
function limit_model(lim::CapabilityCurve, X)
    X == :Q || throw(ArgumentError("A capability curve limits Q, not $X."))
    vars = @variables begin
        Pinj(t)
        Qmin(t), [description="Lower reactive power limit at Pinj [pu on Sn]"]
        Qmax(t), [description="Upper reactive power limit at Pinj [pu on Sn]"]
    end
    table = CapabilityTable(; n=length(lim.P), name=:capability)
    eqs = [table.P ~ Pinj, Qmin ~ table.Qmin, Qmax ~ table.Qmax]
    sys = System(eqs, t, vars, []; name=:limit, systems=[table])
    (sys, Qmin, Qmax)
end
function limit_defaults(lim::CapabilityCurve, X)
    X == :Q || throw(ArgumentError("A capability curve limits Q, not $X."))
    args = Pair{Symbol,Float64}[]
    for k in eachindex(lim.P)
        push!(args, Symbol(:capability₊P, k) => lim.P[k],
                    Symbol(:capability₊Qmin, k) => lim.Qmin[k],
                    Symbol(:capability₊Qmax, k) => lim.Qmax[k])
    end
    args
end

"""
    CapabilityTable(; n, name)

Table of the reactive limits through the `n` points (`P1`, `Qmin1`, `Qmax1`) … , linear between
them and flat beyond the first and the last. The points are parameters of the block, with `P`
strictly ascending.
"""
function CapabilityTable(; n, name)
    Ps = [only(@parameters $(Symbol(:P, k)) [description="Active power of point $k [pu on Sn]"]) for k in 1:n]
    Qmins = [only(@parameters $(Symbol(:Qmin, k)) [description="Lower reactive power limit at point $k [pu on Sn]"]) for k in 1:n]
    Qmaxs = [only(@parameters $(Symbol(:Qmax, k)) [description="Upper reactive power limit at point $k [pu on Sn]"]) for k in 1:n]
    @variables begin
        P(t), [description="Active power of the unit [pu on Sn]", input=true]
        Qmin(t), [description="Lower reactive power limit at P [pu on Sn]", output=true]
        Qmax(t), [description="Upper reactive power limit at P [pu on Sn]", output=true]
    end
    # each segment adds its slope times the part of P inside it
    function interpolate(Qs)
        segments = map(1:n-1) do k
            slope = (Qs[k+1] - Qs[k]) / (Ps[k+1] - Ps[k])
            slope * (max(Ps[k], min(P, Ps[k+1])) - Ps[k])
        end
        Qs[1] + sum(segments)
    end
    eqs = [Qmin ~ interpolate(Qmins), Qmax ~ interpolate(Qmaxs)]
    System(eqs, t, [P, Qmin, Qmax], [Ps; Qmins; Qmaxs]; name)
end

pin_at(X, Xmin, Xmax) = X >= Xmax ? 1 : (X <= Xmin ? -1 : 0)

# The mismatch per share at which the units, each within its limits, deliver `need` together. A
# unit is (X, share, Xmin, Xmax, weight), with X the active or reactive power on the base of the
# unit and the weight which brings it onto the base of `need`. The delivered power
# only grows with the mismatch, so bracket and bisect.
function shared_loading(need, units, q0)
    function delivered(q)
        sum(units) do (X, share, Xmin, Xmax, weight)
            clamp(X + share * q, Xmin, Xmax) * weight
        end
    end
    # a need right at the summed limits may be out of reach by rounding, so the bracket search
    # gives up after a while and the bisection ends at the limit
    (a, b) = (q0, q0)
    step = max(1.0, abs(q0))
    for _ in 1:60
        delivered(a) > need || break
        a -= step
        step *= 2
    end
    for _ in 1:60
        delivered(b) < need || break
        b += step
        step *= 2
    end
    for _ in 1:100
        mid = (a + b) / 2
        if delivered(mid) < need
            a = mid
        else
            b = mid
        end
    end
    (a + b) / 2
end
