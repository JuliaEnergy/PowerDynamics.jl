"""
    PFProposal(changes; violation, message, priority, guesses=[])

One change a powerflow callback asks for after a converged solve. A callback is called as
`f(pfs, idx, ctx)` and returns a vector of proposals, empty if it is content.

- `changes`: `index => value` pairs for parameters, the change itself. Two proposals with equal
  `changes` count as the same proposal.
- `guesses`: `index => value` pairs for states, start values for the next solve.
- `violation`: how far off the component is, in pu on the bases of the network: a voltage on
  the base of its bus, a power on the system base. It ranks proposals of the same kind.
- `message`: What the proposal does. The log prints it after the index of the component.
- `priority`: an integer, lower acts first. Every time a proposal was applied before, it counts
  one priority lower, and in each round only the best priority present acts. Limits use 1,
  stepped devices 2+.

A proposal is applied as a whole or not at all. A callback which could do one of several things
returns several proposals.
"""
struct PFProposal
    changes::Vector{Pair}
    guesses::Vector{Pair}
    violation::Float64
    message::String
    priority::Int
end
function PFProposal(changes; violation, message, priority, guesses=Pair[])
    PFProposal(changes, guesses, violation, message, priority)
end

"""
    PFSwitchingError

Thrown by [`solve_powerflow`](@ref) when the mode switching does not come to an end.
`pfs` is the last solution, `pending` the proposals nobody applied and `history` the applied
`idx => proposal` pairs of every round.
"""
struct PFSwitchingError <: Exception
    reason::String
    pfs::NWState
    pending::Vector{Pair{Any,PFProposal}}
    history::Vector{Vector{Pair{Any,PFProposal}}}
end

function Base.showerror(io::IO, e::PFSwitchingError)
    println(io, "PFSwitchingError: the mode switching of the powerflow $(e.reason).")
    println(io, "Still wanted:")
    for (idx, p) in first(e.pending, 10)
        println(io, "  $idx: $(p.message)")
    end
    length(e.pending) > 10 && println(io, "  and $(length(e.pending) - 10) more")

    applied = [p for chosen in e.history for (_, p) in chosen]
    moves = unique(ip -> last(ip).changes, [ip for chosen in e.history for ip in chosen])
    counts = [count(a -> _samemove(a, p), applied) for (_, p) in moves]
    println(io, "Applied most often:")
    for i in first(sortperm(counts; rev=true), 10)
        idx, p = moves[i]
        println(io, "  $(counts[i])×  $idx: ", join(p.changes, ", "))
    end
    print(io, "The last solution is in the field pfs of the error.")
end

"""
    powerflow_model(nw::Network; external_angle_ref=false, warn=true, sparse=nothing) -> Network

The powerflow network of `nw`. It is just another NetworkDynamics `Network` on
the same graph, derived from the dynamic one: dynamic models are replaced by
static ones where the powerflow needs it, so a generator becomes a PV unit, a
dynamic load a PQ unit, and so on.

The powerflow network is never simulated in time, it is only used to find a
steady state. The dynamic network shares this steady state, so it can be
initialized at the operating point found by the powerflow, see
[`solve_powerflow`](@ref) and [`initialize_from_pf`](@ref). That is the only way
back: all components of the powerflow network are copies, so editing them does
not change `nw`. Which values of the solved powerflow the dynamic init takes is
described in [`initialize_from_pf`](@ref).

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
- `sparse=nothing`: whether the network gets a sparse jacobian prototype, with one present
  [`find_fixpoint`](@extref NetworkDynamics.find_fixpoint) picks a sparse-aware solver.
  `nothing` means auto: true for more than 50 buses false otherwise.
"""
function powerflow_model(nw::Network; external_angle_ref=false, warn=true, sparse=nothing)
    sparse = isnothing(sparse) ? nv(nw) > 50 : sparse

    check_init_style(nw)
    recipes = extract_recipes(nw)
    recipes = lower_specs(nw, recipes; external_angle_ref, warn)
    vfs = map(eachindex(recipes)) do i
        # a satellite sits on a loopback edge, so it has to output current
        build_pfmodel(recipes[i], nw.im.vertexm[i]; current_source=is_injector(nw, i), warn)
    end
    efs = map(nw.im.edgem) do em
        # a copy without the init result, like the vertices
        pfm = copy(powerflow_model(em))
        NetworkDynamics.delete_init_snapshot!(pfm)
        # the powerflow network has the same injectors, and a loopback edge is what makes one
        if is_loopback(pfm) != is_loopback(em)
            error("The edge $(em.name) and its powerflow model $(pfm.name) disagree on being a \
                   LoopbackConnection. The powerflow network keeps the injectors of the dynamic \
                   one, so a loopback edge needs a loopback edge as powerflow model and a line \
                   needs a line.")
        end
        pfm
    end
    pfnw = Network(nw.im.g, vfs, efs; check_graphelement=false)

    if sparse
        try
            # the forward-diff check of the pattern costs more than the tracing itself
            set_jac_prototype!(pfnw; check=false, warn)
        catch e
            warn && @warn "Could not set sparse jacobian prototype for powerflow model! Falling back to dense solver. Error: $e"
        end
    end
    pfnw
end

# The powerflow reads the defaults of a component as the model. A component in the traditional
# style has its init results among them, and init values set by hand on a component without style
# have no meaning here. Both are refused, so the only init result is a snapshot.
function check_init_style(nw)
    comps = [nw.im.vertexm; nw.im.edgem]
    explicit = [get_pfmodel(cm) for cm in comps if has_pfmodel(cm)]
    comps = [comps; filter(m -> m isa NetworkDynamics.ComponentModel, explicit)]
    style = NetworkDynamics.writeback_style
    traditional = [cm.name for cm in comps if style(cm) === :traditional]
    with_inits = [cm.name for cm in comps if isnothing(style(cm)) && !isempty(get_inits_dict(cm))]
    if !isempty(traditional)
        error("$(length(traditional)) components were initialized with the traditional writeback \
               of initialize_component! or initialize_componentwise!: $(_name_list(traditional)). \
               That init stores what it was given and what it found as defaults, which cannot be \
               told from the defaults of the model any more, so the powerflow would start from an \
               old result. Build the components again and initialize them with \
               initialize_from_pf! or with writeback=:snapshot. To keep a component, remove what \
               was written with delete_default! and switch it with \
               NetworkDynamics.set_writeback_style!(c, :snapshot), which drops its init values.")
    elseif !isempty(with_inits)
        error("$(length(with_inits)) components without writeback style carry init values: \
               $(_name_list(with_inits)). An init result is kept as a snapshot, so the powerflow \
               does not take init values. Remove them with strip_inits!(c), or declare the style \
               with NetworkDynamics.set_writeback_style!(c, :snapshot), which drops them.")
    end
    nothing
end
_name_list(names) = join(first(names, 10), ", ") * (length(names) > 10 ? ", ..." : "")

# The explicit powerflow model of a component, or the component itself
powerflow_model(cm::NetworkDynamics.ComponentModel) = has_pfmodel(cm) ? get_pfmodel(cm) : cm

"""
    pfShunt(; B, G=0, name=:Shunt)

Create a bus with pure static shunt admittance for power flow analysis.
"""
function pfShunt(; B, G=0, name=:Shunt, kwargs...)
    @named shunt = Library.StaticShunt(; B, G)
    mtkbus = MTKBus(shunt; name)
    compile_bus(mtkbus; kwargs...)
end
