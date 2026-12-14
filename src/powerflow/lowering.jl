#=
Building the powerflow network goes in three steps. What a vertex declares as its powerflow
model becomes a `PFRecipe`, which says how to get that model from the dynamic one and may still
hold specs. Lowering then looks at all recipes together and makes the groups explicit. Last,
each recipe is followed on its own to build the powerflow model (`build_pfmodel`).

A channel which needs knowledge beyond its own unit asks for a pass by dispatch
(`lowering_pass`). A pass is a function `(nw, recipes; warn) -> recipes` which rewrites the whole
vector of recipes: it turns the channels it is responsible for into members of a group, and
puts the control of the group onto the bus whose quantity it holds. There are two passes so far:

    slack_groups     Sharedδ, the distributed slack of the network
    voltage_groups   SharedV, the voltage groups, one per bus they hold

A new kind of channel with its own membership rules brings its own pass. Lowering goes in rounds
until no channel asks for a pass any more, so a pass may produce channels which need another
pass, but never channels which ask for a pass again.
=#

# The :pfmodel metadata of every vertex as its PFRecipe, the only place it is read
function extract_recipes(nw)
    map(nw.im.vertexm) do vm
        declared = has_pfmodel(vm) ? get_pfmodel(vm) : nothing
        if declared isa Union{Nothing,VertexModel,PowerflowSpec}
            PFRecipe(declared, Replacements(), [])
        elseif declared isa Replacements
            PFRecipe(nothing, declared, [])
        else
            error("The powerflow model of $(vm.name) is a $(typeof(declared)), which the lowering of powerflow specs cannot handle.")
        end
    end
end

"""
    lower_specs(nw::Network, recipes; external_angle_ref=false, warn=true) -> Vector

The recipes of the vertices of `nw` with their specs lowered: a shared channel is a member
which knows the control it reads from (`PGroupMember`, `QGroupMember`) or it is not shared any
more, and every control sits on its bus and knows its members. Each recipe can then be built on
its own.

If no spec fixes the angle, neither a `Refδ` nor a unit with `δ`, it warns, unless
`external_angle_ref` says that a model of your own does. `warn=false` silences all warnings.
"""
function lower_specs(nw::Network, recipes; external_angle_ref=false, warn=true, maxrounds=10)
    for round in 1:maxrounds+1
        passes = collect_lowering_passes(recipes)
        if isempty(passes)
            break
        elseif round > maxrounds
            error("Lowering the powerflow specs still asks for the passes $passes after $maxrounds rounds.")
        end
        for pass in passes
            recipes = pass(nw, recipes; warn)
        end
    end

    check_references(nw, recipes; external_angle_ref, warn)
    recipes
end

# The references are no group and need no pass, but the network should have the right number
# of them: one angle reference, and at most one voltage reference per bus.
function check_references(nw, recipes; external_angle_ref, warn)
    units = network_units(recipes)
    unitidx = first.(units)

    refs = unitidx[findall(((_, inj),) -> inj.p isa Refδ, units)]
    explicit = explicit_slacks(nw, recipes)
    angles = [refs; explicit]
    slacks = [ctrl for recipe in recipes for (_, ctrl) in recipe.controls if ctrl isa δControl]
    if warn && length(angles) > 1
        @warn "The network has $(length(angles)) angle references $(join(angles, ", ")), usually there is one."
    elseif warn && isempty(angles) && isempty(slacks) && !external_angle_ref
        @warn "No unit fixes the angle: the network has no pfSlack and no unit declares δ. Declare δ on one PV unit for a distributed slack, add a pfSlack, or pass external_angle_ref=true if a model of your own fixes the angle."
    end

    voltages = findall(((_, inj),) -> inj.q isa RefV, units)
    vbus = [_cluster_hub(nw.im, first(units[k])) for k in voltages]
    for bus in unique(vbus)
        onbus = voltages[vbus .== bus]
        if length(onbus) > 1
            error("Units $(join(unitidx[onbus], ", ")) all fix the voltage of the same bus.")
        end
    end

    # never a valid powerflow model, so this warns even with warn=false
    for i in eachindex(recipes)
        base = something(recipes[i].base, nw.im.vertexm[i])
        sys = base isa VertexModel ? bus_system(base) : nothing
        if !isnothing(sys) && system_constructor(sys) === Library.SlackDifferential
            @warn "$(base.name) is a SlackDifferential, which is no valid powerflow model: its \
                   voltage is free in the powerflow. Give it a pfSlack as powerflow model."
        end
    end
end

# The vertices whose powerflow model fixes the angle (`AngleReference` metadata), or has such a
# model among its injector replacements
function explicit_slacks(nw, recipes)
    found = VIndex[]
    for (i, recipe) in pairs(recipes)
        base = isnothing(recipe.base) ? nw.im.vertexm[i] : recipe.base
        if isempty(recipe.replacements)
            fixes = fixes_angle(base)
        else # some injector are replaced
            # check each injector, either the replaced or non-replaced
            replaced_names = first.(recipe.replacements)
            kept = [sys for sys in get_systems(bus_system(base)) if getname(sys) ∉ replaced_names]
            replacements = last.(recipe.replacements)
            fixes = any(fixes_angle, vcat(kept, replacements))
        end
        fixes && push!(found, VIndex(i))
    end
    found
end
# whether the model or one of its subsystems carries the AngleReference metadata
fixes_angle(_) = false
fixes_angle(vm::VertexModel) = has_metadata(vm, :odesystem) && fixes_angle(get_metadata(vm, :odesystem))
function fixes_angle(sys::System)
    ModelingToolkitBase.getmetadata(sys, AngleReference, false) || any(fixes_angle, get_systems(sys))
end

# the pass a channel or control needs before it can be compiled, nothing if it compiles as it is
lowering_pass(_) = nothing

# the passes the recipes ask for, each once
function collect_lowering_passes(recipes)
    requests = Any[]
    for (_, inj) in network_units(recipes)
        push!(requests, lowering_pass(inj.p), lowering_pass(inj.q))
    end
    for recipe in recipes, (_, ctrl) in recipe.controls
        push!(requests, lowering_pass(ctrl))
    end
    unique(filter(!isnothing, requests))
end

####
#### The distributed slack
####

# All Sharedδ of the network become members of the group :δctrl if a unit declares δ and no
# Refδ takes the active power, otherwise they just inject their P. The control sits on the bus
# of the unit which declares δ. Several units of that bus may declare the same δ.
function slack_groups(nw, recipes; warn)
    units = network_units(recipes)
    channels = [inj.p for (_, inj) in units]
    unitidx = first.(units)
    unitbus = [_cluster_hub(nw.im, u) for (u, _) in units]

    hasref = any(ch -> ch isa Refδ, channels) || !isempty(explicit_slacks(nw, recipes))
    declared = findall(ch -> ch isa Sharedδ && !isnothing(ch.δ), channels)
    grouped = if hasref
        if warn && !isempty(declared)
            @warn "The network has a slack, so nothing shares the active power: δ of $(join(unitidx[declared], ", ")) is dropped."
        end
        false
    elseif isempty(declared)
        false
    elseif !allequal(unitbus[declared])
        error("Units $(join(unitidx[declared], ", ")) declare δ on different buses, but only one bus can fix the angle.")
    elseif !allequal(channels[k].δ for k in declared)
        if warn
            angles = [channels[k].δ for k in declared]
            @warn "Units $(join(unitidx[declared], ", ")) sit on the same bus but declare different angles $angles. The angle starts at $(first(angles)), δctrl₊δ in the powerflow state sets it."
        end
        true
    else
        true
    end

    # the control would have to reach its members in every island
    if grouped && length(connected_components(nw.im.g)) > 1
        error("The network has several islands, which the distributed slack does not handle yet.")
    end

    bus = grouped ? unitbus[first(declared)] : nothing
    lowered = Pair{VIndex,PowerflowSpec}[]
    for (u, inj) in units
        ch = inj.p
        ch isa Sharedδ || continue
        p = if grouped
            PGroupMember(ch.P, ch.Pshare, ch.Plim, VIndex(bus, :δctrl₊ΔP))
        else
            HoldP(; ch.P)
        end
        push!(lowered, u => PowerflowSpec(p, inj.q, inj.Sn))
    end
    recipes = with_units(recipes, lowered)

    if grouped
        control = δControl(channels[first(declared)].δ, first.(lowered))
        recipes[bus] = with_control(recipes[bus], :δctrl => control)
    end
    recipes
end

####
#### The voltage groups
####

# A group is keyed by the bus it holds: a SharedV by the hub of its target, a RefV by its own hub.
function voltage_groups(nw, recipes; warn)
    allunits = network_units(recipes)
    # only SharedV and RefV participate in groups
    units = filter(unit -> unit.second.q isa Union{SharedV,RefV}, allunits)
    held = [held_bus(nw, u, inj.q; warn) for (u, inj) in units]
    for bus in unique(held)
        ingroup = findall(==(bus), held)
        recipes = voltage_group(nw, recipes, bus, units[ingroup]; warn)
    end
    recipes
end

# the hub whose voltage the SharedV or RefV of unit `u` holds
function held_bus(nw, u, ch; warn)
    own = _cluster_hub(nw.im, u)
    if ch isa RefV || (ch isa SharedV && ch.target == :self)
        own
    elseif ch.target == :hvside
        # the one bus next to its own, outside its cluster
        neighbors = unique(_cluster_hub(nw.im, n) for n in all_neighbors(nw.im.g, own))
        filter!(!=(own), neighbors)
        if length(neighbors) != 1
            error("Unit $u holds the voltage on its high voltage side, but its bus $own has $(length(neighbors)) neighboring buses instead of one.")
        end
        hv = only(neighbors)
        # Vbase is a parameter, so a high voltage side which is not on a higher voltage only warns
        vms = nw.im.vertexm
        if warn && all(vm -> has_default(vm, :busbar₊Vbase), (vms[own], vms[hv]))
            Vown = get_default(vms[own], :busbar₊Vbase)
            Vhv = get_default(vms[hv], :busbar₊Vbase)
            if Vhv <= Vown
                hint = if Vhv == Vown == get_Vbase()
                    " Hint: both equal the global default base voltage. Bus specific base voltages are \
                     set with compile_bus(...; Vbase)."
                else
                    ""
                end
                who = if u == VIndex(own)
                    "Bus $u"
                elseif isnothing(u.subidx)
                    "Device $u at $(VIndex(own))"
                else
                    "Device $(u.subidx) at $(VIndex(own))"
                end
                @warn "$who (base voltage $Vown kV) declares its voltage control goal as :hvside, \
                       however its upstream bus $(VIndex(hv)) does not have a higher base voltage ($Vhv kV)!\
                       $hint You can silence this warning by passing warn=false."
            end
        end
        hv
    else
        # TODO: once lowering checks islands structurally, error if the target is in another island
        _cluster_hub(nw.im, ch.target)
    end
end

# The units which hold one bus. With a RefV on the bus the SharedV just inject their Q. Otherwise
# the SharedV become members of the group :vctrl on the bus, unless a single unit holds its own
# bus, which it does itself.
function voltage_group(nw, recipes, bus, units; warn)
    channels = [inj.q for (_, inj) in units]
    unitidx = first.(units)
    hasref = any(ch -> ch isa RefV, channels)
    sharing = findall(ch -> ch isa SharedV, channels)
    # different voltages on one bus only change where the setpoint starts
    if warn && !allequal(ch.V for ch in channels)
        setpoints = [ch.V for ch in channels]
        held = hasref ? channels[findfirst(ch -> ch isa RefV, channels)].V : channels[first(sharing)].V
        @warn "Units $(join(unitidx, ", ")) hold the same bus but declare different voltages $setpoints. \
               The bus is held at $held, the setpoint in the powerflow state changes it."
    end
    # a single unit on the bus it holds does it alone, without a control
    standalone = length(sharing) == 1 && _cluster_hub(nw.im, unitidx[only(sharing)]) == bus

    lowered = Pair{VIndex,PowerflowSpec}[]
    for (u, inj) in units
        ch = inj.q
        ch isa SharedV || continue
        q = if hasref
            HoldQ(; ch.Q)
        elseif standalone
            HoldV(ch.V, ch.Qlim)
        else
            QGroupMember(ch.Q, ch.Qshare, ch.Qlim, VIndex(bus, :vctrl₊ΔQ))
        end
        push!(lowered, u => PowerflowSpec(inj.p, q, inj.Sn))
    end
    recipes = with_units(recipes, lowered)

    if !hasref && !standalone
        control = VControl(channels[first(sharing)].V, first.(lowered))
        recipes[bus] = with_control(recipes[bus], :vctrl => control)
    end
    recipes
end

####
#### Helpers of the passes
####

# Every unit of the network with its injector. A unit which replaces the whole vertex is
# `VIndex(vertex)`, one which replaces a terminal is `VIndex(vertex, terminal)`.
function network_units(recipes)
    units = Pair{VIndex,PowerflowSpec}[]
    for (i, recipe) in pairs(recipes)
        recipe.base isa PowerflowSpec && push!(units, VIndex(i) => recipe.base)
        # a model is no unit, it takes part in no group
        for (key, inj) in recipe.replacements
            inj isa PowerflowSpec && push!(units, VIndex(i, key) => inj)
        end
    end
    units
end

# a copy of the recipes with the injectors of `units` replaced, the reverse of `network_units`
function with_units(recipes, units)
    recipes = copy(recipes)
    for (u, inj) in units
        recipe = recipes[u.compidx]
        if isnothing(u.subidx)
            recipes[u.compidx] = PFRecipe(inj, recipe.replacements, recipe.controls)
        else
            replacements = Replacements([key == u.subidx ? key => inj : key => old for (key, old) in recipe.replacements])
            recipes[u.compidx] = PFRecipe(recipe.base, replacements, recipe.controls)
        end
    end
    recipes
end

function with_control(recipe::PFRecipe, (name, ctrl))
    if name in first.(recipe.controls)
        error("Two powerflow controls named $name would sit on the same bus.")
    end
    PFRecipe(recipe.base, recipe.replacements, [recipe.controls; name => ctrl])
end
