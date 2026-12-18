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
    lower_specs(nw::Network, recipes; warn=true) -> Vector

The recipes of the vertices of `nw` with their specs lowered: a shared channel is a member
which knows the control it reads from (`PGroupMember`, `QGroupMember`) or it is not shared any
more, and every control sits on its bus and knows its members. Each recipe can then be built on
its own.

It errors if nothing fixes the angle, see [`declare_angle_reference!`](@ref). `warn=false`
silences all warnings.
"""
function lower_specs(nw::Network, recipes; warn=true, maxrounds=10)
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

    check_references(nw, recipes; warn)
    recipes
end

# The references are no group and need no pass, but the network should have the right number
# of them: one angle reference, and at most one voltage reference per bus.
function check_references(nw, recipes; warn)
    # never a valid powerflow model, so this warns even with warn=false
    for i in eachindex(recipes)
        base = something(recipes[i].base, nw.im.vertexm[i])
        sys = base isa VertexModel ? bus_system(base) : nothing
        if !isnothing(sys) && system_constructor(sys) === Library.SlackDifferential
            @warn "$(base.name) is a SlackDifferential, which is no valid powerflow model: its \
                   voltage is free in the powerflow. Give it a pfSlack as powerflow model."
        end
    end

    angles = references(fixes_angle, nw, recipes)
    if isempty(angles)
        error("Nothing fixes the angle in the powerflow: the network has no slack and no unit \
               declares δ. Add a pfSlack, or declare δ on one PV unit for a distributed slack. \
               A model of your own which fixes the angle has to be marked with \
               declare_angle_reference or declare_angle_reference!.")
    elseif warn && length(angles) > 1
        @warn "The network has $(length(angles)) angle references $(join(angles, ", ")), usually there is one."
    end

    voltages = references(fixes_voltage, nw, recipes)
    vbus = [_cluster_hub(nw.im, u) for u in voltages]
    for bus in unique(vbus)
        onbus = voltages[vbus .== bus]
        if length(onbus) > 1
            error("$(join(onbus, ", ")) all fix the voltage of the same bus $(VIndex(bus)).")
        end
    end
end

####
#### References
####

# Everything in the recipes which fixes the angle or voltage (`trait`): the units and controls
# it holds, and the vertices whose models do it by themselves.
function references(trait, nw, recipes)
    found = VIndex[]
    for (u, inj) in network_units(recipes)
        trait(inj) && push!(found, u)
    end
    for (i, recipe) in pairs(recipes), (name, ctrl) in recipe.controls
        trait(ctrl) && push!(found, VIndex(i, name))
    end
    for (i, recipe) in pairs(recipes)
        models_fix(trait, recipe, nw.im.vertexm[i]) && push!(found, VIndex(i))
    end
    found
end

# Whether the models of a recipe fix the angle or voltage of their bus. A spec is no model, it
# counts as a unit.
function models_fix(trait, recipe, vm)
    base = something(recipe.base, vm)
    if base isa PowerflowSpec
        false
    elseif isempty(recipe.replacements)
        trait(base)
    else
        # the vertex and its bus system as a whole, else the injectors which stay or come in
        marker = reference_marker(trait)
        sys = bus_system(base)
        replaced = first.(recipe.replacements)
        kept = [s for s in get_systems(sys) if getname(s) ∉ replaced]
        models = [inj for inj in last.(recipe.replacements) if inj isa System]
        marked(base, marker) || marked(sys, marker) || any(trait, [kept; models])
    end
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

    hasmodel = any(i -> models_fix(fixes_angle, recipes[i], nw.im.vertexm[i]), eachindex(recipes))
    hasref = any(fixes_angle, channels) || hasmodel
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
    # only SharedV and references participate in groups
    units = filter(unit -> unit.second.q isa SharedV || fixes_voltage(unit.second), allunits)
    held = [held_bus(nw, u, inj.q; warn) for (u, inj) in units]
    # the buses whose voltage a model holds by itself
    bymodel = Set(_cluster_hub(nw.im, i) for i in eachindex(recipes)
                  if models_fix(fixes_voltage, recipes[i], nw.im.vertexm[i]))
    for bus in unique(held)
        ingroup = findall(==(bus), held)
        recipes = voltage_group(nw, recipes, bus, units[ingroup]; held_by_model=bus in bymodel, warn)
    end
    recipes
end

# the hub whose voltage the SharedV or RefV of unit `u` holds
function held_bus(nw, u, ch; warn)
    own = _cluster_hub(nw.im, u)
    if fixes_voltage(ch) || (ch isa SharedV && ch.target == :self)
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

# The units which hold one bus. With a reference on the bus, a RefV or a model which holds the
# voltage by itself, the SharedV just inject their Q. Otherwise the SharedV become members of
# the group :vctrl on the bus, unless a single unit holds its own bus, which it does itself.
function voltage_group(nw, recipes, bus, units; held_by_model, warn)
    channels = [inj.q for (_, inj) in units]
    unitidx = first.(units)
    refch = findfirst(fixes_voltage, channels)
    hasref = !isnothing(refch) || held_by_model
    sharing = findall(ch -> ch isa SharedV, channels)
    # different voltages on one bus only change where the setpoint starts, a model which holds
    # the bus ignores them all
    if warn && !held_by_model && !allequal(ch.V for ch in channels)
        setpoints = [ch.V for ch in channels]
        held = isnothing(refch) ? channels[first(sharing)].V : channels[refch].V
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
