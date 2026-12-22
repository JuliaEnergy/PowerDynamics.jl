# The powerflow model of a vertex, built from its lowered recipe: the base, its injectors
# replaced, the controls added on top. A compiled base is only taken apart if one of these
# changes it, otherwise the powerflow model is a copy of it.
function build_pfmodel(recipe::PFRecipe; current_source, warn=true)
    # STAGE 1: The base model
    basemodel = recipe.base isa VertexModel ? recipe.base : recipe.vm

    # if nothing changes the base, the compiled model is copied (this avoids re-building)
    if !(recipe.base isa PowerflowSpec) && isempty(recipe.replacements) && isempty(recipe.controls)
        pfm = copy(basemodel)
        # without the init result, so the powerflow starts from the model as it was set up
        NetworkDynamics.delete_init_snapshot!(pfm)
        return pfm
    end

    # STAGE 2: Get the MTK representation of that bus
    if recipe.base isa PowerflowSpec
        basesys = unit_bus(recipe.base; current_source)
    else
        basesys = bus_system(basemodel)
        if isnothing(basesys)
            error("The powerflow model of $(recipe.vm.name) has to be rebuilt to replace injectors or to host a powerflow control, but it is not built from an MTKBus.")
        end
    end

    # STAGE 3: Replace injectors by name (either by resolved spec or provided MTK-System)
    sys = basesys
    for (name, inj) in recipe.replacements
        injector = inj isa System ? inj : unit_injector(inj; name, current_source)
        sys = replace_injector(sys, injector; warn)
    end

    # STAGE 4: add controls on top of fixed MTK system
    sys = add_controls(sys, recipe.controls)
    
    # STAGE 5: compile bus
    inputs = external_inputs(recipe)
    extin = isempty(inputs) ? nothing : inputs
    pfm = compile_bus(sys; name=recipe.vm.name, current_source, extin)

    # STAGE 6: carry over what still applies from the base model
    if recipe.base isa PowerflowSpec
        # full replacement, only bases carry over
        carry_over_shared_symmetadata!(pfm, basemodel; shared=[:busbar, :systembase])
    else
        replaced = first.(recipe.replacements)
        carry_over_symmetadata!(pfm, basemodel; replaced)
        carry_over_formulas!(pfm, basemodel; replaced)
        isempty(replaced) && carry_over_marks!(pfm, basemodel)
        warn && warn_handmade_pfcallbacks(basemodel)
    end
    pfm
end

# The bus with the injector of the same name replaced by `injector`. That only works for an
# injector which is wired to the rest of the bus through its terminal alone.
function replace_injector(bus, injector; warn=true)
    name = getname(injector)
    if !(name in injector_names(bus))
        error("The bus $(getname(bus)) has no injector $name to put a powerflow spec on, it has $(join(injector_names(bus), ", ")).")
    end
    busbar = getproperty(bus, :busbar; namespace=false)
    old_injector = only(s for s in get_systems(bus) if getname(s) == name)
    old_terminal = get_injector_terminal(old_injector)
    busbar_connection = Set([:busbar₊terminal, Symbol(name, :₊, old_terminal)])
    eqs = Equation[]
    for eq in ModelingToolkitBase.get_eqs(bus)
        names = _referenced_names(eq)
        if Set(names) == busbar_connection
            # the connection of the replaced injector, the new one is connected below
        elseif any(s -> startswith(string(s), string(name, :₊)), names)
            # eqs is not a pure connection but refs something in the replaced injector
            error("The injector $name of the bus $(getname(bus)) cannot be replaced by a powerflow spec, it is wired to the rest of the bus besides its terminal: $eq")
        else
            # unrelated eqs, keep
            push!(eqs, eq)
        end
    end
    if warn && haskey(ModelingToolkitBase.get_metadata(bus), ComponentPostprocessing)
        @warn "The bus $(getname(bus)) has a ComponentPostprocessing of its own, which is lost when its injector $name is replaced by a powerflow spec."
    end
    push!(eqs, connect(busbar.terminal, injector_terminal(injector)))
    systems = [getname(s) == name ? injector : s for s in get_systems(bus)]
    composite_system(eqs, systems, getname(bus))
end
# what is referenced: connection names of connected systems. otherwise all vars
function _referenced_names(eq)
    rhs = unwrap_const(eq.rhs)
    rhs isa Connection ? getname.(get_systems(rhs)) : getname.(get_variables(eq))
end

# A rebuilt model keeps everything of its base except the replaced subsystems
function carry_over_symmetadata!(pfm, base; replaced=Symbol[])
    known = Set([sym(pfm); psym(pfm); obssym(pfm); insym(pfm); outsym(pfm)])
    for (s, entries) in symmetadata(base)
        _below_subsystem(s, replaced) && continue
        s in known || error("The symbol $s of $(base.name) does not exist in its rebuilt powerflow model.")
        for (key, value) in entries
            set_metadata!(pfm, s, key, value)
        end
    end
    pfm
end

# The reference marks of the bus as a whole, which still hold if no injector is replaced
function carry_over_marks!(pfm, base)
    for marker in (AngleReference, VoltageReference)
        marked_as_whole(base, marker) && set_metadata!(pfm, vertex_marker_key(marker), true)
    end
    pfm
end

# A model which replaces the base only shares a few subsystems with it
function carry_over_shared_symmetadata!(pfm, base; shared)
    known = Set([sym(pfm); psym(pfm); obssym(pfm); insym(pfm); outsym(pfm)])
    for (s, entries) in symmetadata(base)
        (_below_subsystem(s, shared) && s in known) || continue
        for (key, value) in entries
            set_metadata!(pfm, s, key, value)
        end
    end
    pfm
end

# The init and guess formulas which the base has beyond what its system generates: added by
# hand, or generated by a replaced injector. The rebuilt model has everything generated, so they
# are the difference of the two. They are carried if they still apply: all their symbols exist
# in the new model and none is below a replaced subsystem.
function carry_over_formulas!(pfm, base; replaced)
    known = Set([sym(pfm); psym(pfm); obssym(pfm); insym(pfm); outsym(pfm)])
    applies(f) = all(s -> s in known && !_below_subsystem(s, replaced), [f.outsym; f.sym])
    if has_initformula(base)
        generated = has_initformula(pfm) ? get_initformulas(pfm) : InitFormula[]
        additional = setdiff(get_initformulas(base), generated)
        for f in additional
            applies(f) && add_initformula!(pfm, f)
        end
    end
    if has_guessformula(base)
        generated = has_guessformula(pfm) ? get_guessformulas(pfm) : GuessFormula[]
        additional = setdiff(get_guessformulas(base), generated)
        for f in additional
            applies(f) && add_guessformula!(pfm, f)
        end
    end
    pfm
end

# pf callbacks don't carry over, they MUSST be rebuild based on postprocessing
# we check on handmand callbacks by checking if the model has more then it would have from just
# reaplying the postprocessing
function warn_handmade_pfcallbacks(base)
    # run the postprocessing of the system once more, on a copy without callbacks
    fresh = copy(base)
    has_pfcallback(fresh) && delete_pfcallbacks!(fresh)
    NetworkDynamics.apply_component_postprocessing!(fresh)
    generated = has_pfcallback(fresh) ? length(get_pfcallbacks(fresh)) : 0
    handmade = (has_pfcallback(base) ? length(get_pfcallbacks(base)) : 0) - generated
    if handmade > 0
        @warn "The powerflow model of $(base.name) is rebuilt, which keeps only the pf callbacks \
               generated by a ComponentPostprocessing of its system. $handmade pf callbacks added \
               after compile are lost, add them to the powerflow network instead."
    end
end

_below_subsystem(s, subsystems) = any(ns -> startswith(string(s), string(ns, :₊)), subsystems)

# the bus system with the control models as further subsystems, each tied to the busbar
function add_controls(bus, controls)
    isempty(controls) && return bus
    busbar = getproperty(bus, :busbar; namespace=false)
    models = System[]
    ties = Equation[]
    for (name, ctrl) in controls
        taken = getname.([get_systems(bus); models])
        if name in taken
            error("The bus $(getname(bus)) has to host the powerflow control $name, but it already has a subsystem of that name.")
        end
        model = spec_model(ctrl; name)
        push!(models, model)
        append!(ties, control_ties(ctrl, model, busbar))
    end
    host = System(ties, t; systems=models, name=getname(bus))
    extend(host, bus)
end

# The bus of a unit which replaces the whole vertex. The unit has no namespace of its own.
# Without an Sn of its own (`nothing`) the unit follows the system base.
function unit_bus(inj::PowerflowSpec; current_source)
    current_form = current_source || explicit_power(inj)
    base = UnitBusBase(; name=:bus, current_form, inj.Sn)
    stack_channels(base, inj)
end

# the injector of a unit which replaces the terminal `name` of a bus
function unit_injector(inj::PowerflowSpec; name, current_source)
    current_form = current_source || explicit_power(inj)
    base = UnitInjectorBase(; name, current_form, inj.Sn)
    stack_channels(base, inj)
end

# A unit whose channels give both P and Q explicitly. Its current then follows from the
# injection, otherwise the current is what the rest of the bus leaves over.
explicit_power(inj::PowerflowSpec) = explicit_power(inj.p) && explicit_power(inj.q)

# The base model and the two channel models share the variables `Pinj`, `Qinj`, `umag`, `u_r`
# and `u_i` by name, so `extend` stacks them into one system with the name of the base.
function stack_channels(base, inj::PowerflowSpec)
    pmodel = spec_model(inj.p; name=:p)
    qmodel = spec_model(inj.q; name=:q)

    # apart from the shared variables, a name used by both channels would merge silently
    shared = [:Pinj, :Qinj, :umag, :u_r, :u_i]
    pnames = getname.([ModelingToolkitBase.get_ps(pmodel); ModelingToolkitBase.get_unknowns(pmodel)])
    qnames = getname.([ModelingToolkitBase.get_ps(qmodel); ModelingToolkitBase.get_unknowns(qmodel)])
    clash = setdiff(intersect(pnames, qnames), shared)
    if !isempty(clash)
        error("The channels $(nameof(typeof(inj.p))) and $(nameof(typeof(inj.q))) both use the names $clash.")
    end

    # the channels go in as base, so the metadata they put on a shared variable wins
    channels = extend(qmodel, pmodel)
    extend(base, channels; name=getname(base))
end

# The external inputs of the units of a vertex. A channel which reads something from another
# vertex names it with a method of its own; the namespace of the unit is added here.
function external_inputs(recipe::PFRecipe)
    inputs = Pair{Symbol,VIndex}[external_inputs(recipe.base)...]
    for (key, inj) in recipe.replacements
        namespaced = [with_namespace(key, s) => src for (s, src) in external_inputs(inj)]
        append!(inputs, namespaced)
    end
    inputs
end
external_inputs(inj::PowerflowSpec) = [external_inputs(inj.p); external_inputs(inj.q)]
# plain fallback, to be extended by channels
external_inputs(_) = Pair{Symbol,VIndex}[]

# A bus with the injection `Pinj + jQinj` (pu of Sn) as its only injection. It offers the bus
# voltage as `umag`, `u_r` and `u_i` to the channels. The busbar has no terminal here: its current is
# the injection directly.
@cached_component function UnitBusBase(; name, current_form)
    busbar = BusBase(; name=:busbar)
    systembase = SystemBase(; name=:systembase)
    params = @parameters begin
        Sbase, [bound_to = :systembase₊Sbase, description="System power base [MVA]"]
        Sn, [initf_weak = Sbase, description="Power base of the injector [MVA]"]
    end
    vars = @variables begin
        Pinj(t), [guess=0, description="Active power injection [pu on Sn]"]
        Qinj(t), [guess=0, description="Reactive power injection [pu on Sn]"]
        umag(t), [description="Voltage magnitude at the bus [pu]"]
        u_r(t), [description="Voltage at the bus, real part [pu]"]
        u_i(t), [description="Voltage at the bus, imaginary part [pu]"]
    end
    (i_r, i_i) = (busbar.i_r, busbar.i_i)
    u2 = u_r^2 + u_i^2
    # the busbar current flows from the network into the bus, against the injection
    if current_form
        (p, q) = (Pinj*Sn/Sbase, Qinj*Sn/Sbase)
        injection = [i_r ~ -(p*u_r + q*u_i)/u2,
                     i_i ~ -(p*u_i - q*u_r)/u2]
    else
        injection = [Pinj ~ -(u_r*i_r + u_i*i_i)*Sbase/Sn,
                     Qinj ~ -(u_i*i_r - u_r*i_i)*Sbase/Sn]
    end
    eqs = [u_r ~ busbar.u_r; u_i ~ busbar.u_i; umag ~ sqrt(u2); injection]
    System(eqs, t, vars, params; name, systems=[busbar, systembase])
end

# The same as an injector: the injection `Pinj + jQinj` (pu of Sn) goes through a terminal.
@cached_component function UnitInjectorBase(; name, current_form)
    terminal = Terminal(; name=:terminal)
    params = @parameters begin
        Sbase, [bound_to = :systembase₊Sbase, description="System power base [MVA]"]
        Sn, [initf_weak = Sbase, description="Power base of the injector [MVA]"]
    end
    vars = @variables begin
        Pinj(t), [guess=0, description="Active power injection [pu on Sn]"]
        Qinj(t), [guess=0, description="Reactive power injection [pu on Sn]"]
        umag(t), [description="Voltage magnitude at the terminal [pu]"]
        u_r(t), [description="Voltage at the terminal, real part [pu]"]
        u_i(t), [description="Voltage at the terminal, imaginary part [pu]"]
    end
    (i_r, i_i) = (terminal.i_r, terminal.i_i)
    u2 = u_r^2 + u_i^2
    if current_form
        (p, q) = (Pinj*Sn/Sbase, Qinj*Sn/Sbase)
        injection = [i_r ~ (p*u_r + q*u_i)/u2,
                     i_i ~ (p*u_i - q*u_r)/u2]
    else
        injection = [Pinj ~ (u_r*i_r + u_i*i_i)*Sbase/Sn,
                     Qinj ~ (u_i*i_r - u_r*i_i)*Sbase/Sn]
    end
    eqs = [u_r ~ terminal.u_r; u_i ~ terminal.u_i; umag ~ sqrt(u2); injection]
    System(eqs, t, vars, params; name, systems=[terminal])
end
