initialize_from_pf_docstring = raw"""
    initialize_from_pf[!](
        nw::Network;
        verbose = true,
        subverbose = false,
        pfnw = powerflow_model(nw),
        pfs0 = powerflow_start(pfnw),
        pfs = solve_powerflow(nw; pfnw, pfs0, verbose),
        sparsepf = nv(nw) > 50,
        carryover = true,
        check = :error,
        default_overrides = Dict(),
        guess_overrides = Dict(),
        kwargs...
    )

Initialize a dynamic network model from a power flow solution.

This function performs a two-step initialization process:
1. Solve the power flow equations for the network
2. Use the power flow solution to initialize the dynamic model

Per default, the powerflow solution is computed as

```julia
pfnw = powerflow_model(nw)                     # get powerflow network model
pfs0 = powerflow_start(pfnw)                   # start values of the powerflow
pfs = solve_powerflow(nw; pfnw, pfs0, verbose) # solve powerflow
```

You can override any of these steps by providing `pfnw`, `pfs0`, or `pfs` directly as a keyword argument.

There are two versions of this function: a mutating one (!-at the end of name) and a non-mutating version.
The mutating version uses `initialize_componentwise!` internally, the non-mutating one `initialize_componentwise`.
When the mutating version is used, `NWState(nw)` after initialization will return the same initialized
state again, as it is stored in the metadata.

## What the powerflow passes to the dynamic init

1. The electrical interface: voltage and current at every bus and line end. They are passed as
   defaults and enforced during the init. This is what the powerflow is for.
2. Shared parameters which have a default in the dynamic model. The powerflow value is passed as
   default.
3. Shared states and parameters without a default in the dynamic model. The powerflow value is
   passed as guess.

The last two only with `carryover=true`. What is shared depends on how the powerflow model of a
component relates to its dynamic model, because values can only travel between identical models.
There are three cases:

- **The same model.** Typically the component has no powerflow model of its own, like a pi line
  which stays a pi line. All its states and parameters are shared.
- **Replaced as a whole.** The powerflow model is something else, like a `pfPV` for the whole bus.
  Nothing besides the electrical interface is shared.
- **Replaced injector by injector.** A bus which has the same injectors on both sides, by name and
  at least one. Each injector is then treated like a component of its own: voltage and current at
  its terminal are passed like the interface in 1., and if it is the same model on both sides its
  states and parameters are shared. A bus with a generator and a shunt may become a PV injector
  and the same shunt in the powerflow. Then the generator gets its terminal current, and the
  sections which the powerflow switched on the shunt arrive in the dynamic simulation.

The per-unit bases (`Vbase`, `Sbase`, `ωbase`, `ωframe`) are never passed. Both models bring their
own, and they have to agree with each other.

## Keywords
- `default_overrides`, `guess_overrides`: added *in addition* to what the powerflow passes, a
  value given here wins
- `verbose`: print information about the power flow solution
- `subverbose`: print detailed information during component initialization. Can be a vector
  `[VIndex(1), EIndex(3), ...]` for selective output
- `pfnw`, `pfs0`, `pfs`: override the steps of the powerflow, see above
- `sparsepf`: use a sparse solver for the power flow (default: for more than 50 buses)
- `carryover`: pass shared states and parameters too, see above
- `check`: how a mismatch of the per-unit bases is reported, within each model
  ([`check_base_consistency`](@ref)) and between the two. Either `:error`, `:warn` or `:none`.
- Additional keyword arguments are passed to `initialize_componentwise[!]`

See also: [`solve_powerflow`](@ref), [`initialize_componentwise`](@extref NetworkDynamics.initialize_componentwise)
"""
@doc initialize_from_pf_docstring
initialize_from_pf(nw; kw...) = _init_from_pf(initialize_componentwise, nw; kw...)
@doc initialize_from_pf_docstring
initialize_from_pf!(nw; kw...) = _init_from_pf(initialize_componentwise!, nw; kw...)
function _init_from_pf(
    initf, nw;
    verbose = true,
    subverbose = false,
    pfnw = nothing,
    pfs0 = nothing,
    pfs = nothing,
    sparsepf = nv(nw) > 50,
    carryover = true,
    check = :error,
    default_overrides = Dict(),
    guess_overrides = Dict(),
    kwargs...
)
    if isnothing(pfs)
        pfnw = isnothing(pfnw) ? powerflow_model(nw) : pfnw
        pfs0 = isnothing(pfs0) ? powerflow_start(pfnw) : pfs0
        pfs = solve_powerflow(nw; pfnw, pfs0, verbose, sparse=sparsepf, check)
    else
        check_base_consistency(pfs; check)
    end

    pfinitconstraints = specialize_pfinitconstraints(nw, pfs)
    pfinitformulas = specialize_pfinitformulas(nw, pfs)

    if haskey(kwargs, :additional_initconstraint)
        throw(ArgumentError("Cannot pass `additional_initconstraint` keyword down to \
            `initialize_componentwise[!]`! It is used internally to pass powerflow initconstraints. \
            If you need this functionality, please use `initialize_componentwise[!]` directly!"))
    end
    if haskey(kwargs, :additional_initformula)
        throw(ArgumentError("Cannot pass `additional_initformula` keyword down to \
            `initialize_componentwise[!]`! It is used internally to pass powerflow initformula. \
            If you need this functionality, please use `initialize_componentwise[!]` directly!"))
    end

    # what the powerflow passes sits on canonical symbols, so the user's values are moved there too
    user_defaults = canonicalize_overrides(nw, default_overrides; what=:default)
    user_guesses = canonicalize_overrides(nw, guess_overrides; what=:guess, on_conflict=:keepfirst)

    check_pf_bases(nw, pfs, user_defaults; check)

    carried = extract_pf_carryover(nw, pfs; carryover)
    if verbose
        n(kind) = count(==(kind), carried.replacements)
        println("Powerflow models: $(n(:none)) components are the same model, $(n(:whole)) are \
                 replaced as a whole, $(n(:injectors)) buses injector by injector.")
        if !isempty(carried.nearmisses)
            shown = join(first(carried.nearmisses, 5), ", ")
            more = length(carried.nearmisses) > 5 ? ", ..." : ""
            println("  $(length(carried.nearmisses)) of the buses replaced as a whole share some \
                     but not all injector names with their powerflow model: $shown$more")
        end
    end

    # a user value on an alias replaces ours
    default_overrides = merge(carried.defaults, user_defaults)
    guess_overrides = merge(carried.guesses, user_guesses)

    s0 = initf(
        nw;
        default_overrides,
        guess_overrides,
        additional_initconstraint = pfinitconstraints,
        additional_initformula = pfinitformulas,
        constrain_obs_defaults = true,
        verbose, subverbose, kwargs...
    )

    check_base_consistency(s0; check)

    s0
end

# The overrides `d` with every alias moved onto its canonical symbol, component by component as
# ND does it in the init.
function canonicalize_overrides(nw, d; what, on_conflict=:error)
    bycomp = Dict{Any,Dict{Symbol,Any}}()
    for (idx, val) in d
        comp = idx isa VIndex ? VIndex(idx.compidx) : EIndex(idx.compidx)
        get!(Dict{Symbol,Any}, bycomp, comp)[idx.subidx] = val
    end
    canonical = Dict{Any,Any}()
    for (comp, vals) in bycomp
        am = NetworkDynamics.get_aliasmap(NetworkDynamics.getcomp(nw, comp))
        for (s, val) in NetworkDynamics.canonicalize_valuedict(am, vals; what, on_conflict)
            idx = comp isa VIndex ? VIndex(comp.compidx, s) : EIndex(comp.compidx, s)
            canonical[idx] = val
        end
    end
    canonical
end

# Both models bring their own bases, so they have to agree: what the powerflow ran with against
# what the dynamic init will use, a user override or else the default. A base which only follows
# its bus has no value of its own here and is covered by the check of its bus.
function check_pf_bases(nw, pfs, user_defaults; check)
    check === :none && return nothing
    if check !== :error && check !== :warn
        throw(ArgumentError("check must be one of :error, :warn or :none, got $(repr(check))."))
    end
    pfnw = extract_nw(pfs)
    comps = Any[(VIndex(i), nw.im.vertexm[i], pfnw.im.vertexm[i]) for i in 1:nv(nw)]
    append!(comps, [(EIndex(i), nw.im.edgem[i], pfnw.im.edgem[i]) for i in 1:ne(nw)])

    idxs = []
    dynvals = []
    for (comp, cm, pfm) in comps
        bases = pubase_parameters(cm) ∩ pubase_parameters(pfm)
        for s in bases
            idx = comp isa VIndex ? VIndex(comp.compidx, s) : EIndex(comp.compidx, s)
            if haskey(user_defaults, idx)
                dynval = user_defaults[idx]
            elseif has_default(cm, s)
                dynval = get_default(cm, s)
            else
                dynval = nothing
            end
            isnothing(dynval) && continue
            push!(idxs, idx)
            push!(dynvals, dynval)
        end
    end
    isempty(idxs) && return nothing

    pfvals = pfs[idxs]
    msgs = String[]
    for (idx, dynval, pfval) in zip(idxs, dynvals, pfvals)
        isapprox(dynval, pfval; nans=true) && continue
        name = NetworkDynamics.getcomp(nw, idx).name
        source = haskey(user_defaults, idx) ? "the default_overrides" : "the dynamic model"
        push!(msgs, "  $idx of $name: $pfval in the powerflow, $dynval in $source")
    end
    isempty(msgs) && return nothing

    shown = length(msgs) > 10 ? [first(msgs, 10); "  and $(length(msgs) - 10) more"] : msgs
    str = "The per-unit bases of the powerflow differ from those of the dynamic model:\n" *
          join(shown, "\n") * "\n" *
          "Bases are not passed between the two models. Set them on the powerflow model, for \
           example with compile_bus(...; Vbase), or rebuild the powerflow network after changing \
           the bases on the components of the dynamic model. Pass check=:warn or check=:none \
           to bypass this check."
    check === :error ? error(str) : @warn str
    nothing
end

# What the solved powerflow `pfs` passes to the dynamic init of `nw`, as described in the docstring
# of `initialize_from_pf`. Both dicts are keyed by the indices of `nw`, on canonical symbols.
function extract_pf_carryover(nw::Network, pfs; carryover=true)
    pfnw = extract_nw(pfs)
    voverlays = [component_overlay(VIndex(i), nw.im.vertexm[i], pfnw.im.vertexm[i]) for i in 1:nv(nw)]
    eoverlays = [component_overlay(EIndex(i), nw.im.edgem[i], pfnw.im.edgem[i]) for i in 1:ne(nw)]
    overlays = [voverlays; eoverlays]
    shared = reduce(vcat, [o.shared for o in overlays]; init=[])
    pins = reduce(vcat, [o.pins for o in overlays]; init=Pair[])

    pinvals = pfs[last.(pins)]
    defaults = Dict{Any,Any}()
    for ((dyn, _), val) in zip(pins, pinvals)
        isnan(val) || (defaults[dyn] = val)
    end

    # A default of the dynamic model is an input of its init: a parameter takes the value the
    # powerflow used, a state keeps its own. Everything without a default starts from the powerflow
    # value.
    guesses = Dict()
    if carryover
        sharedvals = pfs[shared]
        for (dyn, val) in zip(shared, sharedvals)
            cm = NetworkDynamics.getcomp(nw, dyn)
            s = dyn.subidx
            hasdefault = has_default(cm, s)

            # only what differs from what the dynamic model has is passed
            if hasdefault
                dynval = get_default(cm, s)
            elseif has_guess(cm, s)
                dynval = get_guess(cm, s)
            else
                dynval = nothing
            end
            (isnan(val) || isequal(val, dynval)) && continue

            if haskey(defaults, dyn)
                # pinned already
            elseif hasdefault && s in psym(cm)
                defaults[dyn] = val
            elseif hasdefault
                # a state keeps its default
            else
                # everything else travels as guess
                guesses[dyn] = val
            end
        end
    end

    replacements = [o.replacement for o in overlays]
    nearmisses = [nw.im.vertexm[i].name for i in 1:nv(nw) if voverlays[i].nearmiss]
    (; defaults, guesses, replacements, nearmisses)
end

# How the powerflow component `pfm` replaces the dynamic component `cm`, and which symbols of `cm`
# therefore get a powerflow value. `shared` are the states and parameters of what is the same
# model on both sides, under the same name. `pins` are the interface of the component and the
# terminals of its injectors as `dynamic index => powerflow index`, the dynamic one on its
# canonical symbol.
function component_overlay(idx, cm, pfm)
    index(s) = idx isa VIndex ? VIndex(idx.compidx, s) : EIndex(idx.compidx, s)
    dynsys = has_metadata(cm, :odesystem) ? get_metadata(cm, :odesystem) : nothing
    pfsys = has_metadata(pfm, :odesystem) ? get_metadata(pfm, :odesystem) : nothing
    samefunctions = cm.f === pfm.f && cm.g === pfm.g
    samesymbols = all(syms -> syms(cm) == syms(pfm), (sym, psym, obssym, insym, outsym))
    dyninjectors = isnothing(dynsys) ? Symbol[] : injector_names(dynsys)
    pfinjectors = isnothing(pfsys) ? Symbol[] : injector_names(pfsys)
    sameinjectors = !isempty(dyninjectors) && Set(dyninjectors) == Set(pfinjectors)

    # the inputs and outputs correspond by position, whatever they are called
    ports(m) = [NetworkDynamics.insym_flat(m); NetworkDynamics.outsym_flat(m)]
    interface = index.(ports(cm)) .=> index.(ports(pfm))

    if samefunctions && samesymbols
        # the same compiled model, typically the very same object
        replacement = :none
        shared = [index(s) for s in [sym(cm); psym(cm)]]
        pins = interface
    elseif cm isa VertexModel && sameinjectors
        # Every injector has its partner, so each is looked at on its own: its terminal is pinned,
        # and if it is the same model its states and parameters are shared.
        replacement = :injectors

        # ND's hash of the structure of a system covers everything below it and leaves values out
        dynsubs = Dict(getname(sub) => sub for sub in get_systems(dynsys))
        pfsubs = Dict(getname(sub) => sub for sub in get_systems(pfsys))
        common = [name for name in keys(dynsubs) if haskey(pfsubs, name)]
        same = filter(common) do name
            dynsub, pfsub = dynsubs[name], pfsubs[name]
            dynsub === pfsub || structural_hash(dynsub) == structural_hash(pfsub)
        end
        shared = [index(s) for s in [sym(cm); psym(cm)] if _below_subsystem(s, same)]

        # the terminal of an injector may be named differently on the two sides
        aliasmap = NetworkDynamics.get_aliasmap(cm)
        terminals = Pair[]
        for name in dyninjectors
            dynterm = get_injector_terminal(dynsubs[name])
            pfterm = get_injector_terminal(pfsubs[name])
            for x in (:u_r, :u_i, :i_r, :i_i)
                dynsym = NetworkDynamics.canonicalize(aliasmap, Symbol(name, :₊, dynterm, :₊, x))
                pfsym = Symbol(name, :₊, pfterm, :₊, x)
                push!(terminals, index(dynsym) => index(pfsym))
            end
        end
        pins = [interface; terminals]
    else
        # replaced as a whole, so nothing below the interface of the component corresponds
        replacement = :whole
        shared = []
        pins = interface
    end
    # the bases never travel, both models bring their own
    bases = pubase_parameters(cm)
    filter!(i -> i.subidx ∉ bases, shared)

    # some but not all injectors have a partner, which may be a slip in a name
    nearmiss = replacement == :whole && !isdisjoint(dyninjectors, pfinjectors)
    (; replacement, shared, pins, nearmiss)
end
