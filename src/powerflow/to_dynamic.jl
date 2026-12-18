initialize_from_pf_docstring = raw"""
    initialize_from_pf[!](
        nw::Network;
        verbose = true,
        subverbose = false,
        sparsepf = nothing, # nothing -> true for large nw
        pfnw = powerflow_model(nw; sparse=sparsepf),
        pfs0 = NWState(pfnw; guess=:states),
        pfs = solve_powerflow(nw; pfnw, pfs0, verbose),
        carryover = true,
        check = :error,
        default_overrides = nothing,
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
pfs0 = NWState(pfnw; guess=:states)            # start values of the powerflow
pfs = solve_powerflow(nw; pfnw, pfs0, verbose) # solve powerflow
```

You can override any of these steps by providing `pfnw`, `pfs0`, or `pfs` directly as a keyword argument.

There are two versions of this function: a mutating one (!-at the end of name) and a non-mutating version.
The mutating version uses `initialize_componentwise!` internally, the non-mutating one `initialize_componentwise`.
When the mutating version is used, `NWState(nw)` after initialization will return the same initialized
state again. The result is stored as a snapshot in the components. The defaults and guesses
of the components stay as they are.

## What the powerflow passes to the dynamic init

1. The electrical interface: voltage and current at every bus and line end. They are passed as
   defaults and enforced during the init. This is what the powerflow is for.
2. Shared parameters. The powerflow ran with them fixed, so its value is passed as default
   whether or not the dynamic model has a default of its own. A parameter which the powerflow
   did not need has no value there (`NaN`) and stays as it is in the dynamic model.
3. Shared states. The powerflow value is passed as guess.

Step 2 and 3 can be switched off with `carryover=false`. What is shared depends on how the powerflow model of a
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
    sparsepf = nothing,
    carryover = true,
    check = :error,
    default_overrides = nothing,
    guess_overrides = Dict(),
    kwargs...
)
    if check ∉ (:error, :warn, :none)
        throw(ArgumentError("check must be one of :error, :warn or :none, got $(repr(check))."))
    end
    if haskey(kwargs, :writeback)
        throw(ArgumentError("Cannot pass writeback down to initialize_componentwise[!]. The \
            mutating version always stores a snapshot, since a default written by the init would \
            pin every later powerflow."))
    end
    if haskey(kwargs, :additional_initconstraint)
        throw(ArgumentError("Cannot pass additional_initconstraint down to \
            initialize_componentwise[!]. It is used internally to pass the powerflow \
            initconstraints. If you need this functionality, use initialize_componentwise[!] \
            directly."))
    end
    if haskey(kwargs, :additional_initformula)
        throw(ArgumentError("Cannot pass additional_initformula down to \
            initialize_componentwise[!]. It is used internally to pass the powerflow \
            initformulas. If you need this functionality, use initialize_componentwise[!] \
            directly."))
    end
    # also when the powerflow is passed in
    check_init_style(nw)
    default_overrides = isnothing(default_overrides) ? Dict() : default_overrides

    if isnothing(pfs)
        pfnw = isnothing(pfnw) ? powerflow_model(nw; sparse=sparsepf) : pfnw
        pfs = solve_powerflow(nw; pfnw, pfs0, verbose, sparse=sparsepf, check)
    else
        check_base_consistency(pfs; check)
    end

    pfinitconstraints = specialize_pfinitconstraints(nw, pfs)
    pfinitformulas = specialize_pfinitformulas(nw, pfs)

    # what the powerflow passes sits on canonical symbols, so the user's values are moved there too
    user_defaults = canonicalize_overrides(nw, default_overrides; what=:default)
    user_guesses = canonicalize_overrides(nw, guess_overrides; what=:guess, on_conflict=:keepfirst)

    passed = pf_overrides(nw, pfs; carryover)
    if verbose
        if !isempty(passed.nearmisses)
            n(kind) = count(==(kind), values(passed.kinds))
            println("Powerflow models: $(n(:same)) components are the same model, $(n(:whole)) are \
                    replaced as a whole, $(n(:injectors)) buses injector by injector.")
            shown = join(first(passed.nearmisses, 5), ", ")
            more = length(passed.nearmisses) > 5 ? ", ..." : ""
            println("  $(length(passed.nearmisses)) of the buses replaced as a whole share some \
                     but not all injector names with their powerflow model: $shown$more")
        end
    end

    # a user value on an alias replaces ours
    default_overrides = merge(passed.default_overrides, user_defaults)
    guess_overrides   = merge(passed.guess_overrides, user_guesses)

    s0 = initf(
        nw;
        default_overrides,
        guess_overrides,
        additional_initconstraint = pfinitconstraints,
        additional_initformula = pfinitformulas,
        constrain_obs_defaults = true,
        writeback = :snapshot,
        verbose, subverbose, kwargs...
    )

    check_base_consistency(s0; check)
    check_pf_bases(pfs, s0; check)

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

# Both models bring their own per-unit bases and never pass them, so they have to agree. Compares
# the bases which a powerflow component and its dynamic component both have.
function check_pf_bases(pfs, s0; check)
    if check ∉ (:error, :warn, :none)
        throw(ArgumentError("check must be one of :error, :warn or :none, got $(repr(check))."))
    end
    check === :none && return nothing
    pfnw = extract_nw(pfs)
    nw = extract_nw(s0)
    idxs = NetworkDynamics.SymbolicIndex[]
    for i in 1:nv(nw)
        bases = pubase_parameters(nw[VIndex(i)]) ∩ pubase_parameters(pfnw[VIndex(i)])
        append!(idxs, VIndex.(i, bases))
    end
    for i in 1:ne(nw)
        bases = pubase_parameters(nw[EIndex(i)]) ∩ pubase_parameters(pfnw[EIndex(i)])
        append!(idxs, EIndex.(i, bases))
    end
    isempty(idxs) && return nothing

    msgs = String[]
    for (idx, pfval, dynval) in zip(idxs, pfs[idxs], s0[idxs])
        isapprox(dynval, pfval; nans=true) && continue
        name = NetworkDynamics.getcomp(nw, idx).name
        push!(msgs, "  $idx of $name: $pfval in the powerflow, $dynval in the dynamic model")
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
# of `initialize_from_pf`: the overrides for the init, keyed by the indices of `nw` on canonical
# symbols, and for the verbose output how each powerflow component relates to its dynamic one.
function pf_overrides(nw::Network, _pfs; carryover=true)
    # observables are cheap to read on a frozen state
    pfs = FrozenNWState(_pfs)
    pfnw = extract_nw(pfs)
    default_overrides = Dict{NetworkDynamics.SymbolicIndex,Any}()
    guess_overrides = Dict{NetworkDynamics.SymbolicIndex,Any}()
    kinds = Dict{NetworkDynamics.SymbolicIndex,Symbol}()
    nearmisses = Symbol[]
    for (CIndex, cms, pfms) in ((VIndex, nw.im.vertexm, pfnw.im.vertexm), (EIndex, nw.im.edgem, pfnw.im.edgem))
        for i in eachindex(cms, pfms)
            cm = cms[i]
            ov = component_overlay(cm, pfms[i])
            # the pins are always passed
            for (dynsym, pfsym) in ov.pins
                val = pfs[CIndex(i, pfsym)]
                if !isnan(val)
                    default_overrides[CIndex(i, dynsym)] = val
                end
            end
            # A shared symbol has the role it had in the powerflow: a parameter was fixed there and
            # stays fixed, a state was solved and is a start value.
            if carryover
                for s in ov.shared
                    val = pfs[CIndex(i, s)]
                    if isnan(val) || haskey(default_overrides, CIndex(i, s))
                        # the powerflow did not need it, or it is a pin
                    elseif s in psym(cm)
                        # only what differs from the default of the dynamic model is passed
                        same = has_default(cm, s) && isequal(get_default(cm, s), val)
                        if !same
                            default_overrides[CIndex(i, s)] = val
                        end
                    else
                        same = has_guess(cm, s) && isequal(get_guess(cm, s), val)
                        if !same
                            guess_overrides[CIndex(i, s)] = val
                        end
                    end
                end
            end

            kinds[CIndex(i)] = ov.kind
            ov.nearmiss && push!(nearmisses, cm.name)
        end
    end
    (; default_overrides, guess_overrides, kinds, nearmisses)
end

# How the powerflow component `pfm` stands in for the dynamic component `cm`. `kind` is :same,
# :whole or :injectors, see the docstring of `initialize_from_pf`. `pins` are the interface of the
# component and the terminals of its injectors as `dynamic symbol => powerflow symbol`, the
# dynamic one canonical. `shared` are the states and parameters of what is the same model on both
# sides, under the same name.
function component_overlay(cm, pfm)
    dynsys = has_metadata(cm, :odesystem) ? get_metadata(cm, :odesystem) : nothing
    pfsys = has_metadata(pfm, :odesystem) ? get_metadata(pfm, :odesystem) : nothing
    samefunctions = cm.f === pfm.f && cm.g === pfm.g
    samesymbols = all(syms -> syms(cm) == syms(pfm), (sym, psym, obssym, insym, outsym))
    dyninjectors = isnothing(dynsys) ? Symbol[] : injector_names(dynsys)
    pfinjectors = isnothing(pfsys) ? Symbol[] : injector_names(pfsys)
    sameinjectors = !isempty(dyninjectors) && Set(dyninjectors) == Set(pfinjectors)

    # the inputs and outputs correspond by position, whatever they are called
    ports(m) = [NetworkDynamics.insym_flat(m); NetworkDynamics.outsym_flat(m)]
    interface = ports(cm) .=> ports(pfm)

    if samefunctions && samesymbols
        # the same compiled model, typically the very same object
        kind = :same
        shared = [sym(cm); psym(cm)]
        pins = interface
    elseif cm isa VertexModel && sameinjectors
        # Every injector has its partner, so each is looked at on its own: its terminal is pinned,
        # and if it is the same model its states and parameters are shared.
        kind = :injectors

        # ND's hash of the structure of a system covers everything below it and leaves values out
        dynsubs = Dict(getname(sub) => sub for sub in get_systems(dynsys))
        pfsubs = Dict(getname(sub) => sub for sub in get_systems(pfsys))
        common = [name for name in keys(dynsubs) if haskey(pfsubs, name)]
        same = filter(common) do name
            dynsub, pfsub = dynsubs[name], pfsubs[name]
            dynsub === pfsub || structural_hash(dynsub) == structural_hash(pfsub)
        end
        shared = [s for s in [sym(cm); psym(cm)] if _below_subsystem(s, same)]

        # the terminal of an injector may be named differently on the two sides
        aliasmap = NetworkDynamics.get_aliasmap(cm)
        terminals = Pair{Symbol,Symbol}[]
        for name in dyninjectors
            dynterm = get_injector_terminal(dynsubs[name])
            pfterm = get_injector_terminal(pfsubs[name])
            for x in (:u_r, :u_i, :i_r, :i_i)
                dynsym = NetworkDynamics.canonicalize(aliasmap, Symbol(name, :₊, dynterm, :₊, x))
                push!(terminals, dynsym => Symbol(name, :₊, pfterm, :₊, x))
            end
        end
        pins = [interface; terminals]
    else
        # replaced as a whole, so nothing below the interface of the component corresponds
        kind = :whole
        shared = Symbol[]
        pins = interface
    end
    # the bases never travel, both models bring their own
    setdiff!(shared, pubase_parameters(cm))

    # some but not all injectors have a partner, which may be a slip in a name
    nearmiss = cm isa VertexModel && kind == :whole && !isdisjoint(dyninjectors, pfinjectors)
    (; kind, shared, pins, nearmiss)
end
