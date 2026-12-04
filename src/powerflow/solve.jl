"""
    solve_powerflow(
        nw;
        pfnw=powerflow_model(nw),
        pfs0=powerflow_start(pfnw),
        tol=1e-8, maxswitch=100,
        verbose=true, check=:error, warn=true, external_angle_ref=false,
        alg=nothing,
        sparse=nv(pfnw) > 50,
        kwargs...,
    )

Solves the powerflow of `nw` and returns the solution as `NWState` of `pfnw`.

After the plain solve the components may switch modes: a unit at its reactive limit gives up
the voltage, a tap changer steps. This goes in rounds until nobody wants a change. Every round
the powerflow callbacks of all components look at the solution and propose changes, some of
them are applied and the network is solved again. Limits act before stepped devices, and a
component which goes back and forth has to wait for the others. If the switching does not come
to an end, a [`PFSwitchingError`](@ref) is thrown, which carries the last solution.

A powerflow callback (see [`add_pfcallback!`](@ref)) is a function

    (pfs::FrozenNWState, idx, ctx) -> vector of PFProposal

which gets a read only snapshot of the solution and returns what it wants changed, see
[`PFProposal`](@ref). `ctx` is a NamedTuple with `tol`, the number of the `round` and the
`history` of applied proposals. The channels of a [`PowerflowSpec`](@ref) bring the callbacks
for their limits.

## Keywords
- `pfnw`, `pfs0`: the powerflow network and its start values, see [`powerflow_start`](@ref).
  States without a value in a `pfs0` passed in start from their guess.
- `tol`: accuracy of the solve in pu, voltages on the base of their bus and powers on the
  system base. The callbacks get it too, a limit only counts as violated beyond it.
- `maxswitch`: maximal number of switching rounds, `0` solves without any switching
- `check`: how a mismatch of the per-unit bases in `pfs0` is reported, `:error`, `:warn` or
  `:none`
- `verbose`: print the applied proposals of every round and the solution
- `warn`: `false` silences the warnings of building `pfnw` and of the solve
- `external_angle_ref`: see [`powerflow_model`](@ref)
- `alg`: nonlinear solver algorithm, if `nothing` [`find_fixpoint`](@extref NetworkDynamics.find_fixpoint) chooses
- `sparse`: whether to compute a sparse jacobian prototype, with a prototype present
  `find_fixpoint` picks a sparse-aware solver
- the remaining keywords go to `find_fixpoint`
"""
function solve_powerflow(
    nw;
    warn=true, external_angle_ref=false, # read below
    pfnw=powerflow_model(nw; external_angle_ref, warn),
    pfs0=powerflow_start(pfnw),
    tol=1e-8, maxswitch=100,
    verbose=true, check=:error,
    alg=nothing,
    sparse=nv(pfnw) > 50,
    kwargs...,
)
    vidxs = [VIndex(i) for (i, c) in pairs(pfnw.im.vertexm) if has_pfcallback(c)]
    eidxs = [EIndex(i) for (i, c) in pairs(pfnw.im.edgem) if has_pfcallback(c)]
    switching = vcat(vidxs, eidxs)

    pfs = copy(pfs0)
    missing_start = findall(isnan, uflat(pfs))
    if !isempty(missing_start)
        # a pfs0 like NWState(pfnw) has the parameters but no start values for the states
        guessed = uflat(NWState(pfnw; guess=true))
        uflat(pfs)[missing_start] .= guessed[missing_start]
    end
    check_base_consistency(pfs; check)
    check_pshares(pfs)
    check_qshares(pfs, switching)

    if sparse && isnothing(pfnw.jac_prototype)
        try
            # the forward-diff check of the pattern costs more than the tracing itself
            set_jac_prototype!(pfnw; check=false, warn)
        catch e
            warn && @warn "Could not set sparse jacobian prototype for powerflow model! Falling back to dense solver. Error: $e"
        end
    end
    # the callbacks look at a solution, so the network as given has to solve first
    pfs = find_fixpoint(pfnw, pfs; alg, tol, kwargs...)

    # the applied proposals of every round, and how many there were to choose from
    history = Vector{Pair{Any,PFProposal}}[]
    nproposed = Int[]
    lastiter = maxswitch == 0 ? 0 : maxswitch + 1
    for iter in 1:lastiter
        ctx = (; tol, round=iter, history)
        proposals = collect_proposals(pfs, switching, ctx)
        isempty(proposals) && break
        cycle = proven_cycle(history, nproposed)
        if !isnothing(cycle)
            throw(PFSwitchingError("runs in a cycle of $cycle rounds", pfs, proposals, history))
        elseif iter > maxswitch
            throw(PFSwitchingError("did not settle within $maxswitch rounds", pfs, proposals, history))
        end

        chosen = choose_proposals(pfnw, proposals, history)
        if verbose
            for (idx, p) in chosen
                println("$idx: $(p.message) (violation $(round(p.violation; sigdigits=3)))")
            end
            nwait = length(proposals) - length(chosen)
            nwait > 0 && println("  $nwait more proposals wait")
        end

        solved = try_proposals(pfnw, pfs, chosen; alg, tol, kwargs...)
        if isnothing(solved) && length(chosen) > 1
            verbose && println("  no solution with all of them, trying one at a time")
            for ip in chosen
                solved = try_proposals(pfnw, pfs, [ip]; alg, tol, kwargs...)
                if !isnothing(solved)
                    chosen = [ip]
                    break
                end
            end
        end
        if isnothing(solved)
            throw(PFSwitchingError("found no proposal with a solution", pfs, proposals, history))
        end
        push!(history, chosen)
        push!(nproposed, length(proposals))
        pfs = solved
    end

    warn && warn_parallel_oltc(pfs0, pfs)
    verbose && show_powerflow(pfs)
    pfs
end

"""
    powerflow_start(pfnw) -> NWState

The start values of [`solve_powerflow`](@ref) unless `pfs0` is given: every parameter at its
default and every state at its guess. For the busbar those guesses are a flat start (`u_r=1`,
`u_i=0`).

To align the powerflow with the component init rules:
- symbols with defaults (or formulas) are considered fixed during the solve,
- symbols with guesses (or guess formulas) are considered free.

However, since ND's [`find_fixpoint`](@extref NetworkDynamics.find_fixpoint) currently always
considers all parameters fixed and all states free, we require exactly that from the metadata.
While conservative now, this will allow an easy transition to better OP finding algorithms
respecting the default/guess split.

To start from other values or to change a parameter for one solve, change the returned state
and pass it as `pfs0`.
"""
function powerflow_start(pfnw)
    # built without guesses, so a parameter has a value only if it has a default of its own
    plain = NWState(pfnw)
    nodefault = SII.parameter_symbols(pfnw)[findall(isnan, pflat(plain))]
    if !isempty(nodefault)
        shown = join(first(nodefault, 10), ", ")
        error("The powerflow keeps every parameter fixed, but $(length(nodefault)) parameters \
               of the powerflow network have no default: $shown. Give them a default, or pass \
               your own start values as pfs0.$(_dynamic_model_hint(pfnw))")
    end

    # asked from the metadata, since an init left over from an earlier run is no default
    pinned = []
    for (Idx, comps) in ((VIndex, pfnw.im.vertexm), (EIndex, pfnw.im.edgem))
        for (i, cm) in pairs(comps), s in sym(cm)
            has_default(cm, s) && push!(pinned, Idx(i, s))
        end
    end
    if !isempty(pinned)
        shown = join(first(pinned, 10), ", ")
        error("The powerflow solves for every state, but $(length(pinned)) states of the \
               powerflow network have a default: $shown. A start value of a state is a guess, \
               what the powerflow should hold is a parameter.$(_dynamic_model_hint(pfnw))")
    end

    pfs = NWState(pfnw; guess=true)
    missing_start = findall(isnan, uflat(pfs))
    if !isempty(missing_start)
        names = SII.variable_symbols(pfnw)[missing_start]
        shown = join(first(names, 10), ", ")
        error("$(length(names)) states of the powerflow network have no guess to start the \
               solve from: $shown.$(_dynamic_model_hint(pfnw))")
    end
    pfs
end
function _dynamic_model_hint(nw)
    comps = Iterators.flatten((nw.im.vertexm, nw.im.edgem))
    if any(has_pfmodel, comps) || !iszero(nw.mass_matrix)
        " This network looks like a dynamic model, did you mean to pass powerflow_model(nw)?"
    else
        ""
    end
end

# Ask every switching component, worst violation first. They all read from one snapshot, which
# evaluates the network only once.
function collect_proposals(pfs, switching, ctx)
    pfnw = extract_nw(pfs)
    frozen = FrozenNWState(pfs)
    proposals = Pair{Any,PFProposal}[]
    for idx in switching
        for f in get_pfcallbacks(pfnw[idx])
            for p in f(frozen, idx, ctx)
                push!(proposals, idx => p)
            end
        end
    end
    sort!(proposals; by=ip -> last(ip).violation, rev=true)
end

# Which proposals of a round are applied. The class of a proposal is its priority plus how often
# it was applied before, and only the lowest class acts. A proposal with v visits yields if
# something acts already within v-1 hops: first moves never yield, after one repetition it is
# one per bus.
function choose_proposals(pfnw, proposals, history)
    past = [p for chosen in history for (_, p) in chosen]
    candidates = map(proposals) do (idx, p)
        visits = count(a -> _samemove(a, p), past)
        (; idx, p, visits, class=p.priority + visits)
    end
    lowest = minimum(c.class for c in candidates)
    acting = filter(c -> c.class == lowest, candidates)
    # those which repeated less come first, then worst first
    sort!(acting; by=c -> (c.visits, -c.p.violation))

    taken = Set{Int}()
    chosen = Pair{Any,PFProposal}[]
    for (; idx, p, visits) in acting
        buses = _touched_buses(pfnw, p)
        forbidden = _buses_within(pfnw, buses, visits - 1)
        if isdisjoint(forbidden, taken)
            push!(chosen, idx => p)
            union!(taken, buses)
        end
    end
    _drop_conflicts(chosen)
end
# The buses whose components a proposal switches. An edge counts for both of its ends.
function _touched_buses(pfnw, proposal)
    im = pfnw.im
    buses = Set{Int}()
    for (idx, _) in proposal.changes
        if idx isa VIndex
            push!(buses, _cluster_hub(im, idx))
        else
            edge = im.edgevec[NetworkDynamics.resolvecompidx(im, idx)]
            push!(buses, _cluster_hub(im, edge.src), _cluster_hub(im, edge.dst))
        end
    end
    buses
end
# The buses which are at most `hops` hops away from one of `buses`, none for -1 hops. Satellites
# count as their hub.
function _buses_within(pfnw, buses, hops)
    hops < 0 && return Set{Int}()
    im = pfnw.im
    reached = Set{Int}(buses)
    frontier = collect(reached)
    for _ in 1:hops
        isempty(frontier) && break
        next = Int[]
        for b in frontier, n in all_neighbors(im.g, b)
            hub = _cluster_hub(im, n)
            if hub ∉ reached
                push!(reached, hub)
                push!(next, hub)
            end
        end
        frontier = next
    end
    reached
end
# Two proposals of one round cannot write different values to the same parameter. The weaker one
# is left out and can come back in the next round.
function _drop_conflicts(chosen)
    written = Dict{Any,Any}()
    kept = empty(chosen)
    for ip in sort(chosen; by=ip -> last(ip).violation, rev=true)
        idx, p = ip
        if any(haskey(written, k) && written[k] != v for (k, v) in p.changes)
            @warn "The proposal of $idx ($(p.message)) writes a parameter which another proposal of \
                   this round sets to a different value. It is left out of this round."
        else
            push!(kept, ip)
            merge!(written, Dict(p.changes))
        end
    end
    kept
end


# The length of a cycle the loop cannot leave, or nothing. This is only certain for rounds with a
# single proposal in the whole network, where nothing waits or is thinned out: once the last k of
# them repeat the k before, it goes on like that.
function proven_cycle(history, nproposed)
    nlone = something(findfirst(!=(1), reverse(nproposed)), length(nproposed) + 1) - 1
    moves = [last(only(chosen)) for chosen in last(history, nlone)]
    findfirst(1:nlone÷2) do k
        all(_samemove(moves[end-i], moves[end-i-k]) for i in 0:k-1)
    end
end

_samemove(a::PFProposal, b::PFProposal) = a.changes == b.changes

# The solution with the proposals applied, or nothing if there is none.
function try_proposals(pfnw, pfs, proposals; kwargs...)
    trial = copy(pfs)
    for (_, p) in proposals
        for (k, v) in vcat(p.changes, p.guesses)
            trial[k] = v
        end
    end
    try
        find_fixpoint(pfnw, trial; kwargs...)
    catch e
        e isa NetworkDynamics.NetworkInitError || rethrow()
        nothing
    end
end

# The units of a distributed slack carry a share, somebody has to take the mismatch.
function check_pshares(pfs)
    sharing = vpidxs(extract_nw(pfs), :, r"(^|₊)Pshare$")
    if !isempty(sharing) && all(iszero, pfs[sharing])
        error("The network has no slack and every Pshare is zero, so nothing balances the active \
               power. Give at least one unit a Pshare, or add a slack.")
    end
end

# The same for a voltage group, somebody has to deliver what holds the voltage.
function check_qshares(pfs, switching)
    pfnw = extract_nw(pfs)
    for idx in switching, limiter in get_pfcallbacks(pfnw[idx])
        limiter isa VControlLimiter || continue
        shares = pfs[[append_sym(u, :Qshare) for u in limiter.members]]
        limited = pfs[VIndex(idx.compidx, Symbol(limiter.control, :₊_Qlimited))] > 0.5
        if all(iszero, shares) && !limited
            error("Every Qshare in the voltage group of $idx is zero, so nothing holds its \
                   voltage. Give at least one unit of the group a Qshare.")
        end
    end
end

# Tap changers in parallel each step their own tap, so after an overshoot they can end on
# different positions. Warns where taps which started equal differ in the solution. A tap changer
# is only known by its parameter names here, `tap` next to `enable_pfswitching`.
function warn_parallel_oltc(pfs0, pfs)
    pfnw = extract_nw(pfs)
    im = pfnw.im
    parallel = Dict{Tuple{Int,Int},Vector{EIndex}}()
    for (i, edge) in pairs(im.edgevec)
        buses = minmax(_cluster_hub(im, edge.src), _cluster_hub(im, edge.dst))
        taps = get!(parallel, buses, EIndex[])
        syms = psym(pfnw[EIndex(i)])
        for s in syms
            m = match(r"^(.*₊)?tap$", string(s))
            isnothing(m) && continue
            switch = Symbol(something(m[1], ""), :enable_pfswitching)
            if switch in syms && !iszero(pfs[EIndex(i, switch)])
                push!(taps, EIndex(i, s))
            end
        end
    end
    for ((src, dst), taps) in parallel
        if length(taps) > 1 && allequal(pfs0[taps]) && !allequal(pfs[taps])
            positions = join(["$(t.compidx) $(t.subidx) = $(pfs[t])" for t in taps], ", ")
            @warn "The tap changers in parallel between the buses $src and $dst started on the \
                   same tap and ended on different ones: $positions. Each of them switches on \
                   its own in the powerflow. Model them as one transformer with one tap \
                   changer if they should move together."
        end
    end
end
