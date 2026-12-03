"""
    solve_powerflow(nw::Network;
                    pfnw = powerflow_model(nw),
                    pfs0 = NWState(pfnw),
                    fill_busbar_defaults=true,
                    use_guesses=true,
                    sparse=nv(pfnw) > 50,
                    alg=nothing,
                    verbose=true,
                    kwargs...)

Solve the power flow equations for a given network.

Uses [`find_fixpoint`](@extref NetworkDynamics.find_fixpoint) from NetworkDynamics to solve the algebraic power flow equations.

## Parameters
- `nw`: The dynamic network model
- `pfnw`: The power flow network model (default: created from `nw`)
- `pfs0`: Initial state for the power flow calculation
- `fill_busbar_defaults`: Whether to flat-start busbar states which have no value yet (u_r=1, u_i=0, i_r=0, i_i=0)
- `use_guesses`: Whether to fall back to "guess" values instead of "default" values if available.
- `sparse`: Whether to compute a sparse jacobian prototype (default: for networks with more than 50 buses). With a prototype present, `find_fixpoint` picks a sparse-aware solver.
- `alg`: Nonlinear solver algorithm. If `nothing`, `find_fixpoint` chooses.
- `verbose`: Whether to print the power flow solution
- `kwargs`: Additional keyword arguments passed to `find_fixpoint`

## Returns
- A `NWState` containing the solved power flow solution

See also [`initialize_from_pf`](@ref).
"""
function solve_powerflow(
    nw::Union{Network,Nothing};
    pfnw = powerflow_model(nw),
    pfs0 = NWState(pfnw),
    fill_busbar_defaults=true,
    use_guesses=true,
    sparse = nv(pfnw) > 50,
    verbose=true,
    alg = nothing,
    kwargs...
)
    # don't enforce this, check happens in `powerflow_model`
    # pfnw.mass_matrix == LinearAlgebra.UniformScaling(0) || error("Powerflow model must have a mass matrix of 0!")

    # We only decide whether the pattern is worth computing; which solver to use for it is
    # up to `find_fixpoint`, which reacts to the prototype being present.
    if sparse && isnothing(pfnw.jac_prototype)
        try
            set_jac_prototype!(pfnw)
        catch e
            @warn "Could not set sparse jacobian prototype for powerflow model! Falling back to dense solver. Error: $e"
        end
    end

    # Flat start for whichever busbar pair the bus exposes as states: the voltage in the usual
    # orientation, the current on a current source.
    if fill_busbar_defaults && any(isnan, uflat(pfs0))
        for (sym, val) in ((:busbar₊u_r, 1.0), (:busbar₊u_i, 0.0),
                           (:busbar₊i_r, 0.0), (:busbar₊i_i, 0.0))
            inds = generate_indices(pfnw, VIndex(:), sym, s=true, obs=false, out=false, in=false, p=false)
            nanidx = findall(isnan, pfs0[inds])
            if !isempty(nanidx)
                pfs0[inds[nanidx]] .= val
            end
        end
    end
    # Anything left is a state off the busbar. Its guess may sit on any member of an alias
    # class rather than on the symbol itself, so let `NWState` resolve them instead of looking
    # up each symbol directly.
    if use_guesses && any(isnan, uflat(pfs0))
        guessed = uflat(NWState(pfnw; guess=true))
        for i in eachindex(uflat(pfs0))
            isnan(uflat(pfs0)[i]) || continue
            uflat(pfs0)[i] = guessed[i]
        end
    end

    pfs = find_fixpoint(pfnw, pfs0; alg, kwargs...)
    verbose && show_powerflow(pfs)

    return pfs
end
