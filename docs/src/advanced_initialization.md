# Advanced Component Initialization

[Powergrid Initialization](@ref) covered the standard case: the power flow prescribes the
voltage and current at each terminal, and every component has exactly as many free symbols as
that leaves equations. This page is about the cases where it does not work out that way —
where a component has more unknowns than the power flow solution determines.

Everything here is optional. If your models initialize, you never need any of it.

## Why a component can be underconstrained

Consider a bus that carries *two* injectors — a machine and a voltage-dependent load:

```@example adv
using PowerDynamics
using PowerDynamics.Library
using PowerDynamics.Library: PVConstraint, PQConstraint

function build_network()
    slackbus = compile_bus(SlackAlgebraic(; name=:slack); vidx=1)

    # both injectors go into one `MTKBus`, so they share a single busbar
    machine = Swing(; name=:machine)
    load = ZIPLoad(; name=:load, Pset=-0.3, Qset=-0.1, KpZ=0.5, KqZ=0.5, KpI=0, KqI=0)
    genbus = compile_bus(MTKBus(machine, load); name=:genbus, vidx=2)

    # the power flow model of the bus: one unit holding P and V, one drawing constant P and Q
    pfbus = compile_bus(
        MTKBus(
            PVConstraint(; name=:pv, P= 0.8, V= 1.102),
            PQConstraint(; name=:pq, P=-0.3, Q=-0.1),
        )
    )
    set_pfmodel!(genbus, pfbus)

    line = compile_line(PiLine(; name=:piline, R=0.02, X=0.1, B_src=0.01, B_dst=0.01);
                        src=1, dst=2)

    Network([slackbus, genbus], [line])
end
nw = build_network()
nothing # hide
```

In our heads, `pv` stands for the machine and `pq` for the load. The power flow does not know
that: its model of the bus is a different model with different names, so only the voltage and
the *total* current at the bus are handed over to the dynamic initialization.

!!! info "A pedagogical example"
    In practice you would not write such a power flow model by hand. You would give each
    injector its own power flow behavior, and the network initializes right away:
    ```@example adv
    nw_specs = build_network()
    set_pfmodel!(nw_specs[VIndex(2)], [:machine => pfPV(P=0.8, V=1.102),
                                       :load    => pfPQ(P=-0.3, Q=-0.1)])
    s0 = initialize_from_pf(nw_specs)
    (; Pm = s0[VIndex(2, :machine₊Pm)], Vset = s0[VIndex(2, :load₊Vset)])
    ```
    The hand-written model makes the initialization fail, and that lets us show the tools a
    fix is made of. Level 4 at the end of the page comes back to why the version above works.

The dynamic bus has two states and two outputs, so four equations — but five unknowns. `free_u`
lists the states that carry no default and therefore have to be solved for:

```@example adv
free_u(nw[VIndex(2)])
```

and `free_p` does the same for the parameters:

```@example adv
free_p(nw[VIndex(2)])
```

Four of those five belong to the machine and are exactly the ones the previous page solved
for. The fifth, `load₊Vset`, is the voltage at which the load draws its nominal power. Nothing
in the total current says how it splits between machine and load, so nothing determines
`Vset`. Initialization says so and gives up:

```@example adv
try#hide
initialize_from_pf(nw)
@assert false "Expected to throw"#hide
catch e#hide
e isa AssertionError && rethrow()#hide
showerror(stdout, e)#hide
end#hide
nothing # hide
```

The line to look for is the warning: *"Initialization problem is underconstrained (5 vars for
4 equations)"*, followed by the list of the five. The error after it is only the fallout — a
nonlinear solve with more unknowns than equations has no unique answer.

## Level 1: pin the value by hand

The most direct fix: decide what `Vset` should be and give it a `default`, so it stops being
an unknown. The sensible choice is the voltage the bus actually settles at, and we can look
that up in the power flow solution:

```@example adv
nw = build_network()
pfs = solve_powerflow(nw)
vmag = pfs[VIndex(2, :busbar₊u_mag)]   # voltage magnitude at bus 2
```

[`set_default!`](@extref NetworkDynamics.set_default!) writes that number into the component's
metadata, which moves `load₊Vset` from the "free" to the "fixed" side:

```@example adv
set_default!(nw[VIndex(2)], :load₊Vset, vmag)
free_p(nw[VIndex(2)])
```

Four unknowns for four equations again, so the initialization goes through. We hand the power
flow solution we already have back in as `pfs`, instead of letting `initialize_from_pf`
compute it a second time:

```@example adv
s0 = initialize_from_pf(nw; pfs)
(; Pm = s0[VIndex(2, :machine₊Pm)], P_load = s0[VIndex(2, :load₊P)])
```

The machine came out at 0.8 pu and the load at −0.3 pu, the split we had in mind for `pv` and
`pq`. To pin a value for one initialization only, without touching the component, pass it as
`default_overrides = Dict(VIndex(2, :load₊Vset) => vmag)` instead.

This is a perfectly good answer for a one-off study. Its cost is that the value is now
hard-wired: change a load, a line or a setpoint anywhere in the network, and the bus voltage
moves while `Vset` stays where you put it.

## Level 2: let the component compute it

The relation "the load's reference voltage is the voltage at its bus" holds at *every*
operating point. Attaching it to the component instead of writing out its value keeps it true
when the operating point changes. NetworkDynamics has two ways to express such a rule:

An [`InitFormula`](@extref NetworkDynamics.InitFormula) **computes** the value and thereby
removes an unknown:

```@example adv
nw = build_network()
# read as: at initialization, set Vset to the magnitude of the busbar voltage
formula = @initformula :load₊Vset = sqrt(:busbar₊u_r^2 + :busbar₊u_i^2)
set_initformula!(nw[VIndex(2)], formula)

s0 = initialize_from_pf(nw; subverbose=[VIndex(2)])
nothing #hide
```

See the verbose output, the powerflow solution passed busbar voltages as additional defaults and the formula was used to calcualted `Vset` from that. Same value as before but nobody had to look it up.

An [`InitConstraint`](@extref NetworkDynamics.InitConstraint) instead **adds an equation**,
leaving the symbol free but tying it down:

```@example adv
nw = build_network()
# a residual: whatever the solver picks must make this expression zero
constraint = @initconstraint :load₊Vset - sqrt(:busbar₊u_r^2 + :busbar₊u_i^2)
set_initconstraint!(nw[VIndex(2)], constraint)

s0 = initialize_from_pf(nw)
s0[VIndex(2, :load₊Vset)]
```

Same answer, different route: the formula shrinks the problem to four unknowns before the
solve; the constraint grows it to five unknowns and five equations. Prefer a formula whenever
you can solve for the symbol explicitly — it is cheaper and cannot fail to converge. Reach for
a constraint when the relation cannot be rearranged into an assignment.

## Level 3: rules that live in the model

Levels 1 and 2 attach something to a *compiled* component from the outside. When you write
your own models, the same rules can be declared next to the variable they belong to, using the
`initf` variable option:

```julia
@parameters begin
    v_ref, [guess=1, initf = v_meas]   # zero control error in steady state
end
```

and [`set_initf`](@extref NetworkDynamics.set_initf) for symbols owned by a subcomponent. The
payoff is that such rules **chain**: each block states how to recover its own state from its
own output, and once the blocks are wired together the chain runs backwards from the terminal
through the machine, the exciter and the governor, until every unknown in a deeply nested bus
model is determined without any nonlinear solve at all.

The guess-side twins `guessf` / [`set_guessf`](@extref NetworkDynamics.set_guessf) do the same
thing more softly: they only seed the solver, so approximate expressions are fine.

The tutorial [Backward Initialization of Nested Models](@ref nested-init) builds such a model
from scratch; the mechanism itself is documented in the
[NetworkDynamics initialization guide](@extref backward-flow-init).

## Level 4: rules that need the power flow solution

All of the above can only use values of the dynamic component itself. But the information we
are missing *is* in the power flow: its model of the bus has a separate `pq` unit, and the
current of that unit is exactly the current our load draws. It just is not handed over, because
the two models do not match.
So instead of just passing the full bus interface voltages and currents from powerflow model to dynamic model, we can refine the rule to also pass the currents on the individual terminals between the networks.

PowerDynamics extends both mechanisms for that case: [`PFInitFormula`](@ref) and
[`PFInitConstraint`](@ref) work like their NetworkDynamics counterparts, but inside
[`@pfinitformula`](@ref) and [`@pfinitconstraint`](@ref), `@pf(:x)` refers to the symbol `x`
of the *power flow* model of the same component. A plain `:x` still refers to the component's
own symbol, so both can be mixed in one expression. Here we set the terminal currents of
the machine and the load to those of `pv` and `pq`:

```@example adv
nw = build_network()
formula = @pfinitformula begin
    :machine₊terminal₊i_r = @pf(:pv₊terminal₊i_r)
    :machine₊terminal₊i_i = @pf(:pv₊terminal₊i_i)
    :load₊terminal₊i_r = @pf(:pq₊terminal₊i_r)
    :load₊terminal₊i_i = @pf(:pq₊terminal₊i_i)
end
set_pfinitformula!(nw[VIndex(2)], formula)

s0 = initialize_from_pf(nw; subverbose=[VIndex(2)])
nothing # hide
```

Here the formulas provide fixed values for observables: the terminal currents are not states of
the problem, so pinning them cannot make the problem smaller. NetworkDynamics turns such pinned
observables into constraints instead, which is what the log shows. That leads to five unknowns
for eight equations, and the nonlinear solve succeeds. [`initialize_from_pf`](@ref) evaluates
the `@pf(…)` parts after the power flow, so the rules stay true when the operating point
changes.

This is what the specs in the box at the top of the page do by themselves. They replace the
injectors by name, so `initialize_from_pf` can pair each injector with its power flow unit and
hand over the terminal currents just like above, with no rule attached:

```@example adv
nw = build_network()
set_pfmodel!(nw[VIndex(2)], [:machine => pfPV(P=0.8, V=1.102),
                             :load    => pfPQ(P=-0.3, Q=-0.1)])
s0 = initialize_from_pf(nw; subverbose=[VIndex(2)])
nothing # hide
```

The same four terminal currents show up in the log, this time as `Additional defaults` handed
over by the power flow. The same works without specs:
`:machine => PVConstraint(; name=:machine, P=0.8, V=1.102)` replaces the injector by the very
model we wrote by hand at the top, now under the injector's name.

## Summary

| you want to … | use | lives in |
|:--|:--|:--|
| pin a value for one scenario | `default_overrides` | the init call |
| pin a value on a component | [`set_default!`](@extref NetworkDynamics.set_default!) | the component |
| compute a value from others | `initf` / [`InitFormula`](@extref NetworkDynamics.InitFormula) | the model |
| impose a relation you cannot solve for | [`InitConstraint`](@extref NetworkDynamics.InitConstraint) | the model |
| only help the solver start | `guessf` / [`GuessFormula`](@extref NetworkDynamics.GuessFormula) | the model |
| any of the above, from power flow values | [`PFInitFormula`](@ref) / [`PFInitConstraint`](@ref) | the model |
