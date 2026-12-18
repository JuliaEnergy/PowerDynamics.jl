# Powergrid Initialization

A dynamic simulation has to start somewhere, and that somewhere is almost always a **steady
state**: all derivatives zero, the grid at rest, so that whatever happens later is caused by
the disturbance you apply and not by a badly chosen initial condition.

The difficulty is that you know the desired operating point in *power system* terms — this
bus holds 1.02 pu, that generator feeds in 0.8 pu of active power — while the simulation
needs it in *model state* terms: rotor angles, integrator states, controller setpoints.
Initialization is the translation between the two, and it happens in two steps:

1. **Power flow** — solve a purely algebraic version of the grid to obtain the voltage and
   the current at every bus.
2. **Component initialization** — for each component *separately*, find the internal states
   and the free parameters such that the component sits in steady state **and** produces
   exactly the voltage and current the power flow prescribed at its terminals.

This is the [Two-Step Initialization Pattern](@extref Component-wise-Network-Initialization)
of NetworkDynamics.jl, specialized for power grids. The rest of this page walks through the
steps on a small example; for the general machinery see the
[NetworkDynamics Initialization Guide](@extref initialization-guide).

!!! tip "Hands-on version"
    [Part II of the IEEE39 Bus Example](@ref ieee39-part2) runs the same process on a full
    network and pokes at every intermediate object.

## A small example

Two buses: a stiff grid connection (the slack) and a generator modeled by the swing equation,
joined by a pi-line.

```@example init
using PowerDynamics
using PowerDynamics.Library

# bus 1: an algebraic slack, i.e. a stiff connection to the rest of the grid
slackbus = compile_bus(SlackAlgebraic(; name=:slack); vidx=1)

# bus 2: a swing-equation machine. `pf=` declares how it behaves in the power flow, see step 1
machine = Swing(; name=:machine)
genbus = compile_bus(machine; name=:genbus, vidx=2, pf=pfPV(P=0.8, V=1.02))

# the line between them: R and X in pu, B the shunt susceptance of each end
line = compile_line(PiLine(; name=:piline, R=0.02, X=0.1, B_src=0.01, B_dst=0.01);
                    src=1, dst=2)

nw = Network([slackbus, genbus], [line])
```

Note what we did *not* specify: the mechanical power of the machine, its internal voltage
magnitude, and its rotor angle. Those are outcomes of the initialization, not inputs to it.

## Step 1: The power flow model

The power flow runs on a second, purely static network with the same graph as the dynamic one.
[`powerflow_model`](@ref) derives it from the dynamic network, component by component.

A component without dynamics of its own is already a valid power flow model and goes in as it
is. This covers static loads, pi-lines, transformers and the algebraic slack.

If that is not enough, you specify how the component should behave during the power flow,
either with the `pf` keyword of [`compile_bus`](@ref) (as above) or with
[`set_pfmodel!`](@ref). Three presets cover the classical bus types:

| preset | fixes | free |
|:--|:--|:--|
| [`pfSlack`](@ref) | voltage magnitude and angle | P, Q |
| [`pfPV`](@ref) | active power and voltage magnitude | Q, angle |
| [`pfPQ`](@ref) | active and reactive power | voltage magnitude and angle |

They return a [`PowerflowSpec`](@ref), not a model: `powerflow_model` builds the static model
from it. A hand-written static model can be passed in the same way and is used as it is.

```@example init
pfnw = powerflow_model(nw)
```

The result is an ordinary [`Network`](@extref NetworkDynamics.Network) in the NetworkDynamics
sense. Its components are copies, so changing them does not change `nw`.

## Step 2: Start values

The power flow is a nonlinear problem and needs a point to start from:

```@example init
pfs0 = NWState(pfnw; guess=:states)
```

Every parameter is at its default and every state at its default or `guess`,
which for the busbar voltages is a flat start (`u_r=1`, `u_i=0`). This state is
also the place to change the scenario without touching the model: a parameter
changed here, a setpoint for example, holds for this power flow only.

## Step 3: Solving the power flow

```@example init
pfs = solve_powerflow(nw; pfnw, pfs0)
```

[`solve_powerflow`](@ref) solves the static network. After that, components may switch modes:
a unit at its reactive power limit gives up the voltage, a tap changer steps. The network is
solved again until no component wants a change. The presets in this example have no limits,
so a single solve is enough.

The result is an [`NWState`](@extref NetworkDynamics.NWState) of the *power flow* network —
the same kind of object a simulation works with, so all of the usual symbolic indexing
applies. [`show_powerflow`](@ref) collects the four classical quantities per bus into a table:

```@example init
show_powerflow(pfs)
```

The generator bus holds the 1.02 pu we prescribed and exports 0.8 pu; the slack takes up the
remainder including the losses. Individual values are reachable by name, observables such as
the voltage magnitude included:

```@example init
pfs[VIndex(2, :busbar₊u_mag)]
```

## [Step 4: Initializing the components](@id component-init-core)

[`initialize_from_pf`](@ref) takes the power flow solution over to the dynamic network. It
hands over the voltage and the current at every bus and line end. Where a component is its own
power flow model, like the line here, its states and parameters go over too (see `carryover`
in the docstring). Then it initializes every component on its own around those values.

Take a single bus. Its model is an input-output system

```math
\begin{aligned}
M\,\frac{\mathrm{d}}{\mathrm{d}t}x &= f(x, i, p)\\
u &= g(x, p)
\end{aligned}
```

Now fix the terminal quantities to the power flow values and demand that nothing moves:

```math
\begin{aligned}
\textcolor{red}{0} &= f(x, \textcolor{red}{i}, p)\\
\textcolor{red}{u} &= g(x, p)
\end{aligned}
```

Red is known. That leaves ``\mathrm{dim}(x) + 2`` equations, and a component is initializable
when it has exactly that many unknowns. Which symbols count as unknown is decided per symbol
by its [metadata](@extref NetworkDynamics Metadata):

- a symbol with a **`default`** is **fixed** — it keeps that value,
- a symbol with only a **`guess`** is **free** — it is solved for, starting from the guess.

This problem is NetworkDynamics' [Single Component Initialization](@extref
Single-Component-Initialization), where it is described in full.

Both states *and* parameters take part. That is the key idea of the whole process: a
controller setpoint with no default is not a missing input, it is an unknown to be
**back-computed** from the operating point. Library models are built this way — in the
printout below, `=` marks a default and `≈` a guess:

```@example init
genbus
```

Two states and two parameters carry only a guess: `machine₊ω`, `machine₊θ`, `machine₊Pm`,
`machine₊V`. Four unknowns for ``2 + 2`` equations — exactly determined.

The terminal voltages and currents carry only guesses. The power flow values pin them for the
initialization and show up as `Additional defaults` in the log below. With `subverbose=true`
the initialization reports what it did per component:

```@example init
s0 = initialize_from_pf(nw; pfs, subverbose=true)
nothing # hide
```

Read the log per component:

- **`VIndex(1)`** (the slack) — *"No free variables!"*. Everything was already fixed by
  defaults, so there was nothing to solve; the residual only confirms that the power flow
  values are consistent with the model.
- **`VIndex(2)`** (the machine) — *"fully constrained"*: four unknowns, four equations, solved
  to machine precision.
- **`EIndex(1)`** (the line) — no free variables either, but note the `InitFormulas set`
  entry: this is where the line ends pick up their voltage bases from the buses they are
  attached to.

And these are the values that came out — the same symbolic indexing as before, now on the
initialized state of the *dynamic* network:

```@example init
(; Pm = s0[VIndex(2, :machine₊Pm)],
   V  = s0[VIndex(2, :machine₊V)],
   θ  = s0[VIndex(2, :machine₊θ)])
```

The mechanical power had to match the 0.8 pu the power flow assigned to the bus, the internal
voltage magnitude had to match the 1.02 pu terminal voltage, and the rotor angle came out of
the bus voltage angle. None of the three was ever specified by hand.

!!! note "Component by component, not all at once"
    Every component is initialized on its own, which keeps the nonlinear problems small and
    makes failures local: an error message names the one component that could not be solved.
    Afterwards the residual of the *complete* network is checked, which is what the closing
    `Initialized network with residual …` line reports.

## All steps in one call

The keywords of [`initialize_from_pf`](@ref) default to the steps above, each one fed by the
one before. Without any of them it runs the whole chain:

```julia
s0 = initialize_from_pf(nw)
```

Pass `pfnw`, `pfs0` or `pfs` to replace a step with your own result. Passing `pfs` skips the
power flow, which is how one solution initializes several dynamic networks.

## Using the result

`s0` is an `NWState` of the dynamic network, which is all you need to start simulating:

```@example init
using OrdinaryDiffEqRosenbrock
prob = ODEProblem(nw, s0, (0, 1.0))
sol = solve(prob, Rodas5P())
sol.retcode
```

Nothing happens over that second, which is the point: a steady state stays where it is until
something disturbs it.

!!! tip "Mutating and non-mutating initialization"
    [`initialize_from_pf`](@ref) only returns the state and leaves `nw` untouched. The mutating
    [`initialize_from_pf!`](@ref) also stores the result in every component, so `NWState(nw)`
    returns the initialized state and tools that look at a single component, like
    [`dump_initial_state`](@extref NetworkDynamics.dump_initial_state), see it too. The
    defaults and guesses of the components stay as they were, so the next power flow still
    starts from the model as you set it up.

## When initialization fails

The two steps fail in recognizably different ways.

**The power flow does not converge.** Then no dynamic component is even attempted. Usually
the setpoints are infeasible (too much load for the network, a voltage that cannot be held)
or the flat start is too far from the solution; a better start goes into `pfs0`. If the
components keep switching modes without coming to an end, [`solve_powerflow`](@ref) throws a
[`PFSwitchingError`](@ref) which carries the last solution.

**A component cannot be initialized.** The log names it and the message says what went wrong:

- *"Initialization problem is underconstrained (N vars for M equations, structural rank R)"* —
  the component has more unknowns than the power flow values determine. Typical for a bus
  carrying several injectors: nothing tells the solver how the power splits between them. This
  is a property of the model, and the fix belongs in the model — see
  [Advanced Component Initialization](@ref).
- *the residual is too large* — a solution was found but it is not a steady state. Often the
  operating point is not one the model can actually hold (a limiter is active, a setpoint is
  outside its range), or the solver converged to a different root than intended. Inspect the
  component with [`dump_initial_state`](@extref NetworkDynamics.dump_initial_state) and give
  the free symbols better guesses.

!!! tip "Handing a failed initialization to an LLM"
    LLMs are good at finding initialization problems in user-defined models, provided they get
    everything the solver saw. Let's provoke such a problem on purpose by pinning
    `machine₊V = 1.0`, which takes the symbol out of the set of free variables:
    ```@example init
    set_default!(nw[VIndex(2)], :machine₊V, 1.0)
    try#hide
    initialize_from_pf(nw)
    @assert false "Expected to throw"#hide
    catch e#hide
    e isa AssertionError && rethrow()#hide
    showerror(stdout, e)#hide
    end#hide
    ```
    Initialization fails, and the error already reports the residual of every model equation.
    To inspect the failed state instead of just the error, run it again with the tolerance
    checks disabled — the log then also shows that the problem became overconstrained, three
    unknowns for four equations. This time we use the mutating [`initialize_from_pf!`](@ref),
    which also stores the result in the components:
    ```@example init
    initialize_from_pf!(nw; tol=Inf, nwtol=Inf, subverbose=[VIndex(2)])
    nothing # hide
    ```
    The defaults and guesses of `nw[VIndex(2)]` stay as they were, but the component now knows
    its initialized state. Let's dump the residual together with the full equations:
    ```@example init
    comp = nw[VIndex(2)]
    init_residual(comp; verbose=true)
    println("Full Equations")
    println.(comp.metadata[:full_equations])
    println("Full Output Equations")
    println.(comp.metadata[:full_outputeqs])
    nothing #hide
    ```
    Output like this becomes unreadable for a human very quickly, but it is exactly what an LLM
    needs to spot a modeling error. The last piece is the full initial state:
    ```@example init
    dump_initial_state(comp; obs=false)
    nothing # hide
    ```
    Hand all of it over together — equations, residuals and state — and describe the operating
    point you expected. That is usually enough to identify the equation that cannot be
    satisfied.

For everything that needs more than a better guess, continue with
[Advanced Component Initialization](@ref).
