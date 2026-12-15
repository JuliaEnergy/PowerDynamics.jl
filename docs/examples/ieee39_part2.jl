#=
# [IEEE39 Bus Tutorial - Part II: Initialization](@id ieee39-part2)

This tutorial can be downloaded as a normal Julia script [here](@__NAME__.jl). #md

This is the second part of a four-part tutorial series for the IEEE 39-bus test system:

- **Part I: Model Creation** - Build the network structure with buses, lines, and components
- **Part II: Initialization** (this tutorial) - Perform power flow calculations and dynamic initialization
- **Part III: Dynamic Simulation** - Run time-domain simulations and analyze system behavior
- **Part IV: Advanced Modeling & Parameter Optimization** - Create custom components and optimize system parameters

Before we can simulate the network, we need a steady state to start from. Finding it happens in
two steps: first a power flow finds the voltages and currents at every bus, then every
component is initialized on its own around that operating point. The concepts behind it are
explained in [Powergrid Initialization](@ref).

As a prerequisite, we load part I of the tutorial, which contains the network model:
=#

using PowerDynamics
EXAMPLEDIR = joinpath(pkgdir(PowerDynamics), "docs", "examples")
include(joinpath(EXAMPLEDIR, "ieee39_part1.jl"))
nw # nw object now available

#=
## Power Flow Models

The power flow runs on a static version of the network. For each bus we declare how it behaves
in the power flow, using the classical bus types:
- [`pfPQ`](@ref): the bus injects a fixed active and reactive power,
- [`pfPV`](@ref): the bus injects a fixed active power and holds its voltage magnitude,
- [`pfSlack`](@ref): the bus holds voltage magnitude and angle and covers whatever power is
  missing.

A simple rule gives every bus its type: a bus with a generator holds its voltage, so it is a PV
bus with the net power injection of the bus, generation minus load. One of the generator buses
is the slack. All other buses are PQ buses. The numbers come from `bus.csv`:
=#
for row in eachrow(bus_df)
    pf_model = if row.bus_type == "Slack"
        pfSlack(V=row.V, δ=0)
    elseif row.has_gen
        pfPV(P=row.P, V=row.V)
    else
        pfPQ(P=row.P, Q=row.Q)
    end
    set_pfmodel!(nw[VIndex(row.bus)], pf_model)
end

#=
[`powerflow_model`](@ref) derives the static network from the dynamic one, using these power
flow models. Lines need no special treatment: a pi-line is a valid power flow model as it is,
so it goes into the power flow network unchanged.
=#
pfnw = powerflow_model(nw)
#=
Bus 30 carries a machine with exciter and governor:
=#
nw[VIndex(30)]
#=
In the power flow network it is a small static model which holds active power and voltage
magnitude:
=#
pfnw[VIndex(30)]
#=
The power flow is a nonlinear problem and needs a point to start from. Every parameter takes
its default and every state its guess, which for the bus voltages is a flat start:
=#
pfs0 = NWState(pfnw; guess=:states)
#=
[`solve_powerflow`](@ref) solves the static network, [`show_powerflow`](@ref) lists the result
bus by bus:
=#
pfs = solve_powerflow(nw; pfnw, pfs0)
nothing #hide #md
#=
```@raw html #md
<details class="admonition is-details"> #md
<summary class="admonition-header">Power flow result</summary> #md
<div class="admonition-body"> #md
``` #md
=#
show_powerflow(pfs)
#=
```@raw html #md
</div></details> #md
``` #md
=#

#=
## Initialization of the Dynamic Components

Now every component is initialized on its own. For a bus this means finding a **steady state**
of its dynamics that fits the voltage and current the power flow found at its terminal. With
the equations of a bus model (recall from [Modeling Concepts](@ref))
```math
\begin{aligned}
M_{\mathrm v}\,\frac{\mathrm{d}}{\mathrm{d}t}x_{\mathrm v} = \textcolor{red}{0} &= f^{\mathrm v}\left(x^{\mathrm v}, \textcolor{red}{\sum_k\begin{bmatrix}i^k_r\\ i^k_i\end{bmatrix}}, p_{\mathrm v}, t\right)\\
\textcolor{red}{\begin{bmatrix}u_r\\ u_i\end{bmatrix}} &= g^{\mathrm v}(x^\mathrm{v},p_{\mathrm v}, t)
\end{aligned}
```
the red symbols are fixed, either by the power flow or by the steady state condition
$\dot{x}=0$. This leaves $\mathrm{dim}(x) + \mathrm{dim}(u)$ equations, so we can solve for as
many unknowns.

The unknowns can be states or parameters. A symbol with a `default` is fixed, a symbol with
only a `guess` is free. For bus 30, all states and two parameters are free:
=#
dump_initial_state(nw[VIndex(30)]; obs=false)
#=
The two free parameters are the reference voltage of the exciter and the power setpoint of the
governor. They are not given by hand but computed back from the operating point.

!!! tip "Pinning more than the interface"
    In practice it is common to know more about a component than its terminal values. An
    initialization formula computes an internal value from the interface values, for example
    the voltage setpoint of a load from the bus voltage. This fixes a symbol that would
    otherwise be free. [Advanced Component Initialization](@ref) shows how.

[`initialize_from_pf`](@ref) hands the power flow solution to the dynamic network and
initializes all components:
=#
s0_naive = initialize_from_pf(nw; pfs, verbose=false)
let (path, io) = mktemp() #hide #md
    redirect_stdio(stdout=io, stderr=io) do #hide #md
        Base.CoreLogging.with_logger(Base.CoreLogging.SimpleLogger(io)) do #hide #md
            initialize_from_pf(nw; pfs, verbose=false) #hide #md
        end #hide #md
    end #hide #md
    close(io) #hide #md
    ## ND counts the equations of buses 31 and 39 as 10 for 9 unknowns, but two of them are #hide #md
    ## trivial, so it does not see that the split is undetermined. Once it warns, the text #hide #md
    ## below has to show that warning. #hide #md
    isempty(read(path, String)) || error("init of buses 31/39 is no longer silent, update the text") #hide #md
end #hide #md
nothing #hide #md
#=
The initialization converges, but look at bus 39. It carries a generator and a load, and the
load does not draw its nominal power `ZIPLoad₊Pset`:
=#
isapprox(s0_naive.v[39, :ZIPLoad₊P], s0_naive.v[39, :ZIPLoad₊Pset]; rtol=0.05) && error("bus 39 split looks right, update the text") #hide #md
s0_naive.v(39, r"^(busbar₊P|ZIPLoad₊P|ZIPLoad₊Pset|ZIPLoad₊Vset)$")
#=
The power flow only fixes the voltage and the current at the terminal of the bus. How that
current splits between machine and load is not fixed by anything:

```asciiart
              bus
               ┃              ?    ┌─────────┐
               ┠───────────────────┤ Machine │
      u, i     ┃                   └─────────┘
╶──────●───────┨
 to the lines  ┃              ?    ┌─────────┐
               ┠───────────────────┤  Load   │
               ┃                   └─────────┘
```

The torque setpoint of the machine and the voltage setpoint `ZIPLoad₊Vset` of the load trade
off against each other without changing anything at the terminal of the bus. The solver picks
one of infinitely many solutions, here one where the load sits at an absurd voltage setpoint.
The same holds for the slack bus 31, which carries a controlled machine and a load.

## One Power Flow Model per Injector

Instead of a power flow model for the whole bus, we give each injector its own. The load draws
its nominal power, and the generator covers the rest of the net injection of the bus. The power
flow then solves for the voltage and current at the terminal of every injector, so the
initialization knows how the power splits:

```asciiart
              bus
               ┃             u, i  ┌─────────┐
               ┠──────────────●────┤ Machine │
      u, i     ┃                   └─────────┘
╶──────●───────┨
 to the lines  ┃             u, i  ┌─────────┐
               ┠──────────────●────┤  Load   │
               ┃                   └─────────┘
```

We go over all buses again with the rule from above and one new case in front: a bus with
generator and load gets one power flow model per injector, given as a vector of pairs from the
name of the injector to its model.
=#
for row in eachrow(bus_df)
    pf_model = if row.has_gen && row.has_load
        load = only(eachrow(load_df[load_df.bus .== row.bus, :]))
        gen_name = (row.has_avr || row.has_gov) ? :ctrld_gen : :machine
        gen_pf = row.bus_type == "Slack" ? pfSlack(V=row.V, δ=0) : pfPV(P=row.P - load.Pset, V=row.V)
        [gen_name => gen_pf, :ZIPLoad => pfPQ(P=load.Pset, Q=load.Qset)]
    elseif row.bus_type == "Slack"
        pfSlack(V=row.V, δ=0)
    elseif row.has_gen
        pfPV(P=row.P, V=row.V)
    else
        pfPQ(P=row.P, Q=row.Q)
    end
    set_pfmodel!(nw[VIndex(row.bus)], pf_model)
end
#=
In the power flow network, the machine of bus 39 is now a PV unit and the load a PQ unit, while
the bus around them stays the same:
=#
powerflow_model(nw)[VIndex(39)]

#=
## Initialization of the Full Network

So far we went through the steps one by one. [`initialize_from_pf!`](@ref) does all of them in
one call: it builds the power flow model, solves it and initializes every component. We use the
mutating version, which stores the result in the components; Part III starts its simulation
from there. With `subverbose` we follow the initialization of bus 39 in detail:
=#
init_log_path, init_log_io = mktemp() #hide #md
## one expression: Documenter captures the output of each expression separately #hide #md
redirect_stdout(init_log_io) do #hide #md
global s0 #hide #md
s0 = initialize_from_pf!(nw; verbose=false, subverbose=[VIndex(39)])
end #hide #md
close(init_log_io) #hide #md
## show only the blocks where the power flow values enter #hide #md
init_blocks = split(read(init_log_path, String), r"\n(?= - )") #hide #md
init_blocks = filter(b -> occursin(r"Additional defaults|Constrain observable defaults", b), init_blocks) #hide #md
length(init_blocks) == 2 || error("subverbose output of bus 39 changed, update the excerpt") #hide #md
println("...\n", join(strip.(init_blocks, '\n'), "\n...\n"), "\n...") #hide #md
nothing #hide #md
#=
The power flow hands over more than the voltage and current at the terminal of the bus: it
also gives the terminal currents of machine and load. Those are observables of the bus model,
so they do not fix a symbol directly. Instead, they enter the initialization as additional
equations, which pin down how the power splits. Now the load draws its nominal power:
=#
s0.v(39, r"^(ZIPLoad₊P|ZIPLoad₊Pset|ZIPLoad₊Vset)$")

#=
## Voltage Bases of the Lines

Initialization is also where the lines learn their voltage bases. In [Part I](@ref
ieee39-part1) we set `busbar₊Vbase` on every bus from `bus.csv`, but we never touched the
lines. A `LineEnd` does not carry a value of its own: it declares that its `Vbase` is
inherited from the bus on that side of the line, and the inheritance is resolved here, when
the line is initialized in the context of its neighbours.

The effect is easiest to see on a transformer, whose two ends sit at genuinely different
voltage levels — branch 41 connects the 345 kV grid (bus 25) to a 16.5 kV generator bus (37).
Lets check the voltage bases for both ends of that line:
=#
s0.e(25=>37, r"Vbase$")
#=
To cross check, lets check the voltage base of the two buses themselves:
=#
s0.v([25,37], :busbar₊Vbase)

#=
Only the SI observables depend on this — the dynamics are formulated in per unit throughout —
but it means `u_kV`, `P_MW` and friends report the right numbers on both sides without anyone
having to keep a table of line voltage levels in sync with the buses.
=#
