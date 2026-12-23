using PowerDynamics
using PowerDynamics: PowerflowSpec, Refδ, HoldP, HoldQ, RefV, SharedV, QVDroop, pf_overrides, canonicalize_overrides
using PowerDynamics.Library: PiLine, PQConstraint, StaticShunt, ConstantYLoad
using PowerDynamics.Library: SlackAlgebraic, SlackDifferential, VariableFrequencySlack, UrUiConstraint, VδConstraint
# back with the PDL merge, see the commented testsets
# using PowerDynamicsLibrary: OLTCTransformer, SwitchedShunt, GENCLS
using NetworkDynamics
using Graphs: ne
using ModelingToolkitBase: System, Equation, @parameters, @variables, @named, connect, get_eqs,
                           setmetadata, t_nounits as t, D_nounits as Dt
using Test

# Most grids here sit on a triangle of three buses. The units of a bus are either named
# injectors of its MTKBus or satellites of a hub, and the tests which run in both layouts check
# the same things on each.

line(src, dst) = compile_line(MTKLine(PiLine(; R=0.01, X=0.1, name=:pi)); src, dst)
triangle() = [line(1, 2), line(1, 3), line(2, 3)]

function plain_bus(i, spec)
    vm = compile_bus(MTKBus(); vidx=i, name=Symbol(:bus, i))
    set_pfmodel!(vm, spec)
    vm
end

# the dynamic model of a satellite is irrelevant here, only its orientation matters
function satellite(i, spec)
    dummy = PQConstraint(; P=0, Q=0, name=:dummy)
    vm = compile_bus(MTKBus(dummy); current_source=true, vidx=i, name=Symbol(:sat, i))
    set_pfmodel!(vm, spec)
    vm
end

# build triangle network with three hubs
# and then [1 => spec, 1 => spec, 2 => spec] specs to attach to those as sattelites
function hub_network(specs; hubs=[compile_bus(MTKBus(); vidx=i, name=Symbol(:hub, i)) for i in 1:3])
    vms = copy(hubs)
    ems = triangle()
    for (hubidx, spec) in specs
        i = length(vms) + 1
        push!(vms, satellite(i, spec))
        loopback = LoopbackConnection(; potential=[:u_r, :u_i], flow=[:i_r, :i_i], src=i, dst=hubidx)
        push!(ems, loopback)
    end
    Network(vms, ems)
end

# A grid on the triangle, given per bus as a list of injectors: `name => spec` is a unit,
# `name => System` an injector without spec. The units become named injectors of their bus
# (:onbus) or satellites of a hub (:satellite); either way the buses are 1:3. Returns the
# network and where each unit sits.
function build(layout, buses)
    units = Dict{Symbol,VIndex}()
    if layout == :onbus
        vms = map(enumerate(buses)) do (i, injs)
            # placholder dynamics, either actual supplied system or PQConstraint
            systems = [inj isa System ? inj : PQConstraint(; P=0, Q=0, name) for (name, inj) in injs]
            vm = compile_bus(MTKBus(systems...); vidx=i, name=Symbol(:bus, i))
            specs = [name => inj for (name, inj) in injs if inj isa PowerflowSpec]
            isempty(specs) || set_pfmodel!(vm, specs)
            for (name, _) in specs
                units[name] = VIndex(i, name)
            end
            vm
        end
        nw = Network(vms, triangle())
    elseif layout == :satellite
        hubs = map(enumerate(buses)) do (i, injs)
            systems = [inj for (_, inj) in injs if inj isa System]
            compile_bus(MTKBus(systems...); vidx=i, name=Symbol(:hub, i))
        end
        sats = [(i, name, inj) for (i, injs) in enumerate(buses) for (name, inj) in injs if inj isa PowerflowSpec]
        nw = hub_network([i => spec for (i, _, spec) in sats]; hubs)
        for (k, (_, name, _)) in enumerate(sats)
            units[name] = VIndex(3 + k)
        end
    else
        error("There is no layout $layout.")
    end
    nw, units
end
LAYOUTS = (:satellite, :onbus)

# the symbol `s` of a unit: `Qmax` on a satellite or plain bus, `g1₊Qmax` on a bus
at(u::VIndex, s) = VIndex(u.compidx, isnothing(u.subidx) ? s : Symbol(u.subidx, :₊, s))
hasparam(pfnw, idx::VIndex) = idx.subidx in psym(pfnw[VIndex(idx.compidx)])
injection(pfs, u::VIndex) = pfs[at(u, :Pinj)] + im * pfs[at(u, :Qinj)]
voltages(pfs, idxs=1:3) = [pfs.v[i, :busbar₊u_r] + im * pfs.v[i, :busbar₊u_i] for i in idxs]

# the solution with one unit per bus, what a cluster collapses to
function collapsed(; P2=0.5)
    vms = [plain_bus(1, pfSlack(V=1.02)), plain_bus(2, pfPV(P=P2, V=1.01)), plain_bus(3, pfPQ(P=-0.8, Q=-0.2))]
    solve_powerflow(Network(vms, triangle()); verbose=false)
end

# an injector which generates a pf callback and a guess formula, like a switched shunt
nostep(pfs, idx, ctx) = []
function generate!(cf, ns)
    add_pfcallback!(cf, nostep)
    out = Symbol(ns, "₊terminal₊i_r")
    add_guessformula!(cf, GuessFormula((o, u) -> (o[out] = 0.0), [out], Symbol[]))
end
tagged(name) = setmetadata(PQConstraint(; P=0, Q=0, name), ComponentPostprocessing, generate!)
pfcallbacks(vm) = has_pfcallback(vm) ? get_pfcallbacks(vm) : []
guessed(vm) = has_guessformula(vm) ? reduce(vcat, [f.outsym for f in get_guessformulas(vm)]) : Symbol[]


# ======================================================================== A. declaring

@testset "declarations which are rejected" begin
    @test_throws "strictly ascending" pfPV(P=0.2, V=1, capability=[(0.5, 0, 1), (0.5, 0, 1)])
    @test_throws "(P, Qmin, Qmax)" pfPV(P=0.2, V=1, capability=[(0.0, 0), (1.0, 0)])
    @test_throws "cannot declare" pfPV(P=0.2, V=1, Pshare=nothing, δ=0)
    @test_throws "not :lvside" pfPV(P=0.2, V=1, target=:lvside)
    @test_throws "points into one" pfPV(P=0.2, V=1, target=VIndex(2, :gen))

    # specs on injectors by name
    bus = compile_bus(MTKBus(PQConstraint(; P=0, Q=0, name=:gen), PQConstraint(; P=0, Q=0, name=:load)); vidx=1, name=:bus1)
    @test_throws "has no injector machine" set_pfmodel!(bus, :machine => pfSlack(V=1.02))
    @test_throws "has no injector busbar" set_pfmodel!(bus, :busbar => pfSlack(V=1.02))
    @test_throws "has to carry the name" set_pfmodel!(bus, :load => PQConstraint(; P=0, Q=0, name=:other))
    @variables y(t)
    @test_throws "is no injector model" set_pfmodel!(bus, :load => System(Equation[], t, [y], []; name=:load))
end


# ======================================================================== B. lowering diagnostics

@testset "declarations which cannot be lowered" begin
    lower(specs) = powerflow_model(hub_network(specs))
    # different setpoints on one bus only change where the setpoint starts: the first unit of a
    # group, or the reference
    pfnw = @test_logs (:warn, r"different voltages") lower([1 => pfSlack(V=1), 2 => pfPV(P=0.2, V=1.01), 2 => pfPV(P=0.2, V=1.02)])
    @test NWState(pfnw).p.v[2, :vctrl₊V] == 1.01
    @test_logs (:warn, r"held at 1\b") lower([1 => pfSlack(V=1), 1 => pfPV(P=0.2, V=1.01)])
    pfnw = @test_logs (:warn, r"different angles") lower([1 => pfPV(P=0.3, V=1.02, δ=0), 1 => pfPV(P=0.2, V=1.02, δ=0.1)])
    @test NWState(pfnw).p.v[1, :δctrl₊δ] == 0
    @test_logs (:warn, r"2 angle references") (:warn, r"all fix the voltage of the same bus") lower([1 => pfSlack(V=1), 1 => PowerflowSpec(Refδ(), RefV(V=1))])
    @test_logs (:warn, r"2 angle references") lower([1 => pfSlack(V=1), 2 => pfSlack(V=1)])
    @test_logs powerflow_model(hub_network([1 => pfSlack(V=1), 2 => pfSlack(V=1)]); warn=false)

    # the distributed slack
    @test_throws "only one bus can fix the angle" lower([1 => pfPV(P=0.3, V=1.02, δ=0), 2 => pfPV(P=0.2, V=1.01, δ=0.1)])
    @test_logs (:warn, r"δ of VIndex\(5\) is dropped") lower([1 => pfSlack(V=1.02), 2 => pfPV(P=0.2, V=1.01, δ=0),
                                                             3 => pfPQ(P=-0.8, Q=-0.2)])

    # two islands: a slack in each is fine, a distributed slack is not
    islands(a, b) = Network([plain_bus(1, a), plain_bus(2, pfPQ(P=-0.1, Q=0)),
                             plain_bus(3, b), plain_bus(4, pfPQ(P=-0.1, Q=0))],
                            [line(1, 2), line(3, 4)])
    @test powerflow_model(islands(pfSlack(V=1), pfSlack(V=1)); warn=false) isa Network
    distributed = islands(pfPV(P=0.1, V=1, δ=0), pfPV(P=0.1, V=1))
    @test_throws "several islands" powerflow_model(distributed; warn=false)

    # nobody taking the mismatch is caught before the solve
    nw, u = build(:satellite, [[:a => pfPV(P=0.3, V=1.02, δ=0)], [:b => pfPV(P=0.2, V=1.01)], [:ld => pfPQ(P=-0.8, Q=-0.2)]])
    pfnw = powerflow_model(nw)
    pfs0 = NWState(pfnw)
    pfs0[at(u[:a], :Pshare)] = 0
    pfs0[at(u[:b], :Pshare)] = 0
    @test_throws "every Pshare is zero" solve_powerflow(nw; pfnw, pfs0, verbose=false)
end


# ======================================================================== C. results

@testset "plain buses" begin
    nw = Network([plain_bus(1, pfSlack(V=1.02)),
                  plain_bus(2, pfPV(P=0.5, V=1.01)),
                  plain_bus(3, pfPQ(P=-0.8, Q=-0.2))], triangle())
    pfs = solve_powerflow(nw; verbose=false)
    @test pfs.v[1, :busbar₊u_mag] ≈ 1.02
    @test pfs.v[1, :busbar₊u_arg] ≈ 0 atol=1e-12
    @test pfs.v[2, :busbar₊u_mag] ≈ 1.01
    @test pfs.v[2, :busbar₊P] ≈ 0.5
    @test pfs.v[3, :busbar₊P] + im * pfs.v[3, :busbar₊Q] ≈ -0.8 - 0.2im

    # an angle reference with fixed reactive power
    nw = Network([plain_bus(1, PowerflowSpec(Refδ(), HoldQ(Q=0.1))),
                  plain_bus(2, pfPV(P=0.5, V=1.01)),
                  plain_bus(3, pfPQ(P=-0.8, Q=-0.2))], triangle())
    pfs = solve_powerflow(nw; verbose=false)
    @test pfs.v[1, :busbar₊u_arg] ≈ 0 atol=1e-12
    @test pfs.v[1, :busbar₊Q] ≈ 0.1
    @test pfs.v[2, :busbar₊u_mag] ≈ 1.01
    @test pfs.v[2, :busbar₊P] ≈ 0.5

    # a distributed slack, the control sits on the bus next to the unit
    nw = Network([plain_bus(1, pfPV(P=0.3, V=1.02, δ=0)),
                  plain_bus(2, pfPV(P=0.5, V=1.01, Pshare=1.5)),
                  plain_bus(3, pfPQ(P=-0.8, Q=-0.2))], triangle())
    pfs = solve_powerflow(nw; verbose=false)
    Δ = pfs.v[1, :δctrl₊ΔP]
    @test !isapprox(Δ, 0; atol=1e-4)
    @test pfs.v[1, :busbar₊P] ≈ 0.3 + Δ
    @test pfs.v[2, :busbar₊P] ≈ 0.5 + 1.5Δ
    @test pfs.v[1, :busbar₊u_arg] ≈ 0 atol=1e-12
end

@testset "mixed with explicit powerflow models" begin
    # a slack of one's own, which the lowering only sees when it is marked
    function own_slack(; name)
        @named terminal = Terminal()
        params = @parameters V=1.02 δ=0
        eqs = [terminal.u_r ~ V*cos(δ), terminal.u_i ~ V*sin(δ)]
        System(eqs, t, [], params; name, systems=[terminal])
    end
    grid(slackbus) = Network([slackbus, plain_bus(2, pfPV(P=0.5, V=1.01)), plain_bus(3, pfPQ(P=-0.8, Q=-0.2))], triangle())
    unmarked = compile_bus(MTKBus(own_slack(; name=:own)); vidx=1, name=:bus1)
    @test_throws "declare_angle_reference" powerflow_model(grid(unmarked))
    @test_throws "neither an injector nor a bus model" declare_angle_reference(Terminal(; name=:t))

    # marked as injector, or as a whole vertex
    slackbus() = compile_bus(MTKBus(declare_angle_reference(own_slack(; name=:own))); vidx=1, name=:bus1)
    vertex = declare_angle_reference!(compile_bus(MTKBus(own_slack(; name=:own)); vidx=1, name=:bus1))
    for hand in (grid(slackbus()), grid(vertex))
        pfnw = @test_logs powerflow_model(hand)
        @test !(:δctrl₊δ in psym(pfnw[VIndex(2)]))
        # the mark is copied into the powerflow network
        @test_logs powerflow_model(pfnw)
        pfs = solve_powerflow(hand; pfnw, verbose=false)
        @test voltages(pfs) ≈ voltages(collapsed()) atol=1e-10
    end

    # hubs whose equations are their own powerflow model, a voltage group on the hub between them
    loadhub = compile_bus(MTKBus(PQConstraint(; P=-0.8, Q=-0.2, name=:load)); vidx=3, name=:hub3)
    hubs = [slackbus(), compile_bus(MTKBus(); vidx=2, name=:hub2), loadhub]
    nw = hub_network([2 => pfPV(P=0.2, V=1.01), 2 => pfPV(P=0.3, V=1.01)]; hubs)
    pfs = solve_powerflow(nw; verbose=false)
    @test voltages(pfs) ≈ voltages(collapsed()) atol=1e-10
end

@testset "slack models of the library fix the angle" begin
    grid(slackbus) = Network([slackbus, plain_bus(2, pfPV(P=0.5, V=1.01)), plain_bus(3, pfPQ(P=-0.8, Q=-0.2))], triangle())

    algebraic = compile_bus(SlackAlgebraic(; name=:slack); vidx=1)
    injector = compile_bus(MTKBus(UrUiConstraint(; name=:c)); vidx=1, c₊u_r=1, c₊u_i=0)
    variable = compile_bus(VariableFrequencySlack(; name=:slack); vidx=1, V=1)
    for slackbus in (algebraic, injector, variable)
        @test PowerDynamics.fixes_angle(slackbus)
        @test PowerDynamics.fixes_voltage(slackbus)
        nw = grid(slackbus)
        @test_logs powerflow_model(nw)
        pfs = solve_powerflow(nw; verbose=false)
        @test pfs.v[1, :busbar₊u_mag] ≈ 1
    end

    # a slack injector as replacement
    replaced = compile_bus(MTKBus(PQConstraint(; P=0, Q=0, name=:x)); vidx=1)
    set_pfmodel!(replaced, :x => VδConstraint(; V=1, δ=0, name=:x))
    @test_logs powerflow_model(grid(replaced))

    # a slack injector which is replaced does not count
    swapped = compile_bus(MTKBus(UrUiConstraint(; name=:c)); vidx=1, c₊u_r=1, c₊u_i=0)
    set_pfmodel!(swapped, :c => pfPQ(P=0.5, Q=0))
    nw = Network([swapped, plain_bus(2, pfSlack(V=1.01)), plain_bus(3, pfPQ(P=-0.8, Q=-0.2))], triangle())
    @test_logs powerflow_model(nw)

    # its voltage is free in the powerflow, so it does not count
    differential = compile_bus(SlackDifferential(; name=:slack); vidx=1)
    @test !PowerDynamics.fixes_angle(differential)
    @test_logs (:warn, r"SlackDifferential") @test_throws "Nothing fixes the angle" powerflow_model(grid(differential))
    @test !PowerDynamics.fixes_angle(plain_bus(1, pfSlack(V=1)))

    second = compile_bus(SlackAlgebraic(; name=:slack); vidx=3)
    nw = Network([algebraic, plain_bus(2, pfPV(P=0.5, V=1.01)), second], triangle())
    @test_logs (:warn, r"2 angle references") powerflow_model(nw)

    # a declared δ goes, the slack model takes the active power
    nw = Network([algebraic, plain_bus(2, pfPV(P=0.5, V=1.01, δ=0)), plain_bus(3, pfPQ(P=-0.8, Q=-0.2))], triangle())
    pfnw = @test_logs (:warn, r"has a slack") powerflow_model(nw)
    @test !(:δctrl₊δ in psym(pfnw[VIndex(2)]))
end

@testset "models which hold the voltage of their bus, layout $layout" for layout in LAYOUTS
    # a unit next to a slack injector only injects its Q
    slack = VδConstraint(; V=1.02, δ=0, name=:slack)
    nw, units = build(layout, [[:slack => slack, :gen => pfPV(P=0.2, V=1.05)],
                               [:g2 => pfPV(P=0.3, V=1.01)],
                               [:load => pfPQ(P=-0.8, Q=-0.2)]])
    pfnw = @test_logs powerflow_model(nw)
    @test !hasparam(pfnw, at(units[:gen], :V))
    pfs = solve_powerflow(nw; pfnw, verbose=false)
    @test injection(pfs, units[:gen]) ≈ 0.2
    @test abs(voltages(pfs, 1:1)[1]) ≈ 1.02

    # two references of the voltage on one bus, only noticed if they sit on different vertices
    nw, _ = build(layout, [[:slack => slack, :ref => PowerflowSpec(HoldP(; P=0), RefV(; V=1))],
                           [], [:load => pfPQ(P=-0.8, Q=-0.2)]])
    if layout == :satellite
        @test_logs (:warn, r"all fix the voltage of the same bus") powerflow_model(nw)
    else
        # still ill-posed, it just goes unnoticed
        @test_logs powerflow_model(nw)
    end
end

@testset "marks on a bus as a whole when it is rebuilt" begin
    # fixes the angle and injects no Q, so the voltage of its bus is free
    function angle_ref(; name)
        @named terminal = Terminal()
        eqs = [terminal.u_i ~ 0, terminal.u_i*terminal.i_r - terminal.u_r*terminal.i_i ~ 0]
        System(eqs, t, [], []; name, systems=[terminal])
    end
    load() = PQConstraint(; P=0, Q=0, name=:load)
    onvertex(inj) = declare_angle_reference!(compile_bus(MTKBus(inj, load()); vidx=1, name=:bus1))
    onbus(inj) = compile_bus(declare_angle_reference(MTKBus(inj, load())); vidx=1, name=:bus1)
    oninjector(inj) = compile_bus(MTKBus(declare_angle_reference(inj), load()); vidx=1, name=:bus1)

    # a control is added, the marks stay
    for mark in (onvertex, onbus, oninjector)
        remote = plain_bus(2, pfPV(P=0.5, V=1.01, target=VIndex(1)))
        nw = Network([mark(angle_ref(; name=:ref)), remote, plain_bus(3, pfPQ(P=-0.8, Q=-0.2))], triangle())
        pfnw = @test_logs powerflow_model(nw)
        @test :vctrl₊V in psym(pfnw[VIndex(1)])
        @test PowerDynamics.fixes_angle(pfnw[VIndex(1)])
        pfs = @test_logs solve_powerflow(pfnw; verbose=false)
        @test pfs.v[1, :busbar₊u_mag] ≈ 1.01
    end

    # an injector is replaced, only a mark on an injector stays
    function replaced(mark, specs)
        bus = mark(angle_ref(; name=:ref))
        set_pfmodel!(bus, specs)
        Network([bus, plain_bus(2, pfPV(P=0.5, V=1.01)), plain_bus(3, pfPQ(P=-0.8, Q=-0.2))], triangle())
    end
    newload = [:load => pfPQ(P=-0.1, Q=0)]
    for mark in (onvertex, onbus)
        @test_logs (:warn, r"declare_angle_reference as a whole") @test_throws "Nothing fixes the angle" powerflow_model(replaced(mark, newload))
        # the new injector is a reference itself, nothing is lost
        @test_logs powerflow_model(replaced(mark, [:ref => pfSlack(V=1.02)]))
        # the control of the distributed slack fixes the angle instead
        pfnw = @test_logs powerflow_model(replaced(mark, [:ref => pfPV(P=0.3, V=1.02, δ=0)]))
        pfs = @test_logs solve_powerflow(pfnw; verbose=false)
        @test voltages(pfs, 1:1)[1] ≈ 1.02
    end
    pfnw = @test_logs powerflow_model(replaced(oninjector, newload))
    @test_logs solve_powerflow(pfnw; verbose=false)
    # the marked injector itself is replaced
    @test_throws "Nothing fixes the angle" powerflow_model(replaced(oninjector, [:ref => pfPQ(P=0, Q=0)]))

    # an explicit powerflow model which hosts a control keeps its own marks
    bus = compile_bus(MTKBus(load()); vidx=1, name=:bus1)
    set_pfmodel!(bus, compile_bus(MTKBus(angle_ref(; name=:ref)); vidx=1, name=:explicit) |> declare_angle_reference!)
    remote = plain_bus(2, pfPV(P=0.5, V=1.01, target=VIndex(1)))
    nw = Network([bus, remote, plain_bus(3, pfPQ(P=-0.8, Q=-0.2))], triangle())
    pfnw = @test_logs powerflow_model(nw)
    @test pfnw[VIndex(1)].name == :bus1
    @test :vctrl₊V in psym(pfnw[VIndex(1)])
    @test PowerDynamics.fixes_angle(pfnw[VIndex(1)])

    # the mark of the voltage is dropped just the same, so the bus gets a control
    vbus = compile_bus(MTKBus(PQConstraint(; P=0, Q=0, name=:gen), load()); vidx=2, name=:bus2)
    declare_voltage_reference!(vbus)
    set_pfmodel!(vbus, newload)
    nw = Network([plain_bus(1, pfSlack(V=1.02)), vbus, plain_bus(3, pfPV(P=-0.8, V=1.0, target=VIndex(2)))], triangle())
    pfnw = @test_logs (:warn, r"declare_voltage_reference as a whole") powerflow_model(nw)
    @test :vctrl₊V in psym(pfnw[VIndex(2)])
end

@testset "a unit regulates the voltage of a slack bus" begin
    # the slack holds the voltage, the unit only injects its Q
    algebraic = compile_bus(SlackAlgebraic(; name=:slack); vidx=1)
    nw = Network([algebraic, plain_bus(2, pfPV(P=0.5, V=1.01, target=VIndex(1))), plain_bus(3, pfPQ(P=-0.8, Q=-0.2))], triangle())
    pfnw = @test_logs powerflow_model(nw)
    @test !(:vctrl₊V in psym(pfnw[VIndex(1)]))
    pfs = solve_powerflow(nw; pfnw, verbose=false)
    @test pfs.v[2, :busbar₊Q] ≈ 0 atol=1e-10

    # a model of one's own which holds the voltage only counts when it is marked
    function own_pv(; name)
        @named terminal = Terminal()
        params = @parameters P=0.4 V=1.03
        eqs = [P ~ terminal.u_r*terminal.i_r + terminal.u_i*terminal.i_i,
               V^2 ~ terminal.u_r^2 + terminal.u_i^2]
        System(eqs, t, [], params; name, systems=[terminal])
    end
    pvbus() = compile_bus(MTKBus(own_pv(; name=:pv)); vidx=2, name=:bus2)
    grid(pv) = Network([plain_bus(1, pfSlack(V=1.02)), pv, plain_bus(3, pfPV(P=-0.8, V=1.0, target=VIndex(2)))], triangle())
    pfnw = powerflow_model(grid(pvbus()))
    @test :vctrl₊V in psym(pfnw[VIndex(2)])
    pfnw = powerflow_model(grid(declare_voltage_reference!(pvbus())))
    @test !(:vctrl₊V in psym(pfnw[VIndex(2)]))
    pfs = solve_powerflow(grid(declare_voltage_reference!(pvbus())); verbose=false)
    @test pfs.v[2, :busbar₊u_mag] ≈ 1.03
end

@testset "a powerflow network solves again as it is" begin
    grids = [() -> [plain_bus(1, pfSlack(V=1.02)), plain_bus(2, pfPV(P=0.5, V=1.01)), plain_bus(3, pfPQ(P=-0.8, Q=-0.2))],
             () -> [plain_bus(1, pfPV(P=0.3, V=1.02, δ=0)), plain_bus(2, pfPV(P=0.5, V=1.01)), plain_bus(3, pfPQ(P=-0.8, Q=-0.2))]]
    for grid in grids
        nw = Network(grid(), triangle())
        pfnw = powerflow_model(nw)
        # the compiled Refδ and δControl still fix the angle, so lowering pfnw again does not warn
        @test PowerDynamics.fixes_angle(pfnw[VIndex(1)])
        pfs = @test_logs solve_powerflow(pfnw; verbose=false)
        ref = solve_powerflow(nw; verbose=false)
        @test [pfs.v[i, :busbar₊u_r] for i in 1:3] ≈ [ref.v[i, :busbar₊u_r] for i in 1:3]
        @test [pfs.v[i, :busbar₊u_i] for i in 1:3] ≈ [ref.v[i, :busbar₊u_i] for i in 1:3]
    end

    # the jacobian prototype belongs to the network, solve_powerflow does not add one
    nw = Network(grids[1](), triangle())
    @test !isnothing(powerflow_model(nw; sparse=true).jac_prototype)
    pfnw = powerflow_model(nw)
    @test isnothing(pfnw.jac_prototype)
    @test_logs (:warn, r"sparse=true") solve_powerflow(nw; pfnw, sparse=true, verbose=false)
    @test isnothing(pfnw.jac_prototype)
end

@testset "a loopback edge needs a loopback edge as powerflow model" begin
    lb(src, dst) = LoopbackConnection(; potential=[:u_r, :u_i], flow=[:i_r, :i_i], src, dst)
    function sat_grid()
        hubs = [plain_bus(1, pfSlack(V=1.02)), plain_bus(2, pfPQ(P=0, Q=0)), plain_bus(3, pfPQ(P=0, Q=0))]
        Network([hubs; satellite(4, pfPQ(P=-0.5, Q=-0.1))], [triangle(); lb(4, 2)])
    end
    nw = sat_grid()
    @test powerflow_model(nw) isa Network
    loopidx = only(i for i in 1:ne(nw) if NetworkDynamics.is_loopback(nw, i))
    @test_logs (:warn, r"same input/output") set_pfmodel!(nw[EIndex(loopidx)], line(4, 2))
    @test_throws "LoopbackConnection" powerflow_model(nw)

    nw = sat_grid()
    lineidx = findfirst(i -> !NetworkDynamics.is_loopback(nw, i), 1:ne(nw))
    @test_logs (:warn, r"same input/output") set_pfmodel!(nw[EIndex(lineidx)], lb(1, 2))
    @test_throws "LoopbackConnection" powerflow_model(nw)
end

@testset "the same grid in every layout" begin
    # bus 2 carries a load next to the regulators, which a PV bus cannot express on its own
    grid = [[:slack => pfSlack(V=1.02)],
            [:g1 => pfPV(P=0.2, V=1.01), :g2 => pfPV(P=0.3, V=1.01, Qshare=2), :ld => pfPQ(P=-0.1, Q=-0.05)],
            [:load => pfPQ(P=-0.8, Q=-0.2)]]
    results = map(LAYOUTS) do layout
        nw, u = build(layout, grid)
        pfs = solve_powerflow(nw; verbose=false)
        @test voltages(pfs) ≈ voltages(collapsed(; P2=0.4)) atol=1e-10
        @test injection(pfs, u[:load]) ≈ -0.8 - 0.2im
        @test imag(injection(pfs, u[:g2])) ≈ 2 * imag(injection(pfs, u[:g1]))
        (; pfs, u)
    end
    sats, onbus = results
    @test injection(onbus.pfs, onbus.u[:g1]) ≈ injection(sats.pfs, sats.u[:g1]) atol=1e-10
    @test injection(onbus.pfs, onbus.u[:slack]) ≈ injection(sats.pfs, sats.u[:slack]) atol=1e-10

    # every satellite sees the voltage of its hub
    @test voltages(sats.pfs, 4:8) ≈ voltages(sats.pfs, [1, 2, 2, 2, 3])

    # a unit on a terminal of the hub and satellites form one voltage group
    hub2 = compile_bus(MTKBus(PQConstraint(; P=0, Q=0, name=:g1)); vidx=2, name=:hub2)
    set_pfmodel!(hub2, :g1 => pfPV(P=0.2, V=1.01))
    hubs = [compile_bus(MTKBus(); vidx=1, name=:hub1), hub2, compile_bus(MTKBus(); vidx=3, name=:hub3)]
    mixed = hub_network([1 => pfSlack(V=1.02), 2 => pfPV(P=0.3, V=1.01, Qshare=2),
                         2 => pfPQ(P=-0.1, Q=-0.05), 3 => pfPQ(P=-0.8, Q=-0.2)]; hubs)
    pfnw = powerflow_model(mixed)
    pfs = solve_powerflow(mixed; pfnw, verbose=false)
    @test voltages(pfs) ≈ voltages(sats.pfs) atol=1e-10
    @test pfs.v[2, :g1₊Qinj] ≈ imag(injection(sats.pfs, sats.u[:g1])) atol=1e-10

    # a bus without spec or control is a copy of the vertex of the network, not rebuilt
    @test pfnw[VIndex(3)] !== mixed[VIndex(3)]
    @test pfnw[VIndex(3)].f === mixed[VIndex(3)].f
end

@testset "an angle reference at any angle, layout $layout" for layout in (LAYOUTS..., :plain)
    # the free injection of the reference must not be solved by dividing by u_r or u_i, and an
    # angle outside (-π, π] is just as good
    qchannels = [RefV(V=1.02), HoldQ(Q=0.3), SharedV(V=1.02), QVDroop(Q=0.3, k=5, V=1.02)]
    @testset "$(nameof(typeof(q)))" for q in qchannels
        function anglegrid(δ)
            units = [:ref => PowerflowSpec(Refδ(; δ), q), :g => pfPV(P=0.5, V=1.01), :load => pfPQ(P=-0.8, Q=-0.2)]
            if layout == :plain
                nw = Network([plain_bus(i, spec) for (i, (_, spec)) in enumerate(units)], triangle())
                nw, Dict(name => VIndex(i) for (i, (name, _)) in enumerate(units))
            else
                build(layout, [[unit] for unit in units])
            end
        end
        nw, u = anglegrid(0)
        ref = solve_powerflow(nw; verbose=false)
        for δ in (π/2, π, -π/2, 3π/2, -3π/2)
            nw, u = anglegrid(δ)
            pfs = solve_powerflow(nw; verbose=false)
            @test voltages(pfs) ≈ voltages(ref) .* cis(δ) atol=1e-10
            @test injection(pfs, u[:ref]) ≈ injection(ref, u[:ref]) atol=1e-10
        end
    end
end

@testset "state counts" begin
    # 2 states per bus, +1 per shared control, +1 per free injection on a satellite
    states(pfnw, i) = Set(sym(pfnw[VIndex(i)]))
    u = Set([:busbar₊u_r, :busbar₊u_i])

    # slack, PV and PQ as plain buses
    nw = Network([plain_bus(1, pfSlack(V=1.02)),
                  plain_bus(2, pfPV(P=0.5, V=1.01)),
                  plain_bus(3, pfPQ(P=-0.8, Q=-0.2))], triangle())
    pfnw = powerflow_model(nw)
    @test states(pfnw, 1) == u
    @test states(pfnw, 2) == u
    @test states(pfnw, 3) == u

    # an angle reference with fixed Q, and a droop
    nw = Network([plain_bus(1, PowerflowSpec(Refδ(), HoldQ(Q=0.1))),
                  plain_bus(2, PowerflowSpec(HoldP(P=0.5), QVDroop(Q=0, k=5, V=1.01))),
                  plain_bus(3, pfPQ(P=-0.8, Q=-0.2))], triangle())
    pfnw = powerflow_model(nw)
    @test states(pfnw, 1) == u
    @test states(pfnw, 2) == u

    # the same units as injectors next to loads, and a voltage group on bus 3
    nw, _ = build(:onbus, [[:slack => pfSlack(V=1.02), :ld1 => pfPQ(P=-0.1, Q=0)],
                           [:pv => pfPV(P=0.5, V=1.01), :ld2 => pfPQ(P=-0.1, Q=0)],
                           [:g1 => pfPV(P=0.2, V=1.01), :g2 => pfPV(P=0.2, V=1.01), :ld3 => pfPQ(P=-0.8, Q=-0.2)]])
    pfnw = powerflow_model(nw)
    @test states(pfnw, 1) == u
    @test states(pfnw, 2) == u
    @test states(pfnw, 3) == u ∪ [:vctrl₊ΔQ]

    # a distributed slack, the control sits on bus 1
    nw = Network([plain_bus(1, pfPV(P=0.3, V=1.02, δ=0)),
                  plain_bus(2, pfPV(P=0.5, V=1.01, Pshare=1.5)),
                  plain_bus(3, pfPQ(P=-0.8, Q=-0.2))], triangle())
    pfnw = powerflow_model(nw)
    @test states(pfnw, 1) == u ∪ [:δctrl₊ΔP]
    @test states(pfnw, 2) == u

    # satellites keep their free injections, group members and loads have none
    nw, sat = build(:satellite, [[:slack => pfSlack(V=1.02)],
                                 [:pv => pfPV(P=0.5, V=1.01), :ld => pfPQ(P=-0.1, Q=0)],
                                 [:g1 => pfPV(P=0.2, V=1.01), :g2 => pfPV(P=0.2, V=1.01), :ld3 => pfPQ(P=-0.8, Q=-0.2)]])
    pfnw = powerflow_model(nw)
    @test states(pfnw, 1) == u
    @test states(pfnw, 2) == u
    @test states(pfnw, 3) == u ∪ [:vctrl₊ΔQ]
    @test states(pfnw, sat[:slack].compidx) == Set([:Pinj, :Qinj])
    @test states(pfnw, sat[:pv].compidx) == Set([:Qinj])
    for name in (:ld, :g1, :g2, :ld3)
        @test isempty(states(pfnw, sat[name].compidx))
    end
end

@testset "a satellite with several injectors" begin
    # the grid from above, but g2 shares a satellite with a load which has no spec
    multi = compile_bus(MTKBus(PQConstraint(; P=0, Q=0, name=:g2), PQConstraint(; P=-0.1, Q=-0.05, name=:ld));
                        current_source=true, vidx=4, name=:sat4)
    set_pfmodel!(multi, :g2 => pfPV(P=0.3, V=1.01, Qshare=2))
    hubs = [compile_bus(MTKBus(); vidx=i, name=Symbol(:hub, i)) for i in 1:3]
    sats = [satellite(5, pfSlack(V=1.02)), satellite(6, pfPV(P=0.2, V=1.01)), satellite(7, pfPQ(P=-0.8, Q=-0.2))]
    loopback(i, hub) = LoopbackConnection(; potential=[:u_r, :u_i], flow=[:i_r, :i_i], src=i, dst=hub)
    nw = Network([hubs..., multi, sats...], [triangle()..., loopback(4, 2), loopback(5, 1), loopback(6, 2), loopback(7, 3)])
    g1, g2 = VIndex(6), VIndex(4, :g2)

    # g1 and g2 form a group, its control sits on the hub
    pfnw = powerflow_model(nw)
    @test :vctrl₊V in psym(pfnw[VIndex(2)])
    @test !(:vctrl₊V in psym(pfnw[VIndex(4)]))
    @test hasparam(pfnw, at(g2, :Qshare)) && !hasparam(pfnw, at(g2, :V))

    pfs = solve_powerflow(nw; pfnw, verbose=false)
    @test voltages(pfs) ≈ voltages(collapsed(; P2=0.4)) atol=1e-10
    @test imag(injection(pfs, g2)) ≈ 2 * imag(injection(pfs, g1))
    ref, u = build(:satellite, [[:slack => pfSlack(V=1.02)],
                                [:g1 => pfPV(P=0.2, V=1.01), :g2 => pfPV(P=0.3, V=1.01, Qshare=2), :ld => pfPQ(P=-0.1, Q=-0.05)],
                                [:load => pfPQ(P=-0.8, Q=-0.2)]])
    pfs_ref = solve_powerflow(ref; verbose=false)
    @test injection(pfs, g2) ≈ injection(pfs_ref, u[:g2]) atol=1e-10
end

@testset "voltage group, layout $layout" for layout in LAYOUTS
    grid(g1, g2) = build(layout, [[:slack => pfSlack(V=1.02)], [g1, g2], [:ld => pfPQ(P=-0.8, Q=-0.4)]])
    g1 = :g1 => pfPV(P=0.2, V=1.01, Qshare=1)
    g2 = :g2 => pfPV(P=0.3, V=1.01, Qshare=3)
    nw, u = grid(g1, g2)
    pfnw = powerflow_model(nw)
    pfs = solve_powerflow(nw; pfnw, verbose=false)

    # the bus carries the control with the setpoint and its limiter, the units only their share
    @test :vctrl₊V in psym(pfnw[VIndex(2)])
    @test :vctrl₊ΔQ in sym(pfnw[VIndex(2)])
    @test !hasparam(pfnw, at(u[:g1], :V)) && !hasparam(pfnw, at(u[:g2], :V))
    @test hasparam(pfnw, at(u[:g1], :Qshare)) && hasparam(pfnw, at(u[:g2], :Qshare))
    @test count(has_pfcallback, pfnw.im.vertexm) == 1
    @test length(get_pfcallbacks(pfnw[VIndex(2)])) == 1

    @test pfs.v[2, :busbar₊u_mag] ≈ 1.01
    @test real(injection(pfs, u[:g1])) ≈ 0.2
    @test real(injection(pfs, u[:g2])) ≈ 0.3
    @test imag(injection(pfs, u[:g2])) ≈ 3 * imag(injection(pfs, u[:g1]))

    # Q shifts a unit, the rest is still split by Qshare
    shifted, _ = grid(:g1 => pfPV(P=0.2, V=1.01, Qshare=1, Q=0.1), g2)
    pfs_shifted = solve_powerflow(shifted; verbose=false)
    @test voltages(pfs_shifted) ≈ voltages(pfs) atol=1e-10
    @test imag(injection(pfs_shifted, u[:g2])) ≈ 3 * (imag(injection(pfs_shifted, u[:g1])) - 0.1)

    # the result does not depend on the order of the units
    swapped, us = grid(g2, g1)
    pfs_swapped = solve_powerflow(swapped; verbose=false)
    @test voltages(pfs_swapped) ≈ voltages(pfs) atol=1e-10
    @test injection(pfs_swapped, us[:g1]) ≈ injection(pfs, u[:g1]) atol=1e-10

    # a single regulator is no group: it holds the voltage itself and the bus stays as it is
    alone, ua = build(layout, [[:slack => pfSlack(V=1.02)], [:g1 => pfPV(P=0.2, V=1.01)], [:ld => pfPQ(P=-0.8, Q=-0.4)]])
    pfnw_alone = powerflow_model(alone)
    @test hasparam(pfnw_alone, at(ua[:g1], :V))
    @test !hasparam(pfnw_alone, at(ua[:g1], :Qshare))
    @test !(:vctrl₊V in psym(pfnw_alone[VIndex(2)]))
    pfs_alone = solve_powerflow(alone; pfnw=pfnw_alone, verbose=false)
    @test pfs_alone.v[2, :busbar₊u_mag] ≈ 1.01
end

@testset "voltage group with a target, layout $layout" for layout in LAYOUTS
    busname(i) = Symbol(layout == :onbus ? :bus : :hub, i)
    loads = [:ld => pfPQ(P=-0.8, Q=-0.4)]

    # a lone unit with a remote target is a group of one, its control sits on the target
    nw, u = build(layout, [[:slack => pfSlack(V=1.02)], loads, [:g => pfPV(P=0.2, V=1.01, target=VIndex(2))]])
    pfnw = powerflow_model(nw)
    @test :vctrl₊V in psym(pfnw[VIndex(2)])
    @test hasparam(pfnw, at(u[:g], :Qshare)) && !hasparam(pfnw, at(u[:g], :V))
    pfs = solve_powerflow(nw; pfnw, verbose=false)
    @test pfs.v[2, :busbar₊u_mag] ≈ 1.01

    # a unit which targets the bus of other units joins their group, a target by name too
    nw, u = build(layout, [[:slack => pfSlack(V=1.02)], [:g1 => pfPV(P=0.2, V=1.01), loads...],
                           [:g2 => pfPV(P=0.3, V=1.01, Qshare=3, target=VIndex(busname(2)))]])
    pfs = solve_powerflow(nw; verbose=false)
    @test pfs.v[2, :busbar₊u_mag] ≈ 1.01
    @test imag(injection(pfs, u[:g2])) ≈ 3 * imag(injection(pfs, u[:g1]))

    # a reference on the target bus takes the reactive power
    nw, u = build(layout, [[:slack => pfSlack(V=1.02)], loads, [:g => pfPV(P=0.2, Q=0.1, V=1.01, target=VIndex(1))]])
    pfs = @test_logs (:warn, r"different voltages") solve_powerflow(nw; verbose=false)
    @test injection(pfs, u[:g]) ≈ 0.2 + 0.1im
    @test pfs.v[1, :busbar₊u_mag] ≈ 1.02

    # the high voltage side is the one neighboring bus
    @test_throws "2 neighboring buses" powerflow_model(build(layout, [[:slack => pfSlack(V=1.02)], loads,
                                                                             [:g => pfPV(P=0.2, V=1.01, target=:hvside)]])[1])
end

@testset "voltage group on the high voltage side" begin
    # bus 4 hangs radially off bus 3
    vms = [plain_bus(1, pfSlack(V=1.02)), plain_bus(2, pfPQ(P=-0.3, Q=-0.1)), plain_bus(3, pfPQ(P=-0.5, Q=-0.3)),
           plain_bus(4, pfPV(P=0.2, V=1.01, target=:hvside))]
    nw = Network(vms, [triangle(); line(3, 4)])
    pfnw = @test_logs (:warn, r"^Bus VIndex\(4\).*not have a higher base voltage.*global default"s) powerflow_model(nw)
    @test :vctrl₊V in psym(pfnw[VIndex(3)])
    pfs = solve_powerflow(nw; pfnw, verbose=false)
    @test pfs.v[3, :busbar₊u_mag] ≈ 1.01

    # several units behind two parallel transformers form one group on the far side
    hub(i, Vbase) = compile_bus(MTKBus(); vidx=i, name=Symbol(:hub, i), Vbase)
    hubs = [hub(1, 380), hub(2, 380), hub(3, 380), hub(4, 20)]
    units = [1 => pfSlack(V=1.02), 2 => pfPQ(P=-0.3, Q=-0.1), 3 => pfPQ(P=-0.5, Q=-0.3),
             4 => pfPV(P=0.1, V=1.01, target=:hvside), 4 => pfPV(P=0.1, V=1.01, Qshare=2, target=:hvside)]
    vms = copy(hubs)
    ems = [triangle(); line(3, 4); line(3, 4)]
    for (h, spec) in units
        i = length(vms) + 1
        push!(vms, satellite(i, spec))
        push!(ems, LoopbackConnection(; potential=[:u_r, :u_i], flow=[:i_r, :i_i], src=i, dst=h))
    end
    nw = Network(vms, ems)
    pfnw = @test_logs powerflow_model(nw)
    @test :vctrl₊V in psym(pfnw[VIndex(3)])
    pfs = solve_powerflow(nw; pfnw, verbose=false)
    @test pfs.v[3, :busbar₊u_mag] ≈ 1.01
    @test imag(injection(pfs, VIndex(9))) ≈ 2 * imag(injection(pfs, VIndex(8)))

    # with the Vbases the other way round it warns
    hubs[4] = hub(4, 500)
    vms[4] = hubs[4]
    @test_logs (:warn, r"Device VIndex\(8\) at VIndex\(4\).*not have a higher base voltage \(380") (:warn, r"VIndex\(9\)") powerflow_model(Network(vms, ems))
    @test_logs powerflow_model(Network(vms, ems); warn=false)
end

@testset "distributed slack, layout $layout" for layout in LAYOUTS
    # no slack: the unit which declares δ fixes the angle, the units share the mismatch
    a = :a => pfPV(P=0.3, V=1.02, δ=0)
    b = :b => pfPV(P=0.2, V=1.01)
    c = :c => pfPV(P=0.3, V=1.01, Pshare=0.5)
    loads = [:ld => pfPQ(P=-0.8, Q=-0.2), :droop => pfPQ(P=-0.1, Q=0.1, k=2)]
    nw, u = build(layout, [[a], [b, c], loads])
    pfnw = powerflow_model(nw)
    pfs = solve_powerflow(nw; pfnw, verbose=false)

    Δ = pfs.v[1, :δctrl₊ΔP]
    @test !isapprox(Δ, 0; atol=1e-3)
    @test real(injection(pfs, u[:a])) ≈ 0.3 + Δ
    @test real(injection(pfs, u[:b])) ≈ 0.2 + Δ
    @test real(injection(pfs, u[:c])) ≈ 0.3 + 0.5Δ
    @test real(injection(pfs, u[:ld])) ≈ -0.8
    @test real(injection(pfs, u[:droop])) ≈ -0.1
    @test pfs.v[1, :busbar₊u_mag] ≈ 1.02
    @test pfs.v[1, :busbar₊u_arg] ≈ 0 atol=1e-12

    # the droop follows the voltage of its bus
    @test imag(injection(pfs, u[:droop])) ≈ 0.1 + 2 * (1 - pfs.v[3, :busbar₊u_mag])

    # the bus of the unit which declared δ carries the reference angle and nobody else has one,
    # and moving it turns the whole solution
    angles = [s for vm in pfnw.im.vertexm for s in psym(vm) if endswith(string(s), "δ")]
    @test angles == [:δctrl₊δ] && :δctrl₊δ in psym(pfnw[VIndex(1)])
    @test has_pfcallback(pfnw[VIndex(1)])
    pfs0 = NWState(pfnw)
    pfs0.p.v[1, :δctrl₊δ] = 0.3
    turned = solve_powerflow(nw; pfnw, pfs0, verbose=false)
    @test voltages(turned) ≈ voltages(pfs) .* cis(0.3) atol=1e-9

    # a share of zero is a parameter like any other: with one unit alone taking the mismatch
    # this is the classic slack
    pfs0 = NWState(pfnw)
    pfs0[at(u[:b], :Pshare)] = 0
    pfs0[at(u[:c], :Pshare)] = 0
    alone = solve_powerflow(nw; pfnw, pfs0, verbose=false)
    @test real(injection(alone, u[:b])) ≈ 0.2
    classic_nw, _ = build(layout, [[:a => pfSlack(V=1.02)], [b, c], loads])
    @test voltages(alone) ≈ voltages(solve_powerflow(classic_nw; verbose=false)) atol=1e-9

    # the bus of the unit which declares δ is the reference, wherever it sits
    declared, _ = build(layout, [[:a => pfPV(P=0.3, V=1.02)], [:b => pfPV(P=0.2, V=1.01, δ=0.1), c], loads])
    pfnw_declared = powerflow_model(declared)
    @test :δctrl₊δ in psym(pfnw_declared[VIndex(2)])
    @test !(:δctrl₊δ in psym(pfnw_declared[VIndex(1)]))
    # bus 2 hosts the control of the slack next to the control of its voltage group
    @test [:δctrl₊ΔP, :vctrl₊ΔQ] ⊆ sym(pfnw_declared[VIndex(2)])
    pfs_declared = solve_powerflow(declared; pfnw=pfnw_declared, verbose=false)
    @test pfs_declared.v[2, :busbar₊u_arg] ≈ 0.1
    @test abs.(voltages(pfs_declared)) ≈ abs.(voltages(pfs)) atol=1e-9

    # several units of one bus may declare the same angle
    shared, _ = build(layout, [[:a => pfPV(P=0.3, V=1.02, δ=0.1), :a2 => pfPV(P=0.2, V=1.02, δ=0.1)], [c], loads])
    @test NWState(powerflow_model(shared)).p.v[1, :δctrl₊δ] == 0.1

    # loads can take the mismatch too
    byload, ul = build(layout, [[:a => pfPV(P=0.3, V=1.02, δ=0, Pshare=0)],
                                [:b => pfPV(P=0.2, V=1.01, Pshare=0)],
                                [:ld => pfPQ(P=-0.8, Q=-0.2, Pshare=1)]])
    pfs_byload = solve_powerflow(byload; verbose=false)
    Δ = pfs_byload.v[1, :δctrl₊ΔP]
    @test real(injection(pfs_byload, ul[:a])) ≈ 0.3
    @test real(injection(pfs_byload, ul[:b])) ≈ 0.2
    @test real(injection(pfs_byload, ul[:ld])) ≈ -0.8 + Δ
end

@testset "a slack overrules sharing, layout $layout" for layout in LAYOUTS
    # with a slack nobody has a share of the active power
    nw, u = build(layout, [[:slack => pfSlack(V=1.02)],
                           [:g => pfPV(P=0.2, V=1.01, Pshare=1)],
                           [:ld => pfPQ(P=-0.8, Q=-0.2, Pshare=1)]])
    pfnw = powerflow_model(nw)
    @test !hasparam(pfnw, at(u[:g], :Pshare))
    @test !hasparam(pfnw, at(u[:ld], :Pshare))

    # the slack takes all the reactive power of its bus, the PV units are plain PQ there
    nw, u = build(layout, [[:pv1 => pfPV(P=0.2, V=1.02, Q=0.05), :slack => pfSlack(V=1.02), :pv2 => pfPV(P=0.1, V=1.02)],
                           [],
                           [:ld => pfPQ(P=-0.8, Q=-0.2)]])
    pfnw = powerflow_model(nw)
    @test !any(s -> hasparam(pfnw, at(u[:pv1], s)) || hasparam(pfnw, at(u[:pv2], s)), [:V, :Qshare, :Qmax, :Pshare])
    pfs = solve_powerflow(nw; pfnw, verbose=false)
    @test pfs.v[1, :busbar₊u_mag] ≈ 1.02
    @test injection(pfs, u[:pv1]) ≈ 0.2 + 0.05im
    @test injection(pfs, u[:pv2]) ≈ 0.1 atol=1e-12
end

@testset "parameters are the spec fields, layout $layout" for layout in LAYOUTS
    make(P, V; ld=pfPQ(P=-0.8, Q=-0.2, Sn=50)) = build(layout, [[:slack => pfSlack(V=1.02)],
                                                                [:g1 => pfPV(P=P, V=V), :g2 => pfPV(P=0.3, V=V)],
                                                                [:ld => ld]])
    nw, u = make(0.2, 1.01)
    pfnw = powerflow_model(nw)
    pfs0 = NWState(pfnw)
    @test pfs0[at(u[:g1], :P)] == 0.2
    @test pfs0.p.v[2, :vctrl₊V] == 1.01
    @test pfs0[at(u[:ld], :Sn)] == 50
    @test pfs0[at(u[:g1], :Sn)] == pfs0.p.v[u[:g1].compidx, :systembase₊Sbase]

    pfs0[at(u[:g1], :P)] = 0.25
    pfs0.p.v[2, :vctrl₊V] = 1.0
    pfs = solve_powerflow(nw; pfnw, pfs0, verbose=false)
    other, _ = make(0.25, 1.0)
    @test voltages(pfs) ≈ voltages(solve_powerflow(other; verbose=false)) atol=1e-10

    # P and Q of the load are in pu of its own base, half the system base
    @test injection(pfs, u[:ld]) ≈ -0.8 - 0.2im
    halved, _ = make(0.25, 1.0; ld=pfPQ(P=-0.4, Q=-0.1))
    @test voltages(pfs) ≈ voltages(solve_powerflow(halved; verbose=false)) atol=1e-10
end


# ======================================================================== D. switching

@testset "reactive limits of a group, layout $layout" for layout in LAYOUTS
    nw, u = build(layout, [[:slack => pfSlack(V=1.0)],
                           [:g1 => pfPV(P=0.2, V=1.03), :g2 => pfPV(P=0.3, V=1.03)],
                           [:ld => pfPQ(P=-0.8, Q=-0.4)]])
    pfnw = powerflow_model(nw)
    pinned(pfs) = [pfs[at(u[:g1], :_Qpinned)], pfs[at(u[:g2], :_Qpinned)]]
    Q(pfs, name) = imag(injection(pfs, u[name]))

    # without limits it is the plain solve
    free = solve_powerflow(nw; pfnw, verbose=false)
    plain = solve_powerflow(nw; pfnw, verbose=false)
    @test voltages(free) == voltages(plain)
    Qneed = Q(free, :g1) + Q(free, :g2)
    @test Qneed > 0.2
    @test free.v[2, :busbar₊u_mag] ≈ 1.03

    # one unit at its limit, the other one covers the rest and the voltage holds
    pfs0 = NWState(pfnw)
    pfs0[at(u[:g1], :Qmax)] = 0.05
    pfs = solve_powerflow(nw; pfnw, pfs0, verbose=false)
    @test pinned(pfs) == [1, 0]
    @test pfs.p.v[2, :vctrl₊_Qlimited] == 0
    @test pfs.v[2, :busbar₊u_mag] ≈ 1.03
    @test Q(pfs, :g1) ≈ 0.05
    @test Q(pfs, :g2) ≈ Qneed - 0.05 atol=1e-8
    @test pinned(pfs0) == [0, 0]   # the start state is left alone

    # both units at their limit, the group gives up the voltage
    pfs0[at(u[:g2], :Qmax)] = 0.1
    limited = solve_powerflow(nw; pfnw, pfs0, verbose=false)
    @test pinned(limited) == [1, 1]
    @test limited.p.v[2, :vctrl₊_Qlimited] == 1
    @test limited.v[2, :busbar₊u_mag] < 1.03
    @test Q(limited, :g1) ≈ 0.05
    @test Q(limited, :g2) ≈ 0.1

    # started limited with a setpoint it can hold, the group takes the voltage back
    limited.p.v[2, :vctrl₊V] = limited.v[2, :busbar₊u_mag] - 0.005
    released = solve_powerflow(nw; pfnw, pfs0=limited, verbose=false)
    @test released.p.v[2, :vctrl₊_Qlimited] == 0
    @test released.v[2, :busbar₊u_mag] ≈ released.p.v[2, :vctrl₊V]
    @test all(Q(released, n) <= released[at(u[n], :Qmax)] + 1e-10 for n in (:g1, :g2))

    # a unit which was pinned is released when the others can carry less
    pfs[at(u[:g1], :Qmax)] = 1.0
    pfs = solve_powerflow(nw; pfnw, pfs0=pfs, verbose=false)
    @test pinned(pfs) == [0, 0]
    @test Q(pfs, :g1) ≈ Q(pfs, :g2)

    # a limited group in which nobody has a share any more proposes nothing
    limited[at(u[:g1], :Qshare)] = 0
    limited[at(u[:g2], :Qshare)] = 0
    limiter = only(get_pfcallbacks(pfnw[VIndex(2)]))
    @test isempty(limiter(limited, VIndex(2), (; tol=1e-8)))

    # a group which holds the voltage needs somebody with a share
    noshare = NWState(pfnw)
    noshare[at(u[:g1], :Qshare)] = 0
    noshare[at(u[:g2], :Qshare)] = 0
    @test_throws "Every Qshare in the voltage group" solve_powerflow(nw; pfnw, pfs0=noshare, verbose=false)

    # lower limit
    pfs0 = NWState(pfnw)
    pfs0.p.v[2, :vctrl₊V] = 0.97
    pfs0[at(u[:g1], :Qmin)] = -0.05
    pfs0[at(u[:g2], :Qmin)] = -0.05
    pfs = solve_powerflow(nw; pfnw, pfs0, verbose=false)
    @test pinned(pfs) == [-1, -1]
    @test pfs.p.v[2, :vctrl₊_Qlimited] == 1
    @test pfs.v[2, :busbar₊u_mag] > 0.97
    @test Q(pfs, :g1) ≈ -0.05
end

@testset "reactive limits of a group with a unit on the hub and a satellite" begin
    # the limiter has to find g1 under its name on the hub and g2 as a vertex of its own
    hub2 = compile_bus(MTKBus(PQConstraint(; P=0, Q=0, name=:g1)); vidx=2, name=:hub2)
    set_pfmodel!(hub2, :g1 => pfPV(P=0.2, V=1.03))
    hubs = [compile_bus(MTKBus(); vidx=1, name=:hub1), hub2, compile_bus(MTKBus(); vidx=3, name=:hub3)]
    nw = hub_network([1 => pfSlack(V=1.0), 2 => pfPV(P=0.3, V=1.03), 3 => pfPQ(P=-0.8, Q=-0.4)]; hubs)
    g1, g2 = VIndex(2, :g1), VIndex(5)
    pfnw = powerflow_model(nw)
    pinned(pfs) = [pfs[at(g1, :_Qpinned)], pfs[at(g2, :_Qpinned)]]
    Q(pfs, u) = imag(injection(pfs, u))

    # the same grid with both units as satellites, for reference
    sats, us = build(:satellite, [[:slack => pfSlack(V=1.0)],
                                  [:g1 => pfPV(P=0.2, V=1.03), :g2 => pfPV(P=0.3, V=1.03)],
                                  [:ld => pfPQ(P=-0.8, Q=-0.4)]])
    pfnw_sats = powerflow_model(sats)
    free = solve_powerflow(sats; pfnw=pfnw_sats, verbose=false)
    Qneed = Q(free, us[:g1]) + Q(free, us[:g2])

    # either unit at its limit, the other one covers the rest and the voltage holds
    pfs0 = NWState(pfnw)
    pfs0[at(g1, :Qmax)] = 0.05
    pfs = solve_powerflow(nw; pfnw, pfs0, verbose=false)
    @test pinned(pfs) == [1, 0]
    @test pfs.v[2, :busbar₊u_mag] ≈ 1.03
    @test Q(pfs, g1) ≈ 0.05
    @test Q(pfs, g2) ≈ Qneed - 0.05 atol=1e-8

    pfs0 = NWState(pfnw)
    pfs0[at(g2, :Qmax)] = 0.05
    pfs = solve_powerflow(nw; pfnw, pfs0, verbose=false)
    @test pinned(pfs) == [0, 1]
    @test pfs.v[2, :busbar₊u_mag] ≈ 1.03
    @test Q(pfs, g1) ≈ Qneed - 0.05 atol=1e-8

    # both at their limit, the group gives up the voltage like the one of satellites
    pfs0[at(g1, :Qmax)] = 0.1
    limited = solve_powerflow(nw; pfnw, pfs0, verbose=false)
    @test pinned(limited) == [1, 1]
    @test limited.p.v[2, :vctrl₊_Qlimited] == 1
    pfs0_sats = NWState(pfnw_sats)
    pfs0_sats[at(us[:g1], :Qmax)] = 0.1
    pfs0_sats[at(us[:g2], :Qmax)] = 0.05
    limited_sats = solve_powerflow(sats; pfnw=pfnw_sats, pfs0=pfs0_sats, verbose=false)
    @test voltages(limited) ≈ voltages(limited_sats) atol=1e-10
end

@testset "reactive limits of a unit alone, layout $layout" for layout in LAYOUTS
    grid(g) = build(layout, [[:slack => pfSlack(V=1.0)], [:g => g], [:ld => pfPQ(P=-0.8, Q=-0.4)]])
    nw, u = grid(pfPV(P=0.5, V=1.03))
    pfnw = powerflow_model(nw)
    # the unit brings its own limiter
    @test count(has_pfcallback, pfnw.im.vertexm) == 1
    @test has_pfcallback(pfnw[VIndex(u[:g].compidx)])

    free = solve_powerflow(nw; pfnw, verbose=false)
    @test imag(injection(free, u[:g])) > 0.2
    @test free.v[2, :busbar₊u_mag] ≈ 1.03
    @test free[at(u[:g], :_Qpinned)] == 0

    # at its limit the unit gives up the voltage and is a PQ unit
    pfs0 = NWState(pfnw)
    pfs0[at(u[:g], :Qmax)] = 0.1
    limited = solve_powerflow(nw; pfnw, pfs0, verbose=false)
    @test limited[at(u[:g], :_Qpinned)] == 1
    @test imag(injection(limited, u[:g])) ≈ 0.1
    @test limited.v[2, :busbar₊u_mag] < 1.03
    ref, _ = grid(pfPQ(P=0.5, Q=0.1))
    @test voltages(limited) ≈ voltages(solve_powerflow(ref; verbose=false)) atol=1e-10

    # with a setpoint it can hold it takes the voltage back
    limited[at(u[:g], :V)] = limited.v[2, :busbar₊u_mag] - 0.005
    released = solve_powerflow(nw; pfnw, pfs0=limited, verbose=false)
    @test released[at(u[:g], :_Qpinned)] == 0
    @test released.v[2, :busbar₊u_mag] ≈ released[at(u[:g], :V)]
    @test imag(injection(released, u[:g])) < 0.1

    # lower limit
    pfs0 = NWState(pfnw)
    pfs0[at(u[:g], :V)] = 0.97
    pfs0[at(u[:g], :Qmin)] = -0.05
    low = solve_powerflow(nw; pfnw, pfs0, verbose=false)
    @test low[at(u[:g], :_Qpinned)] == -1
    @test imag(injection(low, u[:g])) ≈ -0.05
    @test low.v[2, :busbar₊u_mag] > 0.97
end

@testset "violations and tol are on the system base" begin
    ctx = (; tol=1e-6, round=1, history=[])
    proposals(pfnw, pfs, i) = only(get_pfcallbacks(pfnw[VIndex(i)]))(NetworkDynamics.FrozenNWState(pfs), VIndex(i), ctx)
    # the solution with g1 a given amount of system pu above its upper limit, nothing switched
    function above_limit(nw, pfnw, g1, excess)
        free = solve_powerflow(nw; pfnw, verbose=false)
        pfs0 = NWState(pfnw)
        onsystem = free[at(g1, :Sn)] / free[at(g1, :Sbase)]
        pfs0[at(g1, :Qmax)] = free[at(g1, :Qinj)] - excess / onsystem
        solve_powerflow(nw; pfnw, pfs0, verbose=false, maxswitch=0)
    end

    # a group of units on bases of their own, a quarter and twice the system base
    nw, u = build(:satellite, [[:slack => pfSlack(V=1.0)],
                               [:g1 => pfPV(P=0.8, V=1.03, Sn=25), :g2 => pfPV(P=0.15, V=1.03, Sn=200)],
                               [:ld => pfPQ(P=-0.8, Q=-0.4)]])
    pfnw = powerflow_model(nw)
    @test only(proposals(pfnw, above_limit(nw, pfnw, u[:g1], 0.05), 2)).violation ≈ 0.05
    @test only(proposals(pfnw, above_limit(nw, pfnw, u[:g1], 2e-6), 2)).violation ≈ 2e-6
    @test isempty(proposals(pfnw, above_limit(nw, pfnw, u[:g1], 0.5e-6), 2))

    # the same for a unit which holds the voltage alone
    nw, u = build(:satellite, [[:slack => pfSlack(V=1.0)], [:g1 => pfPV(P=0.8, V=1.03, Sn=25)], [:ld => pfPQ(P=-0.8, Q=-0.4)]])
    pfnw = powerflow_model(nw)
    i = u[:g1].compidx
    @test only(proposals(pfnw, above_limit(nw, pfnw, u[:g1], 0.05), i)).violation ≈ 0.05
    @test only(proposals(pfnw, above_limit(nw, pfnw, u[:g1], 2e-6), i)).violation ≈ 2e-6
    @test isempty(proposals(pfnw, above_limit(nw, pfnw, u[:g1], 0.5e-6), i))

    # tol is the accuracy asked of the solve itself too
    @test_throws NetworkDynamics.NetworkInitError solve_powerflow(nw; pfnw, verbose=false, tol=1e-30, maxiters=2)
end

@testset "reactive limit curves" begin
    Qmin = [(0.0, -0.3), (0.5, -0.2), (1.0, -0.1)]
    Qmax = [(0.0, 0.1), (0.5, 0.0), (1.0, -0.1)]
    capability = [(P, lo, hi) for ((P, lo), (_, hi)) in zip(Qmin, Qmax)]
    # a curve by hand, flat beyond the ends
    function at_curve(curve, P)
        Ps = first.(curve)
        x = clamp(P, first(Ps), last(Ps))
        k = clamp(searchsortedlast(Ps, x), 1, length(Ps) - 1)
        θ = (x - Ps[k]) / (Ps[k+1] - Ps[k])
        curve[k][2] + θ * (curve[k+1][2] - curve[k][2])
    end

    # The curve unit takes part in the distributed slack, so its P is only known after the solve. Its
    # upper limit falls with P and binds.
    make(; limits...) = build(:satellite, [[:a => pfPV(P=0.3, V=1.0)],
                                           [:c => pfPV(; P=0.2, V=1.03, δ=0, limits...), :d => pfPV(P=0.3, V=1.03, Pshare=nothing)],
                                           [:ld => pfPQ(P=-1.0, Q=-0.4)]])
    nw, u = make(; capability)
    c = u[:c]
    pfnw = powerflow_model(nw)
    pfs = solve_powerflow(nw; pfnw, verbose=false)
    P = pfs[at(c, :Pinj)]
    @test P - 0.2 > 0.05
    @test pfs[at(c, :_Qpinned)] == 1
    @test pfs[at(c, :Qmin)] ≈ at_curve(Qmin, P) atol=1e-9   # the limits are observables on the curves
    @test pfs[at(c, :Qmax)] ≈ at_curve(Qmax, P) atol=1e-9
    @test imag(injection(pfs, c)) ≈ at_curve(Qmax, P) atol=1e-9
    @test pfs.v[2, :busbar₊u_mag] ≈ 1.03

    # the same as a constant limit at that value
    ref, _ = make(; Qmax=at_curve(Qmax, P))
    @test voltages(pfs) ≈ voltages(solve_powerflow(ref; verbose=false)) atol=1e-8

    # a pinned unit follows the curve when its P moves, without another switching round
    pfs[at(c, :P)] = 0.1
    moved = solve_powerflow(nw; pfnw, pfs0=pfs, verbose=false)
    P = moved[at(c, :Pinj)]
    @test moved[at(c, :_Qpinned)] == 1
    @test imag(injection(moved, c)) ≈ at_curve(Qmax, P) atol=1e-9

    # a curve which never binds needs no second solve, and beyond its last point it is flat
    short, _ = make(; capability=[(0.0, -1.0, 1.0), (0.1, -1.0, 0.8)])
    pfnw_short = powerflow_model(short)
    free = solve_powerflow(short; pfnw=pfnw_short, verbose=false)
    plain = solve_powerflow(short; pfnw=pfnw_short, verbose=false)
    @test voltages(free) == voltages(plain)
    @test free[at(c, :_Qpinned)] == 0
    @test free[at(c, :Pinj)] > 0.1
    @test free[at(c, :Qmax)] ≈ 0.8
    @test free[at(c, :Qmin)] ≈ -1.0

    # A droop unit takes the capability table too. Its P is solved and the droop pushes Q far up,
    # so the clamp sits on the Qmax curve. The points are parameters of the table.
    droop = pfPQ(; P=0.2, Q=0.0, k=50, V=1.2, Pshare=1, capability)
    nw, u = build(:onbus, [[:a => pfPV(P=0.3, V=1.0, δ=0)], [:dr => droop], [:ld => pfPQ(P=-1.0, Q=-0.4)]])
    dr = u[:dr]
    pfs = solve_powerflow(nw; verbose=false)
    P = pfs[at(dr, :Pinj)]
    @test P - 0.2 > 0.05
    @test imag(injection(pfs, dr)) ≈ at_curve(Qmax, P) atol=1e-9
    @test pfs[at(dr, :Qmin)] ≈ at_curve(Qmin, P) atol=1e-9
    @test pfs[at(dr, :capability₊P2)] == 0.5
    @test pfs[at(dr, :capability₊Qmin3)] == -0.1

    @test_throws ArgumentError pfPV(; P=0, V=1, Qmax=1.0, capability)
    @test_throws ArgumentError pfPQ(P=0, Q=0, k=1, capability=[(0.0, -1.0), (1.0, -1.0)])
end

@testset "active power limits, layout $layout" for layout in LAYOUTS
    make(lead, other; P=-0.8) = build(layout, [[:lead => lead], [:other => other], [:ld => pfPQ(P=P, Q=-0.2)]])
    Pinj(pfs, name) = real(injection(pfs, u[name]))
    nw, u = make(pfPV(P=0.3, V=1.02, δ=0), pfPV(P=0.2, V=1.01))
    pfnw = powerflow_model(nw)
    pinned(pfs) = [pfs[at(u[:lead], :_Ppinned)], pfs[at(u[:other], :_Ppinned)]]
    total(pfs) = Pinj(pfs, :lead) + Pinj(pfs, :other)
    free = solve_powerflow(nw; pfnw, verbose=false)
    @test pinned(free) == [0, 0]
    @test free.v[1, :δctrl₊ΔP] > 0.1

    # one unit would go above Pmax, the other one takes the rest
    pfs0 = NWState(pfnw)
    pfs0[at(u[:lead], :Pmax)] = 0.35
    pfs = solve_powerflow(nw; pfnw, pfs0, verbose=false)
    @test pinned(pfs) == [1, 0]
    @test Pinj(pfs, :lead) ≈ 0.35
    @test Pinj(pfs, :other) ≈ 0.2 + pfs.v[1, :δctrl₊ΔP]
    @test pfs.v[1, :busbar₊u_arg] ≈ 0 atol=1e-12
    # the same as a fixed unit at its limit
    ref, _ = make(pfPV(P=0.35, V=1.02, δ=0, Pshare=0), pfPV(P=0.2, V=1.01))
    @test voltages(pfs) ≈ voltages(solve_powerflow(ref; verbose=false)) atol=1e-9
    @test total(pfs) ≈ total(free) atol=1e-3

    # with less load a unit would go below Pmin, by dispatch like PowerFactory
    low, _ = make(pfPV(P=0.6, V=1.02, δ=0, Pshare=0.6), pfPV(P=0.3, V=1.01, Pshare=0.3, Pmin=0.25); P=-0.5)
    pfs = solve_powerflow(low; verbose=false)
    @test pfs[at(u[:other], :_Ppinned)] == -1
    @test Pinj(pfs, :other) ≈ 0.25
    @test Pinj(pfs, :lead) ≈ 0.6 + 0.6 * pfs.v[1, :δctrl₊ΔP]
    @test 0 < Pinj(pfs, :lead) + Pinj(pfs, :other) + Pinj(pfs, :ld) < 0.01   # only the losses are left

    # a pinned unit is released once the limit is lifted
    pfs[at(u[:other], :Pmin)] = 0
    released = solve_powerflow(low; pfs0=pfs, verbose=false)
    @test released[at(u[:other], :_Ppinned)] == 0
    @test Pinj(released, :other) ≈ 0.3 + 0.3 * released.v[1, :δctrl₊ΔP]

    # all units at their limit leave nothing to balance the active power
    pfs0 = NWState(pfnw)
    pfs0[at(u[:lead], :Pmax)] = 0.3
    pfs0[at(u[:other], :Pmax)] = 0.3
    @test_throws "nothing balances the active power" solve_powerflow(nw; pfnw, pfs0, verbose=false)
end

@testset "switching of an explicit model: a shunt ladder" begin
    # The loop knows nothing about voltage groups. Here a hand-built shunt bus asks for one
    # more step whenever its voltage is below the band.
    step = 0.1
    function ladder(pfs, idx, ctx)
        i = idx.compidx
        low = 0.99 - pfs.v[i, :busbar₊u_mag]
        if low > ctx.tol
            B = pfs.p.v[i, :shunt₊B]
            [PFProposal([VIndex(i, :shunt₊B) => B + step]; violation=low, message="one step up", priority=2)]
        else
            []
        end
    end
    load = PQConstraint(; P=-0.8, Q=-0.5, name=:load)
    shunt = StaticShunt(; B=0, G=0, name=:shunt)
    shuntbus = compile_bus(MTKBus(load, shunt); vidx=3, name=:bus3)
    add_pfcallback!(shuntbus, ladder)

    nw = Network([plain_bus(1, pfSlack(V=1.0)), plain_bus(2, pfPQ(P=0.3, Q=0)), shuntbus], triangle())
    pfnw = powerflow_model(nw)
    before = solve_powerflow(nw; pfnw, maxswitch=0, verbose=false)
    @test before.v[3, :busbar₊u_mag] < 0.99

    pfs = solve_powerflow(nw; pfnw, verbose=false)
    @test pfs.v[3, :busbar₊u_mag] >= 0.99
    nsteps = pfs.p.v[3, :shunt₊B] / step
    @test nsteps ≈ round(nsteps)
    @test nsteps >= 1

    # one step less is not enough
    pfs.p.v[3, :shunt₊B] -= step
    @test solve_powerflow(nw; pfnw, pfs0=pfs, maxswitch=0, verbose=false).v[3, :busbar₊u_mag] < 0.99

    # the loop gives up after maxswitch rounds, and the error carries the last solution
    @test_throws "did not settle within 1 rounds" solve_powerflow(nw; pfnw, maxswitch=1, verbose=false)
    err = try
        solve_powerflow(nw; pfnw, maxswitch=1, verbose=false)
    catch e
        e
    end
    @test err isa PFSwitchingError
    @test err.pfs.p.v[3, :shunt₊B] ≈ step
    @test length(err.history) == 1
    @test !isempty(err.pending)

    # without switching it is a plain solve
    plain = solve_powerflow(nw; pfnw, maxswitch=0, verbose=false)
    @test voltages(plain) ≈ voltages(before)
end

#= needs PDL models, back with the PDL merge
# A switched shunt with one section of B = 0.1: in below the band, out above it.
function onesection(name; lo, hi, priority=2)
    SwitchedShunt(; sections=0, G_sec=0, B_sec=0.1, max_sections=1, V0=(lo + hi) / 2,
                  d=(hi - lo) / 2, τ1=10, pf_priority=priority, name)
end

# bus 3 of the triangle with a load and such shunts, |u| is 0.9595, 0.9662, 0.9730 for 0, 1, 2
function shuntgrid(names; lo, hi)
    load = PQConstraint(; P=-0.8, Q=-0.5, name=:load)
    shunts = [onesection(name; lo, hi) for name in names]
    bus = compile_bus(MTKBus(load, shunts...); vidx=3, name=:bus3)
    nw = Network([plain_bus(1, pfSlack(V=1.0)), plain_bus(2, pfPQ(P=0.3, Q=0)), bus], triangle())
    nw, powerflow_model(nw)
end
sections(pfs, names) = [round(Int, pfs.p.v[3, Symbol(name, :₊sections)]) for name in names]

@testset "shunts on one bus do not hunt" begin
    # one section is right, but both step in on the same snapshot and out again
    names = [:sh1, :sh2]
    nw, pfnw = shuntgrid(names; lo=0.963, hi=0.970)
    pfs = solve_powerflow(nw; pfnw, verbose=false)
    @test sum(sections(pfs, names)) == 1
    @test 0.963 <= pfs.v[3, :busbar₊u_mag] <= 0.970

    # two of four
    names = [:sh1, :sh2, :sh3, :sh4]
    nw, pfnw = shuntgrid(names; lo=0.970, hi=0.976)
    pfs = solve_powerflow(nw; pfnw, verbose=false)
    @test sum(sections(pfs, names)) == 2

    # a band narrower than a step never settles: the cycle is found after it ran twice, and the
    # error tells who went back and forth
    nw, pfnw = shuntgrid([:sh1]; lo=0.961, hi=0.964)
    err = try
        solve_powerflow(nw; pfnw, verbose=false)
    catch e
        e
    end
    @test err isa PFSwitchingError
    @test length(err.history) == 4
    msg = sprint(showerror, err)
    @test occursin("runs in a cycle of 2 rounds", msg)
    @test occursin("2×  VIndex(3): VIndex(3, :sh1₊sections) => 1", msg)
end

# buses 2 and 3 of the triangle, each with a load and one such shunt `sh`. |u| of a bus is 0.9347
# without a section, 0.9382 with the one of the other bus, 0.9414 with its own, 0.9448 with both.
# `band2` and `band3` are the keywords of `onesection` for the two buses.
function shuntpair(band2, band3)
    buses = map(((2, band2), (3, band3))) do (i, band)
        load = PQConstraint(; P=-0.8, Q=-0.5, name=:load)
        compile_bus(MTKBus(load, onesection(:sh; band...)); vidx=i, name=Symbol(:bus, i))
    end
    nw = Network([plain_bus(1, pfSlack(V=1.0)), buses...], triangle())
    nw, powerflow_model(nw)
end

@testset "shunts on neighbouring buses do not hunt" begin
    # the section of either bus is right for both buses, both sections are too much
    band = (; lo=0.937, hi=0.943)
    nw, pfnw = shuntpair(band, band)
    pfs = solve_powerflow(nw; pfnw, verbose=false)
    @test pfs.p.v[2, :sh₊sections] + pfs.p.v[3, :sh₊sections] == 1
    @test all(u -> band.lo <= u <= band.hi, pfs.v[2:3, :busbar₊u_mag])
end

@testset "a component which never settles does not hold back the others" begin
    # The shunt of bus 2 has priority 1 and a band narrower than its step. The one of bus 3 has
    # priority 2 and needs its section. It gets its turn, and the error is about bus 2 alone.
    nw, pfnw = shuntpair((; lo=0.939, hi=0.9405, priority=1), (; lo=0.940, hi=0.950, priority=2))
    err = try
        solve_powerflow(nw; pfnw, verbose=false)
    catch e
        e
    end
    @test err isa PFSwitchingError
    @test occursin("runs in a cycle of 2 rounds", sprint(showerror, err))
    @test err.pfs.p.v[3, :sh₊sections] == 1
    @test only(err.pending).first == VIndex(2)
end

@testset "one bus, two priorities in one class" begin
    # a repeated proposal of priority 1 and a first move of priority 2 are in the same class;
    # on one bus only the one which repeated less acts
    nw, pfnw = shuntgrid([:sh1, :sh2]; lo=0.963, hi=0.970)
    choose = PowerDynamics.choose_proposals
    limit = VIndex(3) => PFProposal([VIndex(3, :sh1₊sections) => 1]; violation=2, message="limit", priority=1)
    step = VIndex(3) => PFProposal([VIndex(3, :sh2₊sections) => 1]; violation=1, message="step", priority=2)
    proposals = Pair{Any,PFProposal}[limit, step]
    @test choose(pfnw, proposals, typeof(proposals)[]) == [limit]
    @test choose(pfnw, proposals, [[limit]]) == [step]
    @test choose(pfnw, proposals, [[limit], [limit, step]]) == [step]

    # on neighbouring buses a first repetition does not see the other one, a second one does
    there = VIndex(2) => PFProposal([VIndex(2, :x) => 1]; violation=2, message="there", priority=2)
    here = VIndex(3) => PFProposal([VIndex(3, :x) => 1]; violation=1, message="here", priority=2)
    proposals = Pair{Any,PFProposal}[there, here]
    once = [[there, here]]
    @test choose(pfnw, proposals, once) == [there, here]
    @test choose(pfnw, proposals, [once; once]) == [there]
    # also when they are of different priority and repeated differently often
    limit = VIndex(2) => PFProposal([VIndex(2, :x) => 1]; violation=2, message="limit", priority=1)
    proposals = Pair{Any,PFProposal}[limit, here]
    @test choose(pfnw, proposals, [[limit, here], [limit]]) == [here]
end

@testset "tap changers" begin
    # A slack feeds a load of G = 1 over two transformers of X = 0.2 each. With both on the same
    # ratio r the load voltage is r·V/√1.01, `VL` at the start. A step is 0.01 in r.
    function oltc(name; d)
        OLTCTransformer(; lv_side=:dst, controlled=:lv, spacing=:inv_n, R=0, X=0.2, Δn=0.01,
                        tap_min=-5, tap_max=5, V0=1.0, d, τ1=30, τ2=8, name)
    end
    function grid(edges; VL=0.9945)
        load = ConstantYLoad(; G=1, B=0, name=:load)
        loadbus = compile_bus(MTKBus(load); vidx=2, name=:loadbus)
        Network([plain_bus(1, pfSlack(V=VL * sqrt(1.01))), loadbus], edges)
    end
    onedge(d) = [compile_line(MTKLine(oltc(:ta; d), oltc(:tb; d)); src=1, dst=2)]
    twoedges(d) = [compile_line(MTKLine(oltc(:ta; d)); src=1, dst=2, name=:e1),
                   compile_line(MTKLine(oltc(:tb; d)); src=1, dst=2, name=:e2)]
    tapidxs = Dict(onedge => [EIndex(1, :ta₊tap), EIndex(1, :tb₊tap)],
                   twoedges => [EIndex(1, :ta₊tap), EIndex(2, :tb₊tap)])

    @testset "$layout" for layout in (onedge, twoedges)
        # a band which takes the step of both: they step together and stay together
        nw = grid(layout(0.01); VL=0.985)
        pfs = @test_logs solve_powerflow(nw; verbose=false)
        @test pfs[tapidxs[layout]] == [-1, -1]
        @test 0.99 <= pfs.v[2, :busbar₊u_mag] <= 1.01

        # a band which only takes the step of one: both overshoot, then one steps alone
        nw = grid(layout(0.004))
        pfs = @test_logs (:warn, r"ended on different ones") solve_powerflow(nw; verbose=false)
        @test sort(pfs[tapidxs[layout]]) == [-1, 0]
        @test 0.996 <= pfs.v[2, :busbar₊u_mag] <= 1.004
        @test_logs solve_powerflow(nw; verbose=false, warn=false)

        # taps which differ from the start are not reported
        pfnw = powerflow_model(nw)
        pfs0 = NWState(pfnw)
        pfs0[tapidxs[layout][1]] = -1
        @test_logs solve_powerflow(nw; pfnw, pfs0, verbose=false)
    end
end
=#

@testset "proposals of a round which do not go together" begin
    # each of the two loads alone has a solution, both together have none
    heavyP(pfs, idx, ctx) = pfs.p.v[3, :load₊P] > -1 ? [PFProposal([VIndex(3, :load₊P) => -4]; violation=2, message="P", priority=1)] : []
    function heavyQ(pfs, idx, ctx)
        untouched = pfs.p.v[3, :load₊P] > -1 && pfs.p.v[3, :load₊Q] > -1
        untouched ? [PFProposal([VIndex(3, :load₊Q) => -3]; violation=1, message="Q", priority=1)] : []
    end
    bus = compile_bus(MTKBus(PQConstraint(; P=-0.8, Q=-0.5, name=:load)); vidx=3, name=:bus3)
    add_pfcallback!(bus, heavyP)
    add_pfcallback!(bus, heavyQ)
    nw = Network([plain_bus(1, pfSlack(V=1.0)), plain_bus(2, pfPQ(P=0.3, Q=0)), bus], triangle())
    pfnw = powerflow_model(nw)
    # they are tried one at a time, worst first
    pfs = solve_powerflow(nw; pfnw, verbose=false)
    @test pfs.p.v[3, :load₊P] == -4
    @test pfs.p.v[3, :load₊Q] == -0.5

    # no proposal with a solution
    toomuch(pfs, idx, ctx) = pfs.p.v[3, :load₊Q] > -1 ? [PFProposal([VIndex(3, :load₊Q) => -9]; violation=1, message="Q", priority=1)] : []
    PowerDynamics.set_pfcallback!(pfnw[VIndex(3)], toomuch)
    @test_throws "found no proposal with a solution" solve_powerflow(nw; pfnw, verbose=false)

    # two proposals which write different values to one parameter: the weaker one is left out
    low(pfs, idx, ctx) = pfs.p.v[3, :load₊Q] > -0.6 ? [PFProposal([VIndex(3, :load₊Q) => -1]; violation=2, message="-1", priority=1)] : []
    lower(pfs, idx, ctx) = pfs.p.v[3, :load₊Q] > -0.6 ? [PFProposal([VIndex(3, :load₊Q) => -2]; violation=1, message="-2", priority=1)] : []
    PowerDynamics.set_pfcallback!(pfnw[VIndex(3)], (low, lower))
    pfs = @test_logs (:warn, r"left out of this round") solve_powerflow(nw; pfnw, verbose=false)
    @test pfs.p.v[3, :load₊Q] == -1
end


# ======================================================================== E. rebuild

@testset "a rebuild keeps the bus, layout $layout" for layout in LAYOUTS
    # bus 2 has a load without spec next to two PV units, so it gets a control
    grid(load) = build(layout, [[:slack => pfSlack(V=1.02)],
                                [load, :g1 => pfPV(P=0.2, V=1.01), :g2 => pfPV(P=0.3, V=1.01)],
                                [:ld => pfPQ(P=-0.8, Q=-0.2)]])
    nw, _ = grid(:load => PQConstraint(; P=-0.1, Q=-0.05, name=:load))
    pfnw = powerflow_model(nw)
    @test [:load₊P, :load₊Q, :vctrl₊V] ⊆ psym(pfnw[VIndex(2)])
    @test NWState(pfnw).v[2, :load₊P] == -0.1
    pfs = solve_powerflow(nw; pfnw, verbose=false)

    # the same with the load as a unit
    ref, _ = grid(:load => pfPQ(P=-0.1, Q=-0.05))
    @test voltages(pfs) ≈ voltages(solve_powerflow(ref; verbose=false)) atol=1e-10

    # what was set on the symbols of the compiled bus is still there on the rebuilt one
    set_default!(nw[VIndex(2)], :load₊P, -0.3)
    set_guess!(nw[VIndex(2)], :busbar₊u_r, 0.9)
    rebuilt = powerflow_model(nw)[VIndex(2)]
    @test get_default(rebuilt, :load₊P) == -0.3
    @test get_guess(rebuilt, :busbar₊u_r) == 0.9
end

@testset "a bus which cannot be rebuilt" begin
    specs = [1 => pfSlack(V=1.02), 2 => pfPV(P=0.2, V=1.01), 2 => pfPV(P=0.3, V=1.01), 3 => pfPQ(P=-0.8, Q=-0.2)]
    hubs = [compile_bus(MTKBus(); vidx=i, name=Symbol(:hub, i)) for i in 1:3]

    # a subsystem of the hub with the name of the control is in the way
    named = PQConstraint(; P=-0.1, Q=-0.05, name=:vctrl)
    hubs[2] = compile_bus(MTKBus(named); vidx=2, name=:hub2)
    @test_throws "already has a subsystem of that name" powerflow_model(hub_network(specs; hubs))

    # a hub which is not built from an MTKBus cannot take a control
    kirchhoff(du, u, in, p, t) = (du .= in)
    hubs[2] = VertexModel(; f=kirchhoff, g=StateMask(1:2), sym=[:busbar₊u_r, :busbar₊u_i], mass_matrix=0,
                          insym=[:busbar₊i_r, :busbar₊i_i], vidx=2, name=:hub2)
    @test_throws "not built from an MTKBus" powerflow_model(hub_network(specs; hubs))
end

@testset "swapping injectors" begin
    injector(name; P=0, Q=0) = PQConstraint(; P, Q, name)
    grid(bus2) = Network([plain_bus(1, pfSlack(V=1.02)), bus2, plain_bus(3, pfPQ(P=-0.8, Q=-0.2))], triangle())
    bus2() = compile_bus(MTKBus(injector(:g1), injector(:g2), injector(:ld; P=-0.2, Q=-0.05)); vidx=2, name=:bus2)
    units = [:g1 => pfPV(P=0.2, V=1.01), :g2 => pfPV(P=0.3, V=1.01)]

    # One connection per injector and the tie of the voltage control. A leftover connect of a
    # swapped injector would still resolve by name; it shows up here if the representation of
    # connect equations changes under the matching in replace_injector.
    bus = bus2()
    set_pfmodel!(bus, units)
    pfnw = powerflow_model(grid(bus))
    @test length(get_eqs(get_metadata(pfnw[VIndex(2)], :odesystem))) == 4
    pfs = solve_powerflow(grid(bus); pfnw, verbose=false)

    # an injector model in place of a spec is taken as it is, nothing of the injector it
    # replaces is carried over
    bus = bus2()
    set_default!(bus, :ld₊P, -0.7)
    set_pfmodel!(bus, [units; :ld => injector(:ld; P=-0.2, Q=-0.05)])
    models = solve_powerflow(grid(bus); verbose=false)
    @test models.v[2, :ld₊P] == -0.2
    @test voltages(models) ≈ voltages(pfs) atol=1e-10

    # an injector which is wired to something besides the busbar cannot be replaced
    gen, load = injector(:gen), injector(:load; P=-0.4, Q=-0.1)
    bus = compile_bus(MTKBus([gen, load], [connect(gen.terminal, load.terminal)]); vidx=2, name=:bus2)
    set_pfmodel!(bus, :gen => pfPV(P=0.2, V=1.01))
    @test_throws "wired to the rest of the bus besides its terminal" powerflow_model(grid(bus))
    gen, load = injector(:gen), injector(:load; P=-0.4, Q=-0.1)
    @variables y(t)
    probe = System(Equation[], t, [y], []; name=:probe)
    bus = compile_bus(MTKBus([gen, load, probe], [probe.y ~ gen.terminal.u_r]); vidx=2, name=:bus2)
    set_pfmodel!(bus, :gen => pfPV(P=0.2, V=1.01))
    @test_throws "wired to the rest of the bus besides its terminal" powerflow_model(grid(bus))
end

@testset "swapping an injector with a differently named terminal" begin
    # a PQ injector behind a terminal :port, which is the one connecting it to the bus
    function behind_port(name; P=0, Q=0)
        @named port = Terminal()
        inner = PQConstraint(; P, Q, name=:inner)
        sys = System([connect(port, inner.terminal)], t, [], []; name, systems=[port, inner])
        set_injector_terminal(sys, :port)
    end
    grid(bus2) = Network([plain_bus(1, pfSlack(V=1.02)), bus2, plain_bus(3, pfPQ(P=-0.8, Q=-0.2))], triangle())
    bus2(g1) = compile_bus(MTKBus(g1, PQConstraint(; P=-0.2, Q=-0.05, name=:ld)); vidx=2, name=:bus2)

    plain = bus2(PQConstraint(; P=0, Q=0, name=:g1))
    set_pfmodel!(plain, :g1 => pfPV(P=0.2, V=1.01))
    ref = solve_powerflow(grid(plain); verbose=false)

    # the injector behind the port is replaced by a spec
    bus = bus2(behind_port(:g1))
    set_pfmodel!(bus, :g1 => pfPV(P=0.2, V=1.01))
    @test voltages(solve_powerflow(grid(bus); verbose=false)) ≈ voltages(ref) atol=1e-10

    # and an injector behind a port can itself be the replacement
    bus = bus2(PQConstraint(; P=0, Q=0, name=:g1))
    set_pfmodel!(bus, :g1 => behind_port(:g1; P=0.2, Q=0.1))
    pfs = solve_powerflow(grid(bus); verbose=false)
    @test pfs.v[2, :g1₊inner₊P] == 0.2
    @test pfs.v[2, :busbar₊P] ≈ 0 atol=1e-12
end

# Metadata on a rebuilt bus. :sh is an injector which generates a pf callback and a guess
# formula, like a switched shunt.

@testset "a control keeps what the bus generates, layout $layout" for layout in LAYOUTS
    nw, _ = build(layout, [[:slack => pfSlack(V=1.0)],
                           [:sh => tagged(:sh), :g1 => pfPV(P=0.2, V=1.01), :g2 => pfPV(P=0.2, V=1.01)],
                           [:ld => pfPQ(P=-0.5, Q=0)]])
    pfm = powerflow_model(nw)[VIndex(2)]
    @test :vctrl₊V in psym(pfm)
    @test nostep in pfcallbacks(pfm)
    @test any(cb -> cb isa PowerDynamics.VControlLimiter, pfcallbacks(pfm))
    @test guessed(pfm) == [:sh₊terminal₊i_r]
end

rebuilt(bus) = powerflow_model(Network([plain_bus(1, pfSlack(V=1.0)), bus, plain_bus(3, pfPQ(P=-0.5, Q=0))], triangle()))[VIndex(2)]

@testset "a swap keeps what a kept injector generates" begin
    bus = compile_bus(MTKBus(tagged(:sh), PQConstraint(; P=0, Q=0, name=:g1)); vidx=2, name=:bus2)
    set_pfmodel!(bus, :g1 => pfPV(P=0.2, V=1.01))
    pfm = rebuilt(bus)
    @test nostep in pfcallbacks(pfm)
    @test guessed(pfm) == [:sh₊terminal₊i_r]
end

@testset "a swap drops what the swapped injector generated" begin
    # what it generated goes with it, without a message
    bus = compile_bus(MTKBus(tagged(:sh), PQConstraint(; P=0, Q=0, name=:g1)); vidx=2, name=:bus2)
    set_pfmodel!(bus, :sh => pfPQ(P=0.1, Q=0))
    pfm = @test_logs rebuilt(bus)
    @test isempty(pfcallbacks(pfm))
    @test isempty(guessed(pfm))
end

@testset "postprocessing of the bus itself" begin
    # survives a control, but not a swap
    topbus(name) = compile_bus(setmetadata(MTKBus(PQConstraint(; P=0, Q=0, name=:g1)), ComponentPostprocessing,
                                           (cf, ns) -> add_pfcallback!(cf, nostep)); vidx=2, name)
    specs = [1 => pfSlack(V=1.0), 2 => pfPV(P=0.2, V=1.01), 2 => pfPV(P=0.2, V=1.01), 3 => pfPQ(P=-0.5, Q=0)]
    hubs = [compile_bus(MTKBus(); vidx=1, name=:hub1), topbus(:hub2), compile_bus(MTKBus(); vidx=3, name=:hub3)]
    pfm = powerflow_model(hub_network(specs; hubs))[VIndex(2)]
    @test :vctrl₊V in psym(pfm)
    @test nostep in pfcallbacks(pfm)

    bus = topbus(:bus2)
    set_pfmodel!(bus, :g1 => pfPV(P=0.2, V=1.01))
    pfm = @test_logs (:warn, r"ComponentPostprocessing of its own") rebuilt(bus)
    @test !(nostep in pfcallbacks(pfm))
    nw = Network([plain_bus(1, pfSlack(V=1.0)), bus, plain_bus(3, pfPQ(P=-0.5, Q=0))], triangle())
    @test_logs powerflow_model(nw; warn=false)
end

# Made by hand on a compiled bus, nothing generates them. A rebuild keeps the formulas which
# still apply and loses the pf callbacks, with a warning.
handmade(pfs, idx, ctx) = []
byhand_init(ns) = InitFormula((o, u) -> (o[Symbol(ns, "₊Q")] = 0.0), [Symbol(ns, "₊Q")], [Symbol(ns, "₊P")])
byhand_guess(ns) = GuessFormula((o, u) -> (o[Symbol(ns, "₊terminal₊i_i")] = 0.0), [Symbol(ns, "₊terminal₊i_i")], Symbol[])
initialized(vm) = has_initformula(vm) ? reduce(vcat, [f.outsym for f in get_initformulas(vm)]) : Symbol[]

@testset "a control keeps formulas added by hand, but not pf callbacks" begin
    hub = compile_bus(MTKBus(tagged(:sh), PQConstraint(; P=-0.1, Q=0, name=:ld)); vidx=2, name=:hub2)
    add_pfcallback!(hub, handmade)
    add_initformula!(hub, byhand_init(:ld))
    add_guessformula!(hub, byhand_guess(:ld))
    specs = [1 => pfSlack(V=1.0), 2 => pfPV(P=0.2, V=1.01), 2 => pfPV(P=0.2, V=1.01), 3 => pfPQ(P=-0.5, Q=0)]
    hubs = [compile_bus(MTKBus(); vidx=1, name=:hub1), hub, compile_bus(MTKBus(); vidx=3, name=:hub3)]
    pfm = @test_logs (:warn, r"pf callback") powerflow_model(hub_network(specs; hubs))[VIndex(2)]
    @test :vctrl₊V in psym(pfm)

    # what the bus generates and the limiter of the control once, the formulas added by hand once
    @test !(handmade in pfcallbacks(pfm))
    @test count(==(nostep), pfcallbacks(pfm)) == 1
    @test count(cb -> cb isa PowerDynamics.VControlLimiter, pfcallbacks(pfm)) == 1
    @test count(==(:ld₊Q), initialized(pfm)) == 1
    @test sort(guessed(pfm)) == [:ld₊terminal₊i_i, :sh₊terminal₊i_r]
end

@testset "a swap keeps formulas added by hand which still apply" begin
    bus = compile_bus(MTKBus(PQConstraint(; P=0, Q=0, name=:g1), PQConstraint(; P=-0.1, Q=0, name=:ld)); vidx=2, name=:bus2)
    add_initformula!(bus, byhand_init(:ld))
    add_guessformula!(bus, byhand_guess(:ld))
    # everything which touches the swapped injector goes with it, even where the unit has a
    # symbol of the same name
    add_initformula!(bus, byhand_init(:g1))
    add_guessformula!(bus, byhand_guess(:g1))
    add_initformula!(bus, InitFormula((o, u) -> (o[:ld₊P] = u[:g1₊P]), [:ld₊P], [:g1₊P]))
    set_pfmodel!(bus, :g1 => pfPV(P=0.2, V=1.01))
    pfm = @test_logs rebuilt(bus)

    @test count(==(:ld₊Q), initialized(pfm)) == 1
    @test count(==(:ld₊terminal₊i_i), guessed(pfm)) == 1
    @test !(:ld₊P in initialized(pfm))
    @test !(:g1₊Q in initialized(pfm))
    @test !(:g1₊terminal₊i_i in guessed(pfm))
end

@testset "a swap warns about pf callbacks added by hand" begin
    # A swap drops them, it cannot tell what they touch. The bus also has a generated
    # callback, which is no reason to warn whether its injector is swapped or kept.
    function bus2()
        bus = compile_bus(MTKBus(tagged(:sh), PQConstraint(; P=0, Q=0, name=:g1)); vidx=2, name=:bus2)
        add_pfcallback!(bus, handmade)
        bus
    end
    bus = bus2()
    set_pfmodel!(bus, :sh => pfPQ(P=0.1, Q=0))
    pfm = @test_logs (:warn, r"pf callback") rebuilt(bus)
    @test isempty(pfcallbacks(pfm))

    bus = bus2()
    set_pfmodel!(bus, :g1 => pfPV(P=0.2, V=1.01))
    pfm = @test_logs (:warn, r"pf callback") rebuilt(bus)
    @test nostep in pfcallbacks(pfm)
    @test !(handmade in pfcallbacks(pfm))

    nw = Network([plain_bus(1, pfSlack(V=1.0)), bus, plain_bus(3, pfPQ(P=-0.5, Q=0))], triangle())
    @test_logs powerflow_model(nw; warn=false)
end


# ======================================================================== F. dynamic init

# The dynamic init from the solved powerflow. Bus 2 carries the units under test, bus 1
# is the slack and bus 3 a load.

# a bus whose free PQ injector takes whatever the spec of the whole bus injects
function free_bus(i, spec)
    vm = compile_bus(MTKBus(PQConstraint(; name=:inj)); vidx=i, name=Symbol(:bus, i))
    set_pfmodel!(vm, spec)
    vm
end
function grid(bus2)
    Network([free_bus(1, pfSlack(V=1.02)), bus2, free_bus(3, pfPQ(P=-0.8, Q=-0.2))], triangle())
end
bus2(injectors...) = compile_bus(MTKBus(injectors...); vidx=2, name=:bus2)

#= needs PDL models, back with the PDL merge
# a classical machine with the mechanical power as free parameter, so its init formulas set it
function GenPm(name; H)
    @named gen = GENCLS(; H)
    @named terminal = Terminal()
    @parameters Pm
    eqs = [gen.P_m ~ Pm, connect(terminal, gen.terminal)]
    System(eqs, t, [], [Pm]; systems=[gen, terminal], name)
end
=#

# a PQ injection behind a lag, with free P and Q which init formulas take from the terminal
function LagPQ(name; T=0.1)
    @named terminal = Terminal()
    @parameters P Q
    @variables Pf(t) [guess=0] Qf(t) [guess=0]
    u_r, u_i, i_r, i_i = terminal.u_r, terminal.u_i, terminal.i_r, terminal.i_i
    u2 = u_r^2 + u_i^2
    eqs = [Dt(Pf) ~ (P - Pf)/T,
           Dt(Qf) ~ (Q - Qf)/T,
           i_r ~ (Pf*u_r + Qf*u_i)/u2,
           i_i ~ (Pf*u_i - Qf*u_r)/u2]
    sys = System(eqs, t, [Pf, Qf], [P, Q]; systems=[terminal], name)
    set_initf(sys, P => u_r*i_r + u_i*i_i, Q => u_i*i_r - u_r*i_i; weak=true, optional=true)
end

# a PQ injector with free P and Q and no init formulas
FreePQ(name) = PQConstraint(; name)

# the keys of vertex `i` in one of the dicts of `pf_overrides`
vkeys(dict, i) = Set(k.subidx for k in keys(dict) if k isa VIndex && k.compidx == i)
# the defaults of `pf_overrides` beyond the interface values
beyond_interface(c, pfs) = Dict(k => v for (k, v) in c.default_overrides if !haskey(interface_values(pfs), k))
terminal_keys(name) = [Symbol(name, :₊terminal₊, x) for x in (:u_r, :u_i, :i_r, :i_i)]
# the terminal voltage is the busbar voltage, so of a pinned terminal only the current is new
terminal_currents(name) = [Symbol(name, :₊terminal₊, x) for x in (:i_r, :i_i)]
below(name, keys) = Set(k for k in keys if startswith(string(k), string(name, :₊)))

# active and reactive power out of the terminal `term` of an injector
function power(s, i, term)
    u = s[VIndex(i, Symbol(term, :₊u_r))] + im*s[VIndex(i, Symbol(term, :₊u_i))]
    iinj = s[VIndex(i, Symbol(term, :₊i_r))] + im*s[VIndex(i, Symbol(term, :₊i_i))]
    u * conj(iinj)
end

#= needs PDL models, back with the PDL merge
# a machine replaced by pfPV next to a retained injector, whose P and Q are only set on the
# powerflow side
function machine_grid()
    bus = bus2(GenPm(:g1; H=3.0), LagPQ(:g2))
    set_default!(bus, :g1₊gen₊X′_d, 0.3)
    set_default!(bus, :g1₊gen₊D, 0.0)
    set_pfmodel!(bus, :g1 => pfPV(P=0.4, V=1.01))
    nw = grid(bus)
    pfnw = powerflow_model(nw)
    set_default!(pfnw[VIndex(2)], :g2₊P, 0.2)
    set_default!(pfnw[VIndex(2)], :g2₊Q, 0.05)
    pfs = solve_powerflow(nw; pfnw, verbose=false)
    nw, pfs
end

@testset "a replaced machine next to a retained injector" begin
    nw, pfs = machine_grid()
    c = pf_overrides(nw, pfs)
    extra = beyond_interface(c, pfs)
    # Both injectors have their partner, so both terminals are pinned. Nothing of the spec's own
    # model reaches the machine. P and Q of the retained injector have no default in the dynamic
    # model, so like the states they are only guesses.
    @test c.kinds[VIndex(2)] == :injectors
    @test vkeys(extra, 2) == Set([terminal_currents(:g1); terminal_currents(:g2)])
    # the interface of every component is among the defaults, and everything sits on canonical symbols
    @test all(c.default_overrides[k] == v for (k, v) in interface_values(pfs))
    @test canonicalize_overrides(nw, c.default_overrides; what=:default) == c.default_overrides
    @test extra[VIndex(2, :g1₊terminal₊i_r)] == pfs[VIndex(2, :g1₊terminal₊i_r)]
    @test isempty(below(:g1, vkeys(c.guess_overrides, 2)))
    @test c.guess_overrides[VIndex(2, :g2₊P)] == 0.2
    @test vkeys(c.guess_overrides, 2) == Set([:g2₊Pf, :g2₊Qf, :g2₊P, :g2₊Q])
    # a whole-vertex spec shares nothing
    @test c.kinds[VIndex(1)] == :whole
    @test isempty(vkeys(extra, 1)) && isempty(vkeys(c.guess_overrides, 1))

    s0 = initialize_from_pf(nw; pfs, verbose=false)
    @test s0[VIndex(2, :g1₊Pm)] ≈ 0.4 atol=1e-8
    @test s0[VIndex(2, :g2₊P)] ≈ 0.2 atol=1e-8
    @test power(s0, 2, :g1₊terminal) ≈ power(pfs, 2, :g1₊terminal) atol=1e-8
    @test power(s0, 2, :g2₊terminal) ≈ power(pfs, 2, :g2₊terminal) atol=1e-8
end
=#

@testset "replaced injectors without init formulas" begin
    bus = bus2(FreePQ(:g1), FreePQ(:g2))
    set_pfmodel!(bus, [:g1 => pfPV(P=0.4, V=1.01), :g2 => pfPQ(P=0.1, Q=0.05)])
    nw = grid(bus)
    pfs = solve_powerflow(nw; verbose=false)

    # only the terminal currents pin the split, as constraints of the init
    extra = beyond_interface(pf_overrides(nw, pfs), pfs)
    @test vkeys(extra, 2) == Set([terminal_currents(:g1); terminal_currents(:g2)])
    s0 = initialize_from_pf(nw; pfs, verbose=false)
    @test s0[VIndex(2, :g1₊P)] ≈ 0.4 atol=1e-8
    @test s0[VIndex(2, :g1₊Q)] ≈ imag(power(pfs, 2, :g1₊terminal)) atol=1e-8
    @test s0[VIndex(2, :g2₊P)] ≈ 0.1 atol=1e-8
    @test s0[VIndex(2, :g2₊Q)] ≈ 0.05 atol=1e-8
end

@testset "a replaced injector with a differently named terminal" begin
    function behind_port(name)
        @named port = Terminal()
        inner = FreePQ(:inner)
        sys = System([connect(port, inner.terminal)], t, [], []; name, systems=[port, inner])
        set_injector_terminal(sys, :port)
    end
    bus = bus2(behind_port(:g1), FreePQ(:g2))
    set_pfmodel!(bus, [:g1 => pfPV(P=0.4, V=1.01), :g2 => pfPQ(P=0.1, Q=0.05)])
    nw = grid(bus)
    pfs = solve_powerflow(nw; verbose=false)

    extra = beyond_interface(pf_overrides(nw, pfs), pfs)
    @test extra[VIndex(2, :g1₊port₊i_r)] == pfs[VIndex(2, :g1₊terminal₊i_r)]
    @test !haskey(extra, VIndex(2, :g1₊terminal₊i_r))
    s0 = initialize_from_pf(nw; pfs, verbose=false)
    @test s0[VIndex(2, :g1₊inner₊P)] ≈ 0.4 atol=1e-8
    @test s0[VIndex(2, :g2₊P)] ≈ 0.1 atol=1e-8
end

#= needs PDL models, back with the PDL merge
@testset "a switched shunt carries what the powerflow stepped" begin
    @named load = PQConstraint(; P=-0.8, Q=-0.5)
    sh = SwitchedShunt(; name=:sh, sections=0, G_sec=0, B_sec=0.1, max_sections=5,
                       V0=1.0, d=0.01, τ1=1)
    function grid3()
        bus3 = compile_bus(MTKBus(load, sh); vidx=3, name=:bus3)
        vms = [free_bus(1, pfSlack(V=1.0)), free_bus(2, pfPQ(P=0.3, Q=0)), bus3]
        Network(vms, triangle())
    end
    nw = grid3()
    pfs = solve_powerflow(nw; verbose=false)
    sections = pfs.p.v[3, :sh₊sections]
    @test sections >= 1

    # only what differs from the dynamic defaults travels: not the load or the lines, and not
    # the stepper memory, which has no default
    extra = beyond_interface(pf_overrides(nw, pfs), pfs)
    @test extra == Dict(VIndex(3, :sh₊sections) => sections)

    s0 = initialize_from_pf(nw; pfs, verbose=false)
    @test s0.p.v[3, :sh₊sections] == sections
    @test s0.p.v[3, :sh₊ctrl₊_t_next] == Inf

    # the mutating init keeps the sections in the snapshot, the default stays as it was set up
    nw = grid3()
    @test beyond_interface(pf_overrides(nw, pfs), pfs) == extra
    s0 = initialize_from_pf!(nw; pfs, verbose=false)
    @test s0.p.v[3, :sh₊sections] == sections
    @test s0.p.v[3, :sh₊ctrl₊_t_next] == Inf
    @test get_default(nw[VIndex(3)], :sh₊sections) == 0
    @test NWState(nw).p.v[3, :sh₊sections] == sections
end
=#

@testset "a line switched off by hand in pfs0" begin
    nw = grid(bus2(FreePQ(:g1)))
    set_pfmodel!(nw[VIndex(2)], pfPQ(P=0.3, Q=0.1))
    pfnw = powerflow_model(nw)
    pfs0 = NWState(pfnw; guess=true)
    pfs0.p.e[3, :pi₊active] = 0
    pfs = solve_powerflow(nw; pfnw, pfs0, verbose=false)
    @test beyond_interface(pf_overrides(nw, pfs), pfs) == Dict(EIndex(3, :pi₊active) => 0)

    s0 = initialize_from_pf!(nw; pfs, verbose=false)
    @test s0.p.e[3, :pi₊active] == 0
    @test s0[EIndex(3, :dst₊i_r)] == 0
    @test NWState(nw).p.e[3, :pi₊active] == 0
end

@testset "a default which only the powerflow model has differently" begin
    # the pf vertex is a rebuilt copy, so its default can be set apart from the dynamic one
    bus = bus2(FreePQ(:g1), PQConstraint(; P=0.1, Q=0.05, name=:g2))
    set_pfmodel!(bus, :g1 => pfPV(P=0.4, V=1.01))
    nw = grid(bus)
    pfnw = powerflow_model(nw)
    set_default!(pfnw[VIndex(2)], :g2₊P, 0.2)
    pfs = solve_powerflow(nw; pfnw, verbose=false)

    c = pf_overrides(nw, pfs)
    @test c.default_overrides[VIndex(2, :g2₊P)] == 0.2
    @test !haskey(c.default_overrides, VIndex(2, :g2₊Q))
    @test !haskey(c.guess_overrides, VIndex(2, :g2₊Q))
    s0 = initialize_from_pf(nw; pfs, verbose=false)
    @test s0[VIndex(2, :g2₊P)] == 0.2
end

@testset "a powerflow network which was built elsewhere" begin
    # what is shared is found by comparing the models, not from the declared pfmodel. The
    # powerflow comes from a second network, in which g2 is the same model with another P.
    function elsewhere(g2)
        bus = bus2(FreePQ(:g1), g2)
        set_pfmodel!(bus, :g1 => pfPV(P=0.4, V=1.01))
        grid(bus)
    end
    nw = elsewhere(PQConstraint(; P=0.1, Q=0.05, name=:g2))
    other = elsewhere(PQConstraint(; P=0.2, Q=0.05, name=:g2))
    pfs = solve_powerflow(other; verbose=false)
    extra = beyond_interface(pf_overrides(nw, pfs), pfs)
    @test vkeys(extra, 2) == Set([terminal_currents(:g1); terminal_currents(:g2); :g2₊P])
    s0 = initialize_from_pf(nw; pfs, verbose=false)
    @test s0[VIndex(2, :g2₊P)] == 0.2

    # another model under the same name, with parameters of the same name: only its terminal
    other = elsewhere(LagPQ(:g2))
    pfnw = powerflow_model(other)
    set_default!(pfnw[VIndex(2)], :g2₊P, 0.2)
    set_default!(pfnw[VIndex(2)], :g2₊Q, 0.05)
    pfs = solve_powerflow(other; pfnw, verbose=false)
    c = pf_overrides(nw, pfs)
    @test vkeys(beyond_interface(c, pfs), 2) == Set([terminal_currents(:g1); terminal_currents(:g2)])
    @test isempty(vkeys(c.guess_overrides, 2))
end

@testset "a bus whose injectors differ between the two sides is replaced as a whole" begin
    # The powerflow model only knows the load, under the name the dynamic model uses, with the
    # machine's share added by hand. So not every injector has a partner and nothing below the
    # bus travels, although the load is the same model.
    bus = bus2(FreePQ(:g1), PQConstraint(; P=-0.3, Q=-0.1, name=:load))
    pfload = PQConstraint(; P=0.1, Q=0.0, name=:load)
    set_pfmodel!(bus, compile_bus(MTKBus(pfload); vidx=2, name=:bus2))
    nw = grid(bus)
    pfs = solve_powerflow(nw; verbose=false)

    c = pf_overrides(nw, pfs)
    @test c.kinds[VIndex(2)] == :whole
    @test c.nearmisses == [:bus2]
    @test isempty(vkeys(beyond_interface(c, pfs), 2)) && isempty(vkeys(c.guess_overrides, 2))
    # the bus balance leaves the difference to the machine
    s0 = initialize_from_pf(nw; pfs, verbose=false)
    @test s0[VIndex(2, :load₊P)] == -0.3
    @test s0[VIndex(2, :g1₊P)] ≈ 0.4 atol=1e-8
end

@testset "a spec for the whole vertex and an explicit powerflow model" begin
    # a satellite replaced by a spec and one with an explicit powerflow model
    function satellite(i, pfmodel)
        vm = compile_bus(MTKBus(FreePQ(:inj)); current_source=true, vidx=i, name=Symbol(:sat, i))
        set_pfmodel!(vm, pfmodel)
        vm
    end
    explicit = compile_bus(MTKBus(PQConstraint(; P=0.1, Q=0.02, name=:inj));
                           current_source=true, vidx=5, name=:sat5)
    hubs = [compile_bus(MTKBus(); vidx=i, name=Symbol(:hub, i)) for i in 1:3]
    loop(src, dst) = LoopbackConnection(; potential=[:u_r, :u_i], flow=[:i_r, :i_i], src, dst)
    sats = [satellite(4, pfSlack(V=1.02)), satellite(5, explicit),
            satellite(6, pfPQ(P=-0.6, Q=-0.1))]
    vms = [hubs; sats]
    nw = Network(vms, [triangle(); loop(4, 1); loop(5, 2); loop(6, 3)])
    pfs = solve_powerflow(nw; verbose=false)

    c = pf_overrides(nw, pfs)
    extra = beyond_interface(c, pfs)
    # a spec for the whole vertex shares nothing with it
    @test all(isempty(vkeys(d, i)) for d in (extra, c.guess_overrides) for i in (4, 6))
    # the explicit model has the same injector with P and Q given, which the dynamic one leaves
    # free. The powerflow ran with them, so they are given in the init too.
    @test vkeys(extra, 5) == Set([:inj₊P, :inj₊Q])
    @test extra[VIndex(5, :inj₊Q)] == 0.02
    @test isempty(vkeys(c.guess_overrides, 5))
    s0 = initialize_from_pf(nw; pfs, verbose=false)
    @test s0[VIndex(5, :inj₊P)] ≈ 0.1 atol=1e-8
    @test s0[VIndex(6, :inj₊P)] ≈ -0.6 atol=1e-8
    @test s0[VIndex(6, :inj₊Q)] ≈ -0.1 atol=1e-8
end

# bus 3 has no spec, its dynamic model is its own powerflow model, like the lines
function own_pf_grid(; load=PQConstraint(; P=-0.5, Q=-0.1, name=:load), Vbase=nothing)
    kw = isnothing(Vbase) ? (;) : (; Vbase)
    function gen_bus(i, spec)
        vm = compile_bus(MTKBus(PQConstraint(; name=:g)); vidx=i, name=Symbol(:bus, i), kw...)
        set_pfmodel!(vm, spec)
        vm
    end
    bus3 = compile_bus(MTKBus(load); vidx=3, name=:bus3, kw...)
    Network([gen_bus(1, pfSlack(V=1.02)), gen_bus(2, pfPQ(P=-0.8, Q=-0.2)), bus3], triangle())
end
components(nw) = [nw.im.vertexm; nw.im.edgem]
# the model as it was set up: which symbols have a default or a guess, and their values
authored(nw) = [(get_defaults_dict(cm), get_guesses_dict(cm)) for cm in components(nw)]

@testset "the powerflow network shares no component with the dynamic one" begin
    nw = own_pf_grid()
    initialize_from_pf!(nw; verbose=false)
    pfnw = powerflow_model(nw)
    @test !any(pfm === cm for (pfm, cm) in zip(components(pfnw), components(nw)))
    # the copies are the model without the result of the init
    @test all(isnothing(NetworkDynamics.init_snapshot(pfm)) for pfm in components(pfnw))
    @test all(!isnothing(NetworkDynamics.init_snapshot(cm)) for cm in components(nw))
    @test authored(pfnw)[3:end] == authored(nw)[3:end]
    # so a change on the powerflow side stays there
    set_default!(pfnw[EIndex(1)], :pi₊R, 0.02)
    @test get_default(nw[EIndex(1)], :pi₊R) == 0.01
end

@testset "an explicit powerflow model goes into the powerflow network as a copy" begin
    nw = own_pf_grid()
    explicit = compile_bus(MTKBus(PQConstraint(; P=-0.5, Q=-0.1, name=:load)); name=:bus3)
    set_pfmodel!(nw[VIndex(3)], explicit)
    explicit_line = line(1, 2)
    set_pfmodel!(nw[EIndex(1)], explicit_line)
    pfnw = powerflow_model(nw)
    @test pfnw[VIndex(3)] !== explicit
    @test pfnw[EIndex(1)] !== explicit_line
    # so an edit on the powerflow network does not reach the dynamic one
    set_default!(pfnw[VIndex(3)], :load₊P, -0.7)
    @test get_default(explicit, :load₊P) == -0.5
    @test get_default(powerflow_model(nw)[VIndex(3)], :load₊P) == -0.5
end

@testset "a mutating init twice is the same as once" begin
    nw = own_pf_grid()
    before = authored(nw)
    s0 = initialize_from_pf!(nw; verbose=false)
    # the result is a snapshot, the model itself is as it was
    @test authored(nw) == before
    @test !has_default(nw[VIndex(1)], :busbar₊u_r)
    @test get_initial_state(nw[VIndex(1)], :busbar₊u_r) == s0[VIndex(1, :busbar₊u_r)]
    @test uflat(NWState(nw)) == uflat(s0)
    @test isequal(pflat(NWState(nw)), pflat(s0))

    pfs1 = solve_powerflow(nw; verbose=false)
    s1 = initialize_from_pf!(nw; verbose=false)
    @test authored(nw) == before
    @test uflat(s1) == uflat(s0)
    @test isequal(pflat(s1), pflat(s0))
    # the second powerflow started from the model, not from the first result
    fresh = solve_powerflow(own_pf_grid(); verbose=false)
    @test uflat(pfs1) == uflat(fresh)
    @test_throws ArgumentError initialize_from_pf!(nw; verbose=false, writeback=:traditional)
end

@testset "a parameter changed in pfs0 holds for that run" begin
    nw = own_pf_grid()
    pfnw = powerflow_model(nw)
    pfs0 = NWState(pfnw; guess=:states)
    pfs0.p.e[3, :pi₊active] = 0
    pfs0.p.v[3, :load₊P] = -0.7
    pfs = solve_powerflow(nw; pfnw, pfs0, verbose=false)
    s0 = initialize_from_pf!(nw; pfs, verbose=false)
    @test s0.p.e[3, :pi₊active] == 0
    @test s0.p.v[3, :load₊P] == -0.7
    @test NWState(nw).p.e[3, :pi₊active] == 0
    # the model keeps its own values, so the next run is back at them
    @test get_default(nw[EIndex(3)], :pi₊active) == 1
    @test get_default(nw[VIndex(3)], :load₊P) == -0.5
    s1 = initialize_from_pf!(nw; verbose=false)
    @test s1.p.e[3, :pi₊active] == 1
    @test s1.p.v[3, :load₊P] == -0.5
end

@testset "a free parameter given in pfs0 is pinned for that run" begin
    # P and Q of the load have no default, so the powerflow needs them from pfs0
    nw = own_pf_grid(; load=PQConstraint(; name=:load))
    pfnw = powerflow_model(nw)
    pfs0 = NWState(pfnw; guess=:states)
    @test isnan(pfs0.p.v[3, :load₊P])
    pfs0.p.v[3, :load₊P] = -0.5
    pfs0.p.v[3, :load₊Q] = -0.1
    pfs = solve_powerflow(nw; pfnw, pfs0, verbose=false)

    # the powerflow ran with them fixed, so they are defaults of the init and not guesses
    c = pf_overrides(nw, pfs)
    @test c.default_overrides[VIndex(3, :load₊P)] == -0.5
    @test c.default_overrides[VIndex(3, :load₊Q)] == -0.1
    @test isempty(vkeys(c.guess_overrides, 3))
    s0 = initialize_from_pf!(nw; pfs, verbose=false)
    @test s0.p.v[3, :load₊P] == -0.5
    @test !has_default(nw[VIndex(3)], :load₊P)
    @test get_initial_state(nw[VIndex(3)], :load₊P) == -0.5
    # the next powerflow does not know them any more
    @test isnan(NWState(powerflow_model(nw); guess=:states).p.v[3, :load₊P])
end

@testset "a line reused under buses with another Vbase" begin
    nw = own_pf_grid(; Vbase=110)
    s0 = initialize_from_pf!(nw; verbose=false)
    @test s0.p.e[1, :dst₊Vbase] == 110
    # the lines carry the snapshot of the first init, which holds the old base of their ends
    lines = [copy(nw[EIndex(i)]) for i in 1:3]
    nw2 = Network(components(own_pf_grid(; Vbase=220))[1:3], lines)
    s2 = initialize_from_pf!(nw2; verbose=false)
    @test s2.p.e[1, :dst₊Vbase] == 220
    @test uflat(s2) ≈ uflat(s0)
end

@testset "a component initialized the traditional way is refused" begin
    nw = own_pf_grid()
    pfs = solve_powerflow(nw; verbose=false)
    interface = Dict(idx.subidx => v for (idx, v) in interface_values(pfs) if idx == VIndex(3, idx.subidx))
    @test_logs (:warn, r"switches its style") initialize_component!(nw[VIndex(3)];
        default_overrides=interface, writeback=:traditional, verbose=false)
    @test has_default(nw[VIndex(3)], :busbar₊u_r)
    @test_throws "traditional writeback" powerflow_model(nw)
    @test_throws "bus3" initialize_from_pf!(nw; verbose=false)
    # also with the powerflow passed in
    @test_throws "traditional writeback" initialize_from_pf(nw; pfs, verbose=false)
    # nor can it serve as template
    @test_throws "traditional writeback" compile_bus(nw[VIndex(3)])
end

@testset "init values on a component without style are refused" begin
    nw = own_pf_grid()
    bus3 = nw[VIndex(3)]
    NetworkDynamics.delete_writeback_style!(bus3)
    set_init!(bus3, :busbar₊u_r, 1.0)
    @test_throws "without writeback style" powerflow_model(nw)
    strip_inits!(bus3)
    @test powerflow_model(nw) isa Network

    # an explicit powerflow model is checked too
    nw = own_pf_grid()
    pfm = compile_bus(MTKBus(PQConstraint(; P=-0.5, Q=-0.1, name=:load)); name=:bus3)
    NetworkDynamics.delete_writeback_style!(pfm)
    set_init!(pfm, :busbar₊u_r, 1.0)
    set_pfmodel!(nw[VIndex(3)], pfm)
    @test_throws "bus3" powerflow_model(nw)
end

#= needs PDL models, back with the PDL merge
@testset "the mutating init keeps the powerflow values in the snapshot" begin
    nw, pfs = machine_grid()
    vm = nw[VIndex(2)]
    s0 = initialize_from_pf!(nw; pfs, verbose=false)
    @test isequal(uflat(NWState(nw)), uflat(s0))
    @test isequal(pflat(NWState(nw)), pflat(s0))

    # interface values and terminal pins are kept in the snapshot, not as defaults
    @test !has_default(vm, :busbar₊u_r)
    @test get_initial_state(vm, :busbar₊u_r) == pfs[VIndex(2, :busbar₊u_r)]
    @test get_initial_state(vm, :busbar₊i_r) ≈ s0[VIndex(2, :busbar₊i_r)]
    @test get_initial_state(nw[EIndex(1)], :dst₊i_r) ≈ s0[EIndex(1, :dst₊i_r)]
    @test get_initial_state(vm, :g1₊terminal₊i_r) ≈ s0[VIndex(2, :g1₊terminal₊i_r)]
    # the states went in as guesses, so they are solved values
    @test get_guess(vm, :g2₊Pf) == pfs[VIndex(2, :g2₊Pf)]
    @test !has_default(vm, :g2₊Pf)
    @test get_initial_state(vm, :g2₊P) ≈ 0.2 atol=1e-8
    # defaults from before are kept
    @test get_default(vm, :g1₊gen₊X′_d) == 0.3
    @test get_default(nw[EIndex(1)], :pi₊X) == 0.1
end

@testset "without the carryover the injector terminals are still pinned" begin
    nw, pfs = machine_grid()
    # the free P and Q of g2 have their guesses only from the carryover
    guesses = Dict(VIndex(2, :g2₊P) => 0.2, VIndex(2, :g2₊Q) => 0.05)
    s0 = initialize_from_pf(nw; pfs, verbose=false, carryover=false, guess_overrides=guesses)
    for s in [terminal_keys(:g1); terminal_keys(:g2)]
        @test s0[VIndex(2, s)] ≈ pfs[VIndex(2, s)] atol=1e-8
    end
end

@testset "a user override on an alias replaces the powerflow value" begin
    nw, pfs = machine_grid()
    # g2₊terminal₊u_r is an alias of busbar₊u_r, which the interface values set
    u = pfs[VIndex(2, :busbar₊u_r)] + 1e-9
    overrides = Dict(VIndex(2, :g2₊terminal₊u_r) => u)
    s0 = initialize_from_pf!(nw; pfs, verbose=false, nwtol=1e-6, default_overrides=overrides)
    @test s0[VIndex(2, :busbar₊u_r)] == u
    @test get_initial_state(nw[VIndex(2)], :busbar₊u_r) == u
end
=#

@testset "bases never travel and have to agree" begin
    # A hand-built powerflow model with an injector of the same name, compiled without Vbase, so
    # it has the fallback. It is replaced injector by injector and would share the busbar.
    function hv_grid(pfVbase)
        bus = compile_bus(MTKBus(LagPQ(:g1)); vidx=2, name=:bus2, Vbase=230)
        pfg1 = PQConstraint(; P=0.1, Q=0.0, name=:g1)
        Vbase = isnothing(pfVbase) ? (;) : (; Vbase=pfVbase)
        # the warning of set_pfmodel! is tested below
        set_pfmodel!(bus, compile_bus(MTKBus(pfg1); vidx=2, name=:bus2, Vbase...); warn=false)
        grid(bus)
    end
    nw = hv_grid(nothing)
    pfs = solve_powerflow(nw; verbose=false)
    c = pf_overrides(nw, pfs)
    @test c.kinds[VIndex(2)] == :injectors
    @test pfs[VIndex(2, :busbar₊Vbase)] == PowerDynamics.get_Vbase()
    @test !haskey(c.default_overrides, VIndex(2, :busbar₊Vbase))
    @test_throws "bases of the powerflow differ" initialize_from_pf(nw; pfs, verbose=false)
    # bypassed, the dynamic model keeps its own base
    s0 = @test_logs (:warn, r"bases of the powerflow differ") match_mode=:any begin
        initialize_from_pf(nw; pfs, verbose=false, check=:warn)
    end
    @test s0[VIndex(2, :busbar₊Vbase)] == 230
    # a user override counts as the dynamic value
    overrides = Dict(VIndex(2, :busbar₊Vbase) => PowerDynamics.get_Vbase())
    s0 = initialize_from_pf(nw; pfs, verbose=false, default_overrides=overrides)
    @test s0[VIndex(2, :busbar₊Vbase)] == PowerDynamics.get_Vbase()
    # an override which differs from the powerflow is caught like any other dynamic value
    overrides = Dict(VIndex(2, :busbar₊Vbase) => 110.0)
    @test_throws "bases of the powerflow differ" begin
        initialize_from_pf(nw; pfs, verbose=false, default_overrides=overrides)
    end

    # a Vbase edited in pfs0 leaves the line ends behind, which the solve catches
    pfs0 = NWState(extract_nw(pfs); guess=true)
    pfs0.v[2, :busbar₊Vbase] = 230
    @test_throws "per-unit bases of this network are inconsistent" begin
        solve_powerflow(nw; pfnw=extract_nw(pfs), pfs0, verbose=false)
    end

    # with the base on the powerflow model both agree
    nw = hv_grid(230)
    pfs = solve_powerflow(nw; verbose=false)
    s0 = initialize_from_pf(nw; pfs, verbose=false)
    @test s0[VIndex(2, :busbar₊Vbase)] == 230

    # an explicit powerflow model warns already when it is set
    bus = compile_bus(MTKBus(LagPQ(:g1)); name=:bus2, Vbase=230)
    pfbus = compile_bus(MTKBus(PQConstraint(; P=0.1, Q=0.0, name=:g1)); name=:bus2)
    @test_logs (:warn, r"busbar₊Vbase: 1.0 in the powerflow model, 230") set_pfmodel!(bus, pfbus)
    @test_logs set_pfmodel!(bus, pfbus; warn=false)
    # compile_bus sets the pf model after its defaults, so the check sees the final Vbase
    pfbus230 = compile_bus(MTKBus(PQConstraint(; P=0.1, Q=0.0, name=:g1)); name=:bus2, Vbase=230)
    @test_logs compile_bus(MTKBus(LagPQ(:g1)); name=:bus2, Vbase=230, pf=pfbus230)
    pfline = line(1, 2)
    set_default!(pfline, :systembase₊Sbase, 50)
    @test_logs (:warn, r"systembase₊Sbase") set_pfmodel!(line(1, 2), pfline)

    # a powerflow solved elsewhere is checked on its own too, here with one Sbase off
    bad = copy(pfs)
    bad.v[2, :systembase₊Sbase] = 50
    @test_throws "per-unit bases of this network are inconsistent" begin
        initialize_from_pf(nw; pfs=bad, verbose=false)
    end
end
