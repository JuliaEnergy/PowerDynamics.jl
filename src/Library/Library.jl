module Library

using ..PowerDynamics: PowerDynamics, Terminal, BusBase, SystemBase, Ibase
using NetworkDynamics: NetworkDynamics, ComponentCondition, ComponentAffect,
                       VertexModel, VIndex, EIndex, NWState,
                       VectorContinuousComponentCallback, DiscreteComponentCallback, ComponentPostprocessing,
                       set_initf, set_mtk_defaults, @cached_component
using ModelingToolkitBase: ModelingToolkitBase, @named, simplify, t_nounits as t, D_nounits as Dt,
                           @component
# needed for @mtkmodel
using ModelingToolkitBase: @variables, @parameters, @unpack, Num, System, Equation, connect, setmetadata
using SciCompDSL: SciCompDSL, @mtkmodel
using ModelingToolkitStandardLibrary.Blocks: RealInput, RealOutput
using SciMLBase: SciMLBase
using Symbolics: Symbolics
using LinearAlgebra: LinearAlgebra
using SparseConnectivityTracer: GradientTracer
using NaNMath: NaNMath
using ScopedValues: ScopedValue, with

export CallbackVerbosity, set_callback_verbosity!, get_callback_verbosity, with_callback_verbosity
export SaturationConfiguration, SaturationConfig, set_saturation_config!, get_saturation_config, with_saturation_config

mutable struct ConfigRef{T}
    val::T
end
Base.getindex(c::ConfigRef) = c.val
Base.setindex!(c::ConfigRef, v) = (c.val = v)
# Allow easy conversion to ConfigRef
Base.convert(::Type{ConfigRef{T}}, config::T) where {T} = ConfigRef(config)

"""
    const CallbackVerbosity = ScopedValue(ConfigRef(true))

Global configuration for callback verbosity during simulation.
Wrapped in `ConfigRef` to enable both global mutation and scoped temporary changes.
Access via [`get_callback_verbosity`](@ref), set via [`set_callback_verbosity!`](@ref)
or [`with_callback_verbosity`](@ref).
"""
const CallbackVerbosity = ScopedValue(ConfigRef(true))
"""
    set_callback_verbosity!(v::Bool)

Sets [`CallbackVerbosity`](@ref) to `v`.
"""
function set_callback_verbosity!(v::Bool)
    CallbackVerbosity[][] = v
end
"""
    get_callback_verbosity() -> Bool

Get the current callback verbosity setting from [`CallbackVerbosity`](@ref).
Returns `true` if callbacks should print messages, `false` otherwise.
"""
get_callback_verbosity() = CallbackVerbosity[][]

"""
    with_callback_verbosity(f, v::Bool)

Execute function `f` with callback verbosity temporarily set to `v`.
The setting is restored after `f` returns.

# Example
```julia
with_callback_verbosity(false) do
    solve(prob, Rodas5P())  # callbacks silenced
end
```

See also [`CallbackVerbosity`](@ref), [`set_callback_verbosity!`](@ref), [`get_callback_verbosity`](@ref).
"""
with_callback_verbosity(f, v::Bool) = with(f, CallbackVerbosity => ConfigRef(v))


"""
    simplify_barrier(x) = x

Symbolicially registers a function that acts as a barrier to simplification.
It does nothing nummericially but is opaque to structural simplify / mtkcompile.
Can be used to prevent unwanted simplifications which might lead to devision by zero.
"""
simplify_barrier(x) = x
Symbolics.@register_symbolic simplify_barrier(x)

"""
    @no_simplify a ~ a + b

Macro to prevent simplification of an equation during mtkcompile.
Transforms the equation to an explicit constraint opaque to structural simplification:

    0 ~ simplify_barrier(rhs - lhs)

where `lhs ~ rhs` is the original equation.
"""
macro no_simplify(ex)
    if ex isa Expr && ex.head == :call && ex.args[1] == :~
        lhs, rhs = ex.args[2], ex.args[3]
        return :(0 ~ $(simplify_barrier)($(esc(rhs)) - $(esc(lhs))))
    else
        throw(ArgumentError("@no_simplify can only be used on equations. Can't handle $ex"))
    end
end

####
#### Slack Models
####
export SlackAlgebraic, SlackDifferential, VariableFrequencySlack

"""
    SlackAlgebraic

Algebraic slack bus that enforces constant real and imaginary voltage components.

$(PowerDynamics.ref_source_file(@__FILE__, @__LINE__))
"""
@component function SlackAlgebraic(; name, defaults...)
    @named busbar = BusBase()
    @named systembase = SystemBase()
    params = @parameters begin
        u_set_r=1, [description="bus d-voltage setpoint"]
        u_set_i=0, [description="bus q-voltage setpoint"]
    end
    eqs = [
        busbar.u_r ~ u_set_r
        busbar.u_i ~ u_set_i
    ]
    sys = System(eqs, t, [], params; systems=[busbar, systembase], name)
    sys = PowerDynamics.declare_angle_reference(sys)
    sys = PowerDynamics.declare_voltage_reference(sys)
    set_mtk_defaults(sys, defaults)
end

"""
    SlackDifferential

Slack bus with differential voltage states, holding voltage constant via zero derivatives.

$(PowerDynamics.ref_source_file(@__FILE__, @__LINE__))
"""
@component function SlackDifferential(; name=:slackdiff, u_init_r=1, u_init_i=0, defaults...)
    @named busbar = BusBase()
    @named systembase = SystemBase()
    params = @parameters begin
        u_init_r = u_init_r, [description="bus d-voltage initial value"]
        u_init_i = u_init_i, [description="bus q-voltage initial value"]
    end
    eqs = [
        Dt(busbar.u_r) ~ 0
        Dt(busbar.u_i) ~ 0
    ]
    sys = System(eqs, t, [], params; systems=[busbar, systembase], name)
    sys = set_initf(sys, busbar.u_r => u_init_r, busbar.u_i => u_init_i)
    set_mtk_defaults(sys, defaults)
end

"""
    VariableFrequencySlack

Slack bus with a dynamic voltage angle driven by a configurable (possibly time-varying) frequency.

$(PowerDynamics.ref_source_file(@__FILE__, @__LINE__))
"""
@component function VariableFrequencySlack(; name, defaults...)
    @named busbar = BusBase()
    @named systembase = SystemBase()
    params = @parameters begin
        V, [guess=1, description="bus voltage magnitude"]
        ω = 1, [description="slack frequency in pu (base ωbase)"]
        ωbase, [bound_to = :systembase₊ωbase, description="System frequency base [rad/s]"]
        ωframe, [bound_to = :systembase₊ωframe, description="Global dq frame speed [pu]"]
    end
    vars = @variables begin
        δ(t), [guess=0, description="voltage angle"]
    end
    eqs = [
        # δ is measured against the global dq frame, hence ωframe (not a setpoint)
        Dt(δ) ~ ωbase*(ω - ωframe)
        busbar.u_r ~ V * cos(δ)
        busbar.u_i ~ V * sin(δ)
    ]
    sys = System(eqs, t, vars, params; systems=[busbar, systembase], name)
    # Its angle drifts with the frequency, so it is no true angle reference. It still takes up
    # the power balance and holds the voltage, so as powerflow model it works like a slack.
    sys = PowerDynamics.declare_angle_reference(sys)
    sys = PowerDynamics.declare_voltage_reference(sys)
    set_mtk_defaults(sys, defaults)
end

####
#### Machine Models
####

export SimpleLag, SimpleLead, LeadLag, Derivative, SimpleGain
export SimpleLagLim, LimIntegrator
export DeadZone
export QUAD_SE, EXP_SE
export ss_to_mtkmodel, siso_tf_to_ss
include("building_blocks.jl")

include("Machines/PSSE_BaseMachine.jl")

# Synchronous Machine Models
export PSSE_GENCLS
include("Machines/PSSE_GENCLS.jl")

export PSSE_GENROU, PSSE_GENROE
include("Machines/PSSE_GENROUND.jl")

export PSSE_GENSAL, PSSE_GENSAE
include("Machines/PSSE_GENSALIENT.jl")

export SauerPaiMachine
include("Machines/SauerPaiMachine.jl")

export Swing
include("Machines/Swing.jl")

export ClassicalMachine
include("Machines/ClassicalMachine.jl")

####
#### Control Systems
####

# Exciters & AVRs
export PSSE_EXST1
include("Controls/EX/PSSE_EXST1.jl")

export PSSE_ESST4B
include("Controls/EX/PSSE_ESST4B.jl")

export PSSE_ESST1A
include("Controls/EX/PSSE_ESST1A.jl")

export PSSE_SCRX
include("Controls/EX/PSSE_SCRX.jl")

export PSSE_IEEET1
include("Controls/EX/PSSE_IEEET1.jl")

export AVRFixed, AVRTypeI
include("Controls/AVRs.jl")

# Governors and Turbines
export PSSE_IEEEG1
include("Controls/GOV/PSSE_IEEEG1.jl")

export PSSE_HYGOV
include("Controls/GOV/PSSE_HYGOV.jl")

export GovFixed, TurbineGovTypeI, TGOV1
include("Controls/Govs.jl")

export PSSE_GGOV1_EXPERIMENTAL
include("Controls/GOV/PSSE_GGOV1.jl")

# Power System Stabilizers (PSS)
export PSSE_IEEEST
include("Controls/PSS/PSSE_IEEEST.jl")

####
#### Load Models
####

export PQLoad, VoltageDependentLoad, ConstantYLoad, ZIPLoad, ConstantCurrentLoad
include("Loads/StaticLoads.jl")

# Static Load Models
export PSSE_Load
include("Loads/PSSE_Load.jl")

####
#### Line Models
####

# Transmission Line Models
export PiLine
include("Branches/PiLine.jl")

export PiLine_fault
include("Branches/PiLine_fault.jl")

export Breaker
include("Branches/Breaker.jl")

export DynamicSeriesRLBranch
include("Branches/DynamicSeriesRLBranch.jl")

####
#### Shunt Models
####
export StaticShunt, DynamicCShunt, DynamicParallelRCShunt
include("Shunts/shunts.jl")

####
#### Fault Models
####

# Ground Fault Models
export RXGroundFault
include("Faults/Faults.jl")

####
#### Renewables
####
export IdealDroopInverter
include("Renewables/IdealDroopInverter.jl")

export ComposableInverter
include("Renewables/ComposableInverter.jl")

####
#### Powerflow models
####
include("powerflow_models.jl")

end
