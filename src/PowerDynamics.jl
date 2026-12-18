module PowerDynamics

using Reexport: Reexport, @reexport
@reexport using NetworkDynamics
using NetworkDynamics: SymbolicView, getcomp, is_loopback, _cluster_hub, is_injector, FrozenNWState,
                       structural_hash

using SciMLBase: SciMLBase
using ForwardDiff: ForwardDiff
using LinearAlgebra: LinearAlgebra
using Graphs: nv, ne, connected_components, all_neighbors
using ArgCheck: @argcheck
using Accessors: @set
using SymbolicIndexingInterface: SymbolicIndexingInterface as SII
using MacroTools: postwalk, @capture

using ModelingToolkitBase: ModelingToolkitBase, @connector, @named, @component, extend,
                           System, getname, unknowns, get_name, t_nounits as t, Equation,
                           mtkcompile, setmetadata, get_systems, get_variables, Connection,
                           unwrap_const, Flow
using ModelingToolkitBase: @variables, @parameters, @unpack, Num, System, Equation, connect
using Symbolics: Symbolics
using SciMLBase: SciMLBase

# imports to load sparsity extensions
using SparseConnectivityTracer: SparseConnectivityTracer
using SparseMatrixColorings: SparseMatrixColorings

export Terminal, BusBar, LineEnd, SystemBase
export MTKBus, MTKLine, CompositeInjector, Ibase, Zbase, Ybase
export get_Sbase, get_ωbase, get_fbase, get_Vbase
export set_Sbase!, set_ωbase!, set_fbase!, set_Vbase!
include("modeling_tools.jl")

export isinjectormodel, isbusmodel, isbranchmodel, islinemodel
export get_injector_terminal, injector_terminal, set_injector_terminal
include("interfaces.jl")

export refine_timeseries, unwrap_deg, unwrap_rad
include("utils.jl")
include("Library/Library.jl")
using .Library

export compile_line, compile_bus
export simplify_mtkline, simplify_mtkbus
include("network_components.jl")

export PFProposal, PFSwitchingError, powerflow_model
include("powerflow/powerflow.jl")

export PowerflowSpec, pfSlack, pfPV, pfPQ
include("powerflow/specs.jl")

export declare_angle_reference!, declare_angle_reference
export declare_voltage_reference!, declare_voltage_reference
include("powerflow/references.jl")

include("powerflow/lowering.jl")

include("powerflow/compile.jl")

export solve_powerflow
include("powerflow/solve.jl")

export initialize_from_pf!, initialize_from_pf
include("powerflow/to_dynamic.jl")

include("powerflow/limits.jl")
include("powerflow/channels_p.jl")
include("powerflow/channels_q.jl")
include("powerflow/controls.jl")

using DataFrames: DataFrame
using OrderedCollections: OrderedDict
export show_powerflow, check_base_consistency
include("powerflow/pfutils.jl")

export PFInitConstraint, @pfinitconstraint, PFInitFormula, @pfinitformula
include("powerflow/pfinitformulas.jl")

export has_pfmodel, get_pfmodel, set_pfmodel!, delete_pfmodel!
export add_pfinitconstraint!, add_pfinitformula!
export set_pfinitconstraint!, set_pfinitformula!
export has_pfinitconstraint, has_pfinitformula
export get_pfinitconstraints, get_pfinitformulas
export delete_pfinitconstraints!, delete_pfinitformulas!
export add_pfcallback!, set_pfcallback!, has_pfcallback, get_pfcallbacks, delete_pfcallbacks!
include("powerflow/metadata.jl")

function __init__()
    # Global settings a cached component body could read while building a model
    NetworkDynamics.register_cache_context!(:PowerDynamics_bases,
        () -> (get_Sbase(), get_ωbase(), get_Vbase()))
    NetworkDynamics.register_cache_context!(:PowerDynamics_config,
        () -> (get_saturation_config(), get_callback_verbosity()))
end

using PrecompileTools: @compile_workload
@compile_workload begin
    include("precompile_workload.jl")
end

end
