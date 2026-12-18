# API

The following functions are designed for public use.

## Modeling Tools

### Connectors and Base Components
```@docs
Terminal
BusBar
LineEnd
SystemBase
```

### Global Per-Unit Bases
```@docs
get_Sbase
set_Sbase!
get_ωbase
set_ωbase!
get_fbase
set_fbase!
get_Vbase
set_Vbase!
```

### Bus and Line Construction
```@docs
MTKBus
MTKLine
CompositeInjector
```

### Base Unit Calculations
```@docs
Ibase
Zbase
Ybase
```

## Network Components
```@docs
compile_bus
compile_line
simplify_mtkbus
simplify_mtkline
```

## Interface Checking Functions
```@docs
isinjectormodel
isbusmodel
isbranchmodel
islinemodel
```

### Injector Terminal
```@docs
get_injector_terminal
injector_terminal
set_injector_terminal
```

## Power Flow Analysis

### Power Flow Specs
```@docs
pfSlack
pfPV
pfPQ
PowerflowSpec
PowerDynamics.HoldP
PowerDynamics.Sharedδ
PowerDynamics.Refδ
PowerDynamics.HoldQ
PowerDynamics.SharedV
PowerDynamics.RefV
PowerDynamics.QVDroop
PowerDynamics.CapabilityCurve
```

### Power Flow Solution Functions
```@docs
solve_powerflow
initialize_from_pf!
initialize_from_pf
show_powerflow
powerflow_model
check_base_consistency
PFSwitchingError
```

### Power Flow Model Management Functions
```@docs
has_pfmodel
get_pfmodel
set_pfmodel!
delete_pfmodel!
declare_angle_reference!
declare_angle_reference
declare_voltage_reference!
declare_voltage_reference
```

## Power Flow & Initialization

### Constraint Types
```@docs
PFInitConstraint
@pfinitconstraint
PFInitFormula
@pfinitformula
```

### Constraint Management Functions
```@docs
add_pfinitconstraint!
add_pfinitformula!
set_pfinitconstraint!
set_pfinitformula!
has_pfinitconstraint
has_pfinitformula
get_pfinitconstraints
get_pfinitformulas
delete_pfinitconstraints!
delete_pfinitformulas!
```

### Powerflow Callbacks
```@docs
add_pfcallback!
set_pfcallback!
has_pfcallback
get_pfcallbacks
delete_pfcallbacks!
PFProposal
```

## Utils
```@docs
refine_timeseries
unwrap_deg
unwrap_rad
CallbackVerbosity
set_callback_verbosity!
get_callback_verbosity
with_callback_verbosity
SaturationConfig
SaturationConfiguration
set_saturation_config!
get_saturation_config
with_saturation_config
```
