#=
A reference fixes the angle or the voltage magnitude of its bus, like a slack. The powerflow
needs one angle reference in the network and at most one voltage reference per bus.

`fixes_angle` and `fixes_voltage` answer that for everything the lowering meets. They mean that
something fixes the angle or voltage of its bus by itself and unconditionally. A shared channel
does not, the lowering decides what becomes of it, and neither does anything which gives up the
voltage at its Q limits.

Channels and controls say it by their type, next to their definitions, and a spec asks its
channels. A model counts if it carries a marker or contains a marked subsystem, a compiled vertex
also by a marker in its own metadata. A recipe asks everything it is made of.
=#

# the markers, as metadata keys of a System
struct AngleReference end
struct VoltageReference end

# the same markers in the metadata of a vertex
vertex_marker_key(::Type{AngleReference}) = :angle_reference
vertex_marker_key(::Type{VoltageReference}) = :voltage_reference

"""
    declare_angle_reference!(vm::VertexModel)
    declare_angle_reference!(nw::Network, idx::VIndex)

Marks a compiled vertex which fixes the voltage angle of its bus by itself, like a slack. The
powerflow needs one angle reference in the network. It knows [`pfSlack`](@ref) and the slack
models of the library, a model of your own has to be marked.

Marking the model before it is compiled, with [`declare_angle_reference`](@ref), is preferred:
the mark then stays with it when other injectors of the bus are replaced for the powerflow. A
mark on the whole vertex is dropped in that case.
"""
function declare_angle_reference!(vm::VertexModel)
    set_metadata!(vm, vertex_marker_key(AngleReference), true)
    vm
end
declare_angle_reference!(nw::Network, idx::NetworkDynamics.VCIndex) = declare_angle_reference!(getcomp(nw, idx))

"""
    declare_angle_reference(sys::System) -> System

A copy of the injector or bus model `sys`, marked as fixing the voltage angle of its bus by
itself, see [`declare_angle_reference!`](@ref).
"""
declare_angle_reference(sys::System) = declare_reference(sys, AngleReference)

"""
    declare_voltage_reference!(vm::VertexModel)
    declare_voltage_reference!(nw::Network, idx::VIndex)

Marks a compiled vertex which fixes the voltage magnitude of its bus by itself. Units which
regulate the voltage of that bus then only inject their reactive power, see
[`SharedV`](@ref). Marking works as for [`declare_angle_reference!`](@ref).
"""
function declare_voltage_reference!(vm::VertexModel)
    set_metadata!(vm, vertex_marker_key(VoltageReference), true)
    vm
end
declare_voltage_reference!(nw::Network, idx::NetworkDynamics.VCIndex) = declare_voltage_reference!(getcomp(nw, idx))

"""
    declare_voltage_reference(sys::System) -> System

A copy of the injector or bus model `sys`, marked as fixing the voltage magnitude of its bus by
itself, see [`declare_voltage_reference!`](@ref).
"""
declare_voltage_reference(sys::System) = declare_reference(sys, VoltageReference)

function declare_reference(sys::System, marker)
    if !(isinjectormodel(sys) || isbusmodel(sys))
        throw(ArgumentError("$(getname(sys)) is neither an injector nor a bus model. Only those, \
                             or a compiled vertex, can be marked as reference."))
    end
    setmetadata(sys, marker, true)
end

# a channel or control fixes nothing unless its type says so
fixes_angle(::PChannel) = false
fixes_voltage(::QChannel) = false
fixes_angle(::PFControl) = false
fixes_voltage(::PFControl) = false

fixes_angle(spec::PowerflowSpec) = fixes_angle(spec.p)
fixes_voltage(spec::PowerflowSpec) = fixes_voltage(spec.q)

fixes_angle(sys::System) = marked(sys, AngleReference) || any(fixes_angle, get_systems(sys))
fixes_voltage(sys::System) = marked(sys, VoltageReference) || any(fixes_voltage, get_systems(sys))

function fixes_angle(vm::VertexModel)
    marked(vm, AngleReference) || has_metadata(vm, :odesystem) && fixes_angle(get_metadata(vm, :odesystem))
end
function fixes_voltage(vm::VertexModel)
    marked(vm, VoltageReference) || has_metadata(vm, :odesystem) && fixes_voltage(get_metadata(vm, :odesystem))
end

fixes_angle(recipe::PFRecipe) = recipe_fixes(fixes_angle, recipe)
fixes_voltage(recipe::PFRecipe) = recipe_fixes(fixes_voltage, recipe)

# Once injectors are replaced, the base no longer counts as a whole, only its injectors do.
function recipe_fixes(trait, recipe)
    if isempty(recipe.replacements)
        basefixes = trait(recipe.base)
    else
        replaced = first.(recipe.replacements)
        kept = [s for s in get_systems(bus_system(recipe.base)) if getname(s) ∉ replaced]
        basefixes = any(trait, kept) || any(trait, last.(recipe.replacements))
    end
    basefixes || any(trait, last.(recipe.controls))
end

marked(sys::System, marker) = ModelingToolkitBase.getmetadata(sys, marker, false)
function marked(vm::VertexModel, marker)
    key = vertex_marker_key(marker)
    has_metadata(vm, key) && get_metadata(vm, key)
end
# marked on the vertex or its bus system, not on one of the injectors
function marked_as_whole(vm::VertexModel, marker)
    sys = bus_system(vm)
    marked(vm, marker) || !isnothing(sys) && marked(sys, marker)
end
