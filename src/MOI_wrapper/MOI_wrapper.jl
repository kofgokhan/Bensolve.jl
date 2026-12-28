import MathOptInterface as MOI

@enum(_VariableBound, _LOWER, _UPPER, _DOUBLE, _FREE, _FIXED,)

_bounds(s::MOI.GreaterThan{Float64}) = (s.lower, Inf)
_bounds(s::MOI.LessThan{Float64}) = (-Inf, s.upper)
_bounds(s::MOI.EqualTo{Float64}) = (s.value, s.value)
_bounds(s::MOI.Interval{Float64}) = (s.lower, s.upper)

struct _VariableInfo
    index::MOI.VariableIndex
    column::Int
    bound::_VariableBound
    name::String
end

function _VariableInfo(index::MOI.VariableIndex, column::Int)
    return _VariableInfo(index, column, _FREE, "")
end

mutable struct _ConstraintInfo
    row::Int
    set::MOI.AbstractSet
    name::String
    _ConstraintInfo(set) = new(0, set, "")
    _ConstraintInfo(row, set) = new(row, set, "")
end

struct _Solution
    id::Int
    x::Vector{Float64}
    y::Vector{Float64}
    adj::Vector{Int}
    isvertex::Bool
end

mutable struct Optimizer <: MOI.AbstractOptimizer
    map::MOI.IndexMap
    ctype::cone_gen_type
    generator_matrix::Union{Nothing, AbstractMatrix{<:Real}}
    duality_vector::Union{Nothing, AbstractVector{<:Real}}
    upper_img::Dict{Int,_Solution}
    lower_img::Dict{Int,_Solution}
    vertices::Vector{_Solution}
    options::Dict{String,String}
    status::sol_status_type
    solve_time::Float64

    Optimizer() = new(
        MOI.IndexMap(),
        DEFAULT,
        nothing,
        nothing,
        Dict{Int,_Solution}(),
        Dict{Int,_Solution}(),
        _Solution[],
        Dict{String,String}(),
        VLP_NOSTATUS,
        0.0,
    )
end

function MOI.empty!(optimizer::Optimizer)
    optimizer.map = MOI.IndexMap()
    optimizer.ctype = DEFAULT
    optimizer.generator_matrix = nothing
    optimizer.duality_vector = nothing
    optimizer.upper_img = Dict{Int,_Solution}()
    optimizer.lower_img = Dict{Int,_Solution}()
    optimizer.vertices = _Solution[]
    optimizer.options = Dict{String,String}()
    optimizer.status = VLP_NOSTATUS
    optimizer.solve_time = 0.0
    return
end

function MOI.is_empty(optimizer::Optimizer)
    return isempty(optimizer.map) &&
           optimizer.ctype == DEFAULT &&
           optimizer.generator_matrix === nothing &&
           optimizer.duality_vector === nothing &&
           isempty(optimizer.upper_img) &&
           isempty(optimizer.lower_img) &&
           isempty(optimizer.vertices) &&
           isempty(optimizer.options) &&
           optimizer.status == VLP_NOSTATUS &&
           optimizer.solve_time == 0.0
end

function MOI.optimize!(dest::Optimizer, src::MOI.ModelLike)
    MOI.empty!(dest)
    sense = MOI.get(src, MOI.ObjectiveSense())
    if sense == MOI.FEASIBILITY_SENSE
        throw(ArgumentError("Bensolve needs an objective with MIN_SENSE or MAX_SENSE"))
    end
    variables = MOI.get(src, MOI.ListOfVariableIndices())
    n = 0
    for x in variables
        n += 1
        dest.map[x] = MOI.VariableIndex(n)
    end
    l, u = fill(-Inf, n), fill(Inf, n)
    for S in [
        MOI.LessThan{Float64},
        MOI.EqualTo{Float64},
        MOI.GreaterThan{Float64},
        MOI.Interval{Float64},
    ]
        constraints = MOI.get(src, MOI.ListOfConstraintIndices{MOI.VariableIndex,S}())
        for ci in constraints
            f = MOI.get(src, MOI.ConstraintFunction(), ci)
            s = MOI.get(src, MOI.ConstraintSet(), ci)
            lower, upper = _bounds(s)
            if lower != -Inf l[dest.map[f].value] = lower end
            if upper != Inf u[dest.map[f].value] = upper end
        end
    end

    objs = MOI.Utilities.scalarize(
        MOI.get(src, MOI.ObjectiveFunction{MOI.VectorAffineFunction{Float64}}()),
    )
    q = length(objs)
    objective_matrix = spzeros(Float64, q, n)
    obj_constants = zeros(q)
    for (i, obj) in enumerate(objs)
        obj_constants[i] = obj.constant
        for term in obj.terms
            objective_matrix[i, dest.map[term.variable].value] += term.coefficient
        end
    end

    m = 0
    for S in [
        MOI.LessThan{Float64},
        MOI.EqualTo{Float64},
        MOI.GreaterThan{Float64},
        MOI.Interval{Float64},
    ]
        constraints =
            MOI.get(src, MOI.ListOfConstraintIndices{MOI.ScalarAffineFunction{Float64},S}())
        for ci in constraints
            m += 1
            dest.map[ci] = MOI.ConstraintIndex{MOI.ScalarAffineFunction{Float64},S}(m)
        end
    end
    constraint_matrix = spzeros(Float64, m, n)
    a, b = fill(-Inf, m), fill(Inf, m)
    for S in [MOI.LessThan{Float64}, MOI.EqualTo{Float64}, MOI.GreaterThan{Float64}, MOI.Interval{Float64}]
        constraints =
            MOI.get(src, MOI.ListOfConstraintIndices{MOI.ScalarAffineFunction{Float64},S}())
        for ci in constraints
            f = MOI.get(src, MOI.ConstraintFunction(), ci)
            MOI.throw_if_scalar_and_constant_not_zero(f, S)
            for term in f.terms
                constraint_matrix[dest.map[ci].value, dest.map[term.variable].value] +=
                    term.coefficient
            end
            s = MOI.get(src, MOI.ConstraintSet(), ci)
            lower, upper = _bounds(s)
            if lower != -Inf a[dest.map[ci].value] = lower end
            if upper != Inf b[dest.map[ci].value] = upper end
        end
    end
    # Bensolve has no objective constants: add them as a variable fixed to 1.
    if !iszero(obj_constants)
        objective_matrix = [objective_matrix obj_constants]
        constraint_matrix = [constraint_matrix spzeros(m)]
        push!(l, 1.0)
        push!(u, 1.0)
    end
    C = MOI.get(src, OrderingCone())
    c = MOI.get(src, DualityVector())
    ctype = something(MOI.get(src, ConeType()), DEFAULT)
    if C === nothing && (c !== nothing || Int(ctype) != Int(DEFAULT))
        throw(ArgumentError("DualityVector and ConeType need an OrderingCone"))
    elseif C !== nothing && c === nothing
        throw(ArgumentError("OrderingCone needs a DualityVector"))
    end
    if C === nothing
        status, upper_img, lower_img, solve_time = molp_solve(
            objective_matrix,
            constraint_matrix,
            a,
            b,
            l,
            u,
            sense == MOI.MIN_SENSE ? 1 : -1,
        )
        dest.status = status
        dest.upper_img = upper_img
        dest.lower_img = lower_img
        dest.solve_time = solve_time
    else
        status, upper_img, lower_img, solve_time = vlp_solve(
            objective_matrix,
            constraint_matrix,
            a,
            b,
            l,
            u,
            C, 
            c, 
            sense == MOI.MIN_SENSE ? 1 : -1,
            ctype
        )
        dest.status = status
        dest.upper_img = upper_img
        dest.lower_img = lower_img
        dest.solve_time = solve_time
    end

    dest.vertices = _sorted_solutions(v -> v.isvertex, dest.upper_img)
    return dest.map, false
end

MOI.get(::Optimizer, ::MOI.SolverName) = "Bensolve"

function MOI.supports_constraint(
    ::Optimizer,
    ::Type{MOI.VariableIndex},
    ::Type{<:Union{MOI.LessThan,MOI.GreaterThan,MOI.EqualTo}},
)
    return true
end

function MOI.supports(
    ::Optimizer,
    ::MOI.ObjectiveFunction{MOI.VectorAffineFunction{Float64}},
)
    return true
end

function MOI.supports_constraint(
    ::Optimizer,
    ::Type{MOI.ScalarAffineFunction{Float64}},
    ::Type{<:Union{MOI.EqualTo{Float64},MOI.LessThan{Float64},MOI.GreaterThan{Float64}}},
)
    return true
end

struct OrderingCone <: MOI.AbstractModelAttribute end

MOI.supports(::Optimizer, ::OrderingCone) = true

function MOI.set(model::Optimizer, ::OrderingCone, C::AbstractMatrix{<:Real})
    model.generator_matrix = C
    return
end

function MOI.get(model::Optimizer, ::OrderingCone)
    return model.generator_matrix
end

struct DualityVector <: MOI.AbstractModelAttribute end

MOI.supports(::Optimizer, ::DualityVector) = true

function MOI.set(model::Optimizer, ::DualityVector, c::AbstractVector{<:Real})
    model.duality_vector = c
    return
end

function MOI.get(model::Optimizer, ::DualityVector)
    return model.duality_vector
end

struct ConeType <: MOI.AbstractModelAttribute end

MOI.supports(::Optimizer, ::ConeType) = true

function MOI.set(model::Optimizer, ::ConeType, ctype::cone_gen_type)
    model.ctype = ctype
    return
end

MOI.set(model::Optimizer, attr::ConeType, i::Int) = MOI.set(model, attr, cone_gen_type(i))

MOI.Utilities.map_indices(::F, ctype::cone_gen_type) where {F<:Function} = ctype

function MOI.get(model::Optimizer, ::ConeType)
    return model.ctype
end

MOI.get(::Optimizer, ::MOI.DualStatus) = MOI.NO_SOLUTION

function MOI.get(::Optimizer, attr::MOI.ConstraintDual, ::MOI.ConstraintIndex)
    return throw(MOI.GetAttributeNotAllowed(attr, "Dual solutions are not supported."))
end

function MOI.get(model::Optimizer, attr::MOI.PrimalStatus)
    if model.status == VLP_OPTIMAL && 1 <= attr.result_index <= length(model.vertices)
        return MOI.FEASIBLE_POINT
    else
        return MOI.NO_SOLUTION
    end
end

function MOI.get(model::Optimizer, ::MOI.RawStatusString)
    if model.status == VLP_NOSTATUS
        return "optimize! has not been called"
    elseif model.status == VLP_OPTIMAL
        return "VLP is solved"
    elseif model.status == VLP_INFEASIBLE
        return "VLP is infeasible"
    elseif model.status == VLP_UNBOUNDED
        return "VLP is totally unbounded, there is no solution"
    elseif model.status == VLP_NOVERTEX
        return "upper image of VLP has no vertex (this case is not covered by this version)"
    elseif model.status == VLP_INPUTERROR
        return "VLP has an invalid ordering cone or duality vector"
    end
    return "unexpected status of an LP solved by Bensolve"
end

MOI.get(model::Optimizer, ::MOI.ResultCount) = length(model.vertices)

function MOI.get(model::Optimizer, ::MOI.TerminationStatus)::MOI.TerminationStatusCode
    if model.status == VLP_NOSTATUS
        return MOI.OPTIMIZE_NOT_CALLED
    elseif model.status == VLP_OPTIMAL
        return MOI.OPTIMAL
    elseif model.status == VLP_INFEASIBLE
        return MOI.INFEASIBLE
    elseif model.status == VLP_UNBOUNDED
        return MOI.DUAL_INFEASIBLE
    elseif model.status == VLP_INPUTERROR
        return MOI.INVALID_MODEL
    end
    return MOI.OTHER_ERROR  # VLP_NOVERTEX, VLP_UNEXPECTED_STATUS, unknown
end

function MOI.get(model::Optimizer, attr::MOI.ObjectiveValue)
    MOI.check_result_index_bounds(model, attr)
    return model.vertices[attr.result_index].y
end

function MOI.get(model::Optimizer, ::MOI.SolveTimeSec)
    return model.solve_time
end

function MOI.get(model::Optimizer, attr::MOI.VariablePrimal, x::MOI.VariableIndex)
    MOI.check_result_index_bounds(model, attr)
    return model.vertices[attr.result_index].x[x.value]
end

function MOI.get(model::Optimizer, attr::MOI.DualObjectiveValue)
    return model.lower_img[attr.result_index-1].y
end

"""
    ExtremeDirections()

A model attribute for the extreme directions of the upper image, as a vector of
objective vectors. See also [`extreme_directions`](@ref).
"""
struct ExtremeDirections <: MOI.AbstractModelAttribute end

MOI.is_set_by_optimize(::ExtremeDirections) = true

MOI.get(model::Optimizer, ::ExtremeDirections) = extreme_directions(model.upper_img)

"""
    AdjacentVertices(result_index::Int = 1)

A model attribute for the result indices of the vertices that share an edge of the
upper image with vertex `result_index`. See also [`adjacent_vertices`](@ref).
"""
struct AdjacentVertices <: MOI.AbstractModelAttribute
    result_index::Int
    AdjacentVertices(result_index::Int = 1) = new(result_index)
end

MOI.is_set_by_optimize(::AdjacentVertices) = true

function MOI.get(model::Optimizer, attr::AdjacentVertices)
    MOI.check_result_index_bounds(model, attr)
    neighbors = model.vertices[attr.result_index].adj
    return findall(v -> v.id in neighbors, model.vertices)
end

function _sorted_solutions(f, img)
    return sort!([v for v in values(img) if f(v)]; by = v -> v.id)
end

"""
    extreme_directions(upper_img)
    extreme_directions(model)

Return the extreme directions of the upper image as a vector of objective vectors.

The argument is the upper image returned by [`solve`](@ref), [`molp_solve`](@ref) or
[`vlp_solve`](@ref), or an optimized JuMP model.
"""
function extreme_directions(upper_img::Dict{Int,_Solution})
    return [v.y for v in _sorted_solutions(v -> !v.isvertex, upper_img)]
end

extreme_directions(model) = MOI.get(model, ExtremeDirections())

"""
    adjacent_vertices(upper_img, id::Int)
    adjacent_vertices(model, i::Int)

Return the vertices that share an edge of the upper image with a given vertex.

For an upper image, `id` is the id of one of its elements, and the result is a vector of
ids: `upper_img[id]` is the element with that id. For an optimized JuMP model, `i` is a
result index, and the result is a vector of result indices. Extreme directions are not
included.
"""
function adjacent_vertices(upper_img::Dict{Int,_Solution}, id::Int)
    return sort!([k for k in upper_img[id].adj if upper_img[k].isvertex])
end

adjacent_vertices(model, i::Int) = MOI.get(model, AdjacentVertices(i))
