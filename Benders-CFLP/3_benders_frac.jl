using FacilityLocationProblems

using JuMP
using HiGHS

using Printf

const EPS = 1e-3
const TIME_LIMIT = 10.0
const PRINT = true

function splitData(data::FacilityLocationProblem)::Tuple
    F = 1:nf(data)
    C = 1:nc(data)

    Q = data.capacities
    d = data.demands
    f = data.fixed_costs
    c = data.costs

    return (F, C, Q, d, f, c)
end

function buildMain(data::FacilityLocationProblem)::JuMP.Model
    (F, C, Q, d, f, c) = splitData(data)

    main = Model(HiGHS.Optimizer)

    @variable(main, 0 <= y[F] <= 1)
    @variable(main, α >= 0)

    @objective(main, Min, sum(f[i]y[i] for i in F) + α)

    set_silent(main)

    return main
end

function buildSub(data::FacilityLocationProblem)::JuMP.Model
    (F, C, Q, d, f, c) = splitData(data)
    max_cost = maximum(c[i, :] for i in F)

    sub = Model(HiGHS.Optimizer)

    # DO NOT put x ∈ [0, 1], as it is a constraint, so it will have a dual value
    @variable(sub, x[F, C] >= 0)
    @variable(sub, s[C] >= 0)

    @objective(sub, Min, sum(c[i, j]x[i, j] + max_cost[j]s[j] for i in F, j in C))

    @constraint(sub, assign[j in C], sum(x[i, j] for i in F) + s[j] == 1)
    @constraint(sub, knapsack[i in F], sum(d[j]x[i, j] for j in C) <= Q[i])

    set_silent(sub)

    return sub
end

function setSolution(data::FacilityLocationProblem, sub::JuMP.Model, sol_y::Vector{Float64})
    (F, C, Q, d, f, c) = splitData(data)

    for i in F
        set_normalized_rhs(sub[:knapsack][i], Q[i]sol_y[i])
    end
end

function addBendersConstraint(data::FacilityLocationProblem, main::JuMP.Model, β::Vector{Float64}, π::Vector{Float64})
    (F, C, Q, d, f, c) = splitData(data)

    @constraint(main, main[:α] >= sum(β[j] for j in C) + sum(π[i]Q[i]main[:y][i] for i in F))
end

function solve(instance::Symbol)
    start = time()

    data = loadFacilityLocationProblem(instance)
    (F, C, Q, d, f, c) = splitData(data)
    println(data)

    main = buildMain(data)
    sub = buildSub(data)

    z = 0
    iter = 0
    fractional = true
    while true
        optimize!(main)
        z = objective_value(main)

        sol_y = [ value(main[:y][i]) for i in F ]
        sol_α = value(main[:α])

        setSolution(data, sub, sol_y)
        optimize!(sub)
        z_sub = objective_value(sub)

        β = [ dual(sub[:assign][j]) for j in C ]
        π = [ dual(sub[:knapsack][i]) for i in F ]

        addBendersConstraint(data, main, β, π)

        iter += 1
        if PRINT
            @printf("[%3d] main = %.3f - sub = %.3f\n", iter, z, z_sub)
        end

        if abs(sol_α - z_sub) <= EPS
            if fractional
                set_binary.(main[:y])
                fractional = false
                if PRINT
                    @printf("GOING INTEGER!\n")
                end
            else
                break
            end
        end

        if time() - start >= TIME_LIMIT
            break
        end
    end

    @printf("z = %.3f - gap = %.3f%%\n", z, (z - data.ub) / data.ub * 100.0)
end

@time solve(:cap61)
