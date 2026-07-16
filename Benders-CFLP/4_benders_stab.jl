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

function getViolation(data::FacilityLocationProblem, sol_α::Float64, sol_y::Vector{Float64}, β::Vector{Float64}, π::Vector{Float64})::Float64
    (F, C, Q, d, f, c) = splitData(data)

    return max(sum(β[j] for j in C) + sum(π[i]Q[i]sol_y[i] for i in F) - sol_α, 0.0)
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

    z_main = 0
    z_sub = 0.0

    iter = 0
    fractional = true
    
    stab_start = 0.4
    stab_red = 0.1
    stab_thre = 10000.0

    last_y = Float64[]
    factor = stab_start

    while true
        optimize!(main)
        z_main = objective_value(main)

        sol_α = value(main[:α])
        sol_y = [ value(main[:y][i]) for i in F ]

        z_sub = 0.0
        while true
            if factor > EPS && length(last_y) != 0
                last_y = factor * last_y + (1 - factor) * sol_y
            else
                last_y = sol_y
            end

            setSolution(data, sub, last_y)
            optimize!(sub)
            z_sub = objective_value(sub)

            β = [ dual(sub[:assign][j]) for j in C ]
            π = [ dual(sub[:knapsack][i]) for i in F ]

            violation = getViolation(data, sol_α, sol_y, β, π)
            threshold = z_sub / stab_thre

            if violation < threshold
                if abs(factor) < EPS
                    addBendersConstraint(data, main, β, π)
                    break
                end

                factor -= stab_red
                last_y = copy(last_y)
                if PRINT
                    @printf("Reducing factor to %.1f...\n", factor)
                end
            else
                addBendersConstraint(data, main, β, π)
                break
            end
        end

        iter += 1
        if PRINT
            @printf("[%3d] main = %.3f - sub = %.3f - factor = %.1f\n", iter, z_main, z_sub, factor)
        end

        if abs(sol_α - z_sub) <= EPS
            if fractional
                set_binary.(main[:y])
                fractional = false
                factor = stab_start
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

    @printf("z = %.3f - gap = %.3f%%\n", z_main, (z_main - data.ub) / data.ub * 100.0)
end

@time solve(:cap61)
