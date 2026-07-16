using BPPLib

using JuMP
using HiGHS

using Printf

const TIME_LIMIT = 20.0
const PRINT = true

function solve(instance::Symbol)
    data = loadBPP(instance)
    println(data)

    Q = data.capacity
    w = data.weights

    B = 1:length(w)
    I = 1:length(w)

    model = Model(HiGHS.Optimizer)

    @variable(model, x[B, I] >= 0)
    @variable(model, y[B] >= 0)

    @objective(model, Min, sum(y[i] for i in B))

    @constraint(model, assign[j in I], sum(x[i, j] for i in B) == 1)
    @constraint(model, knapsack[i in B], sum(w[j]x[i, j] for j in I) <= Q * y[i])

    set_time_limit_sec(model, TIME_LIMIT)
    if !PRINT
        set_silent(model)
    end

    optimize!(model)
    z = objective_value(model)
    @printf("z = %.3f\n", z)
end

@time solve(:PM_u060_01)
