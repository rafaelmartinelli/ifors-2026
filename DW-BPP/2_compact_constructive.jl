using BPPLib

using JuMP
using HiGHS

using Printf

const TIME_LIMIT = 20.0
const PRINT = true

function splitData(data::BPPData)::Tuple
    return (data.capacity, data.weights, 1:length(data.weights), 1:length(data.weights))
end

function constructive(data::BPPData)::Vector{Vector{Int64}}
    (Q, w, I, B) = splitData(data)

    bins = Vector{Int64}[]
    load = Int64[]

    for j in I
        found = false
        for (i, bin) in enumerate(bins)
            if load[i] + w[j] <= Q
                push!(bin, j)
                load[i] += w[j]
                found = true
                break
            end
        end

        if found continue end

        push!(bins, [ j ])
        push!(load, w[j])
    end

    return bins
end

function solve(instance::Symbol)
    data = loadBPP(instance)
    println(data)
    (Q, w, I, _) = splitData(data)

    bins = constructive(data)
    B = 1:length(bins)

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
