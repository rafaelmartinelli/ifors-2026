using BPPLib

using JuMP
using HiGHS

using Knapsacks

using Printf

const EPS = 1e-3
const TIME_LIMIT = 20.0
const PRINT = true

function splitData(data::BPPData)::Tuple
    return (data.capacity, data.weights, 1:length(data.weights), 1:length(data.weights))
end

function constructive(data::BPPData)::Vector{Vector{Int64}}
    (Q, w, I, B) = splitData(data)

    bins = Vector{Int64}[]
    for j in I
        push!(bins, [ j ])
    end

    return bins
end

function buildMain(data::BPPData)::JuMP.Model
    (Q, w, I, _) = splitData(data)

    bins = constructive(data)
    Ω = 1:length(bins)

    in_bins = [ Int64[] for _ in I ]
    for (i, bin) in enumerate(bins)
        for j in bin
            push!(in_bins[j], i)
        end
    end

    main = Model(HiGHS.Optimizer)

    @variable(main, λ[Ω] >= 0) # DO NOT put λ ∈ [0, 1], as it is a constraint, thus it has a dual value
    @objective(main, Min, sum(λ[p] for p in Ω))
    @constraint(main, assign[j in I], sum(λ[p] for p in in_bins[j]) == 1)

    set_time_limit_sec(main, 60.0)
    set_silent(main)

    return main
end

function getDuals(data::BPPData, main::JuMP.Model)::Vector{Float64}
    (Q, w, I, _) = splitData(data)
    return [ dual(main[:assign][j]) for j in I ]
end

function solveSub(data::BPPData, β::Vector{Float64})
    (Q, w, I, _) = splitData(data)

    ids = Int64[]
    weights = Int64[]
    profits = Int64[]
    for j in I
        if β[j] > -EPS
            push!(ids, j)
            push!(weights, w[j])
            push!(profits, round(Int64, max(β[j] * 100_000, 0.0)))
        end
    end

    knapsack = Knapsack(Q, weights, profits)
    z_sub, temp = solveKnapsack(knapsack)
    z_sub /= 100_000

    bin = Int64[]
    for id in temp
        push!(bin, ids[id])
    end

    return 1.0 - z_sub, bin
end

function insertColumn(main::JuMP.Model, bin::Vector{Int64})
    next = num_variables(main) + 1

    λ = @variable(main, lower_bound = 0.0, base_name = "λ[$next]")
    set_objective_coefficient(main, λ, 1.0)
    for j in bin
        set_normalized_coefficient(main[:assign][j], λ, 1.0)
    end
end

function calculateRealObjective(β::Vector{Float64}, bin::Vector{Int64})
    z_sub = 1.0
    for j in bin
        z_sub -= β[j]
    end
    return z_sub
end

function solve(instance::Symbol)
    start = time()

    data = loadBPP(instance)
    println(data)

    main = buildMain(data)

    z_main = 0.0
    iter = 0

    stab_start = 0.8
    stab_red = 0.2

    last_β = Float64[]
    factor = stab_start

    while true
        optimize!(main)
        z_main = objective_value(main)
        β = getDuals(data, main)

        z_sub = 0.0
        while true
            if factor > EPS && length(last_β) != 0
                use_β = factor * last_β + (1 - factor) * β
            else
                use_β = β
            end

            z_sub, bin = solveSub(data, use_β)
            if factor > EPS
                z_sub = calculateRealObjective(β, bin)
            end

            if z_sub < -EPS
                insertColumn(main, bin)
                break
            elseif factor > EPS
                factor -= stab_red
            else
                break
            end
        end

        last_β = β

        iter += 1
        if PRINT
            @printf("[%3d] main = %.3f - sub = %.3f - factor = %.1f\n", iter, z_main, z_sub, factor)
        end

        if z_sub > -EPS break end

        if time() - start >= TIME_LIMIT
            break
        end
    end

    @printf("z = %.3f\n", z_main)
end

@time solve(:PM_u060_01)
