using FacilityLocationProblems

using JuMP
using HiGHS

using Printf

function solve()
    data = loadFacilityLocationProblem(:cap41)
    println(data)

    F = 1:nf(data)
    C = 1:nc(data)

    Q = data.capacities
    d = data.demands
    f = data.fixed_costs
    c = data.costs

    model = Model(HiGHS.Optimizer)

    @variable(model, 0 <= x[F, C] <= 1)
    @variable(model, y[F], Bin)

    @objective(model, Min, sum(c[i, j]x[i, j] for i in F, j in C) + sum(f[i]y[i] for i in F))

    @constraint(model, [j in C], sum(x[i, j] for i in F) == 1)
    @constraint(model, [i in F], sum(d[j]x[i, j] for j in C) <= Q[i]y[i])

    set_silent(model)
    optimize!(model)
    z = objective_value(model)

    @printf("z = %.3f - gap = %.3f%%\n", z, (z - data.ub) / data.ub * 100.0)
end

@time solve()