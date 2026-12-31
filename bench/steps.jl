# The same as steps.nox with Julia (AlgebraicMultigrid.jl and Krylov.jl), for the matrices that
# `steps.nox -- write DIRECTORY` leaves there: julia bench/steps.jl DIRECTORY
using AlgebraicMultigrid, Krylov, LinearAlgebra, SparseArrays, Printf

BLAS.set_num_threads(1)

function solve(m, b, name)
    if name == "wind"
        # (with the layers, of either kind, 1000 steps don't get there)
        return gmres(m, b; memory = 40, restart = true, rtol = 1e-13, atol = 0.0, itmax = 3000)
    end
    if name == "solid"
        # (which numbers belong together has to be said)
        modes = zeros(size(m, 1), 3)
        for k in 1:3
            modes[k:3:end, k] .= 1
        end
        nearly = aspreconditioner(smoothed_aggregation(m; B = modes))
    else
        nearly = aspreconditioner(smoothed_aggregation(m))
    end
    cg(m, b; M = nearly, ldiv = true, rtol = 1e-13, atol = 0.0, itmax = 1000)
end

@printf("%-8s%10s%10s%10s%10s%7s\n", "", "unknowns", "items", "ms", "wrong by", "steps")
for name in (length(ARGS) > 1 ? ARGS[2:end] : ["heat", "ground", "solid", "wind", "flat"])
    m, n, count = open(joinpath(ARGS[1], name)) do file
        n, count = read(file, Int64), read(file, Int64)
        rows, columns, items = zeros(Int32, count), zeros(Int32, count), zeros(count)
        read!(file, rows); read!(file, columns); read!(file, items)
        sparse(Int.(rows) .+ 1, Int.(columns) .+ 1, items, n, n), n, count
    end
    answer = [(i * 7919 % 1000) / 1000 for i in 0:n-1]
    b = m * answer
    best, off, steps, done = Inf, 0.0, 0, false
    for _ in 1:2
        start = time_ns()
        x, stats = solve(m, b, name)
        best = min(best, (time_ns() - start) / 1e6)
        off, steps, done = maximum(abs.(x .- answer)), stats.niter, stats.solved
    end
    @printf("%-8s%10d%10d%10.0f%10.1e%7d%s\n", name, n, count, best, off, steps, done ? "" : "  not finished")
end
