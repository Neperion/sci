# The same as sparse.nox with Julia, for the matrices that `sparse.nox -- write DIRECTORY`
# leaves there: julia bench/sparse.jl DIRECTORY [threads of BLAS]
using LinearAlgebra, SparseArrays, Printf

BLAS.set_num_threads(length(ARGS) < 2 ? 1 : parse(Int, ARGS[2]))

function timed(f)
    f()
    best, began, runs = Inf, time_ns(), 0
    while runs < 2 || time_ns() - began < 300_000_000
        start = time_ns()
        f()
        best = min(best, (time_ns() - start) / 1e6)
        runs += 1
    end
    best
end

function one(name)
    m, n, count = open(joinpath(ARGS[1], name)) do file
        n, count = read(file, Int64), read(file, Int64)
        rows, columns, items = zeros(Int32, count), zeros(Int32, count), zeros(count)
        read!(file, rows); read!(file, columns); read!(file, items)
        sparse(rows .+ 1, columns .+ 1, items, n, n), n, count
    end
    ones_ = ones(n)
    b = m * ones_
    # (a solid's matrix is its own mirror image but for the last digits)
    definite = isapprox(m, copy(transpose(m)); rtol = 1e-12) && all(diag(m) .> 0)
    make = definite ? () -> cholesky(Symmetric(m)) : () -> lu(m)
    f = make()
    factors = timed(make)
    again = timed(definite ? () -> cholesky!(f, Symmetric(m)) : () -> lu!(f, m))
    x = f \ b
    solve = timed(() -> f \ b)
    vector = timed(() -> mul!(b, m, ones_))
    square = timed(() -> m * m)
    held = definite ? nnz(f) : nnz(f.L) + nnz(f.U)
    @printf("%-12s%9d%9d%10.1f%10.1f%9.1f%10.1e%10.2f%10.1f%12d\n", name, n, count, factors, again, solve, maximum(abs.(x .- 1)), vector, square, held)
end

@printf("%-12s%9s%9s%10s%10s%9s%10s%10s%10s%12s\n", "ms", "unknowns", "items", "factors", "again", "solve", "wrong by", "· vector", "· itself", "in factors")
foreach(one, ["flat", "body", "solid", "windy_flat", "windy_body", "circuit", "plant"])
