# The equations of equations.nox, with Julia's DifferentialEquations.jl:
#   julia bench/equations.jl            (or only some of them: equations.jl clock tube)
# (packages OrdinaryDiffEqVerner, OrdinaryDiffEqTsit5, OrdinaryDiffEqRosenbrock,
# OrdinaryDiffEqBDF, OrdinaryDiffEqFIRK)
using OrdinaryDiffEqVerner, OrdinaryDiffEqTsit5, OrdinaryDiffEqRosenbrock, OrdinaryDiffEqBDF, OrdinaryDiffEqFIRK
using SparseArrays, LinearAlgebra, Printf
function orbit!(d, u, p, t)
    m = 0.012277471; k = 1 - m; x, y, a, b = u
    p = ((x + m)^2 + y^2)^1.5; q = ((x - k)^2 + y^2)^1.5
    d[1] = a; d[2] = b
    d[3] = x + 2b - k * (x + m) / p - m * (x - k) / q
    d[4] = y - 2a - k * y / p - m * y / q
    nothing
end
function stars!(d, u, p, t)
    @inbounds for i in 1:7
        d[i] = u[14+i]; d[7+i] = u[21+i]
        ax = zero(eltype(u)); ay = zero(eltype(u))
        for j in 1:7
            j == i && continue
            dx = u[j] - u[i]; dy = u[7+j] - u[7+i]
            r = dx^2 + dy^2; r = r * sqrt(r)
            ax += j * dx / r; ay += j * dy / r
        end
        d[14+i] = ax; d[21+i] = ay
    end
    nothing
end
function clock!(d, y, p, t)
    d[1] = 77.27 * (y[2] + y[1] * (1 - 8.375e-6 * y[1] - y[2]))
    d[2] = (y[3] - (1 + y[1]) * y[2]) / 77.27
    d[3] = 0.161 * (y[1] - y[3])
    nothing
end
# (the two substances side by side, so that all slopes are near the diagonal)
function tube!(d, u, p, t)
    n = length(u) ÷ 2; c = (n + 1)^2 / 50
    @inbounds for i in 1:n
        x = u[2i-1]; y = u[2i]
        xl = i > 1 ? u[2i-3] : 1.0; xr = i < n ? u[2i+1] : 1.0
        yl = i > 1 ? u[2i-2] : 3.0; yr = i < n ? u[2i+2] : 3.0
        d[2i-1] = 1 + x * x * y - 4x + c * (xl - 2x + xr)
        d[2i] = 3x - x * x * y + c * (yl - 2y + yr)
    end
    nothing
end
problems = [
    ("orbit", orbit!, [0.994, 0.0, 0.0, -2.00158510637908252], 17.0652165601579625),
    ("stars", stars!, [3.0, 3, -1, -3, 2, -2, 2, 3, -3, 2, 0, 0, -4, 4, 0, 0, 0, 0, 0, 1.75, -1.5, 0, 0, 0, -1.25, 1, 0, 0], 3.0),
    ("clock", clock!, [1.0, 2, 3], 360.0),
    ("tube", tube!, [isodd(k) ? 1 + sin(2pi * ((k + 1) ÷ 2) / 501) : 3.0 for k in 1:1000], 10.0),
]
BLAS.set_num_threads(1)
right = Dict(
    "orbit" => ([1, 2], [0.99399999999990885, -3.0309430229977433e-13], 1.0),
    "stars" => (1:7, [0.37061391439705127, 3.2372840920572332, -3.2225590324183235, 0.6597091455775308, 0.34255817071565797, 1.5621721014006311, -0.70030929222124949], 1.0),
    "clock" => (1:3, [1.0008148703185231, 1228.1785215511607, 132.0554942827215], 0.0),
    "tube" => ([1, 2, 499, 500], [0.99482519789693113, 3.0065248703015621, 0.42985550808965706, 3.6881025887871055], 0.0))
near = spdiagm((k => ones(1000 - abs(k)) for k in -2:2)...)
for (name, f, u0, t) in problems
    isempty(ARGS) || name in ARGS || continue
    quick = name in ("orbit", "stars")
    g = name == "tube" ? ODEFunction(f, jac_prototype=near) : ODEFunction(f)
    p = ODEProblem(g, u0, (0.0, t))
    methods = quick ? [Tsit5(), Vern7(), Vern8(), Vern9()] : [Rodas5P(), FBDF(), QNDF(), RadauIIA5(), RadauIIA9()]
    places, numbers, least = right[name]
    for m in methods
        runs = []
        for k in 3:0.5:12.5
            go() = solve(p, m, abstol=10.0^-k * 1e-3^(name == "clock"), reltol=10.0^-k, save_everystep=false, dense=false, maxiters=10^6)
            s = try go() catch e; nothing end
            (s === nothing || s.retcode != ReturnCode.Success) && continue
            off = maximum(abs.(s.u[end][places] .- numbers) ./ max.(abs.(numbers), least))
            best = minimum(@elapsed(go()) for _ in 1:5)
            push!(runs, (off, 1000best, s.stats.nf))
        end
        line = @sprintf("%-8s%-12s", name, nameof(typeof(m)))
        for goal in (1e-4, 1e-8)
            # the fastest that is as exact, as are all stricter ones
            i = findlast(r -> r[1] > goal, runs); i = i === nothing ? 1 : i + 1
            line *= i > length(runs) ? @sprintf("%12s%9s", "-", "") : @sprintf("%12.3f%9d", runs[i][2], runs[i][3])
        end
        println(line)
    end
end
