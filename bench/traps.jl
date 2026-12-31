# The mistakes of traps.nox, with Julia: julia bench/traps.jl
using LinearAlgebra, Printf

function say(f, what)
    r = try f() catch e; first(split(sprint(showerror, e), '\n')) end
    println(rpad(what, 34), r isa AbstractArray ? join((@sprintf("%.4g", x) for x in r), " ") : r)
end

singular = [0.1 0.2 0.3; 0.4 0.5 0.6; 0.7 0.8 0.9]
say(() -> singular \ [1.0, 2.0, 4.0], "solve, singular")
hilbert = [1 / (i + j - 1) for i in 1:15, j in 1:15]
say(() -> hilbert \ (hilbert * ones(15)), "solve, Hilbert 15 (all 1)")
slanted = [1.0 2.0; 3.0 4.0]
say(() -> eigvals(slanted), "symmetric eigenvalues, it isn't")
say(() -> repr(eigvals(slanted)), "eigenvalues of (1 2, 3 4)")
say(() -> repr(eigvals([0.0 -1.0; 1.0 0.0])), "eigenvalues of (0 -1, 1 0)")
slanted[1, 2] = NaN
say(() -> eigvals(slanted), "the same with a NaN above")
say(() -> string(size(ones(3) .+ ones(1, 3))), "column + row")
say(() -> sum(fill(0.1f0, 2, 10_000_000), dims=2), "sum of 1e7 f32 of 0.1, each row")
say(() -> sum(fill(0.1f0, 10_000_000, 2), dims=1), "the same, each column")
say(() -> sum(fill(Int8(100), 100)), "sum of 100 i8 of 100")
x = [1.0, 2, 3, 4, 5]
copyto!(view(x, 2:5), view(x, 1:4))
say(() -> x, "x[1..5] = x[0..4]")
m = [Float64((i * 7 + j * 13) % 11) for i in 0:299, j in 0:299]
from = view(m, 51:250, 51:250)
right = copy(from) * copy(from)
say(() -> (mul!(view(m, 1:200, 1:200), from, copy(from)); view(m, 1:200, 1:200) == right ? "right" : "wrong"), "product over its own operand")
# (with the package FFTW, as speed.jl)
using FFTW
x = [1.0, 2, 3, 4, 5]
say(() -> irfft(rfft(x)), "irfft of rfft of 5 numbers")
# (with the package StatsBase)
using Statistics, StatsBase
say(() -> var([4, 7, 13, 16] .+ 1e9), "variance of 4, 7, 13, 16 + 1e9")
say(() -> cumsum(fill(0.1f0, 10_000_000))[end], "running sum of 1e7 f32 of 0.1")
steps = [0.1, 0.2, 0.3, 0.3, 0.6, 0.7, 1.0]
say(() -> fit(Histogram, steps, 0:0.1:1).weights, ".1 .2 .3 .3 .6 .7 1, by tenths")
say(() -> fit(Histogram, [1, 2, NaN, 9], 0:1:4).weights, "1, 2, NaN, 9 between 0 and 4")
waves = sin.(0:999)
say(() -> cor(fill(0.1, 1000), waves), "correlation with 0.1 everywhere")
say(() -> string(size(cov(waves * [0 1 2]))), "covariance of 1000 days, 3 sensors")
using SparseArrays
ring = spdiagm(-49 => fill(-1.0, 1), -1 => fill(-1.0, 49), 0 => fill(2.0, 50), 1 => fill(-1.0, 49), 49 => fill(-1.0, 1))
say(() -> (ring \ [1.0; zeros(49)])[[1, end]], "50 pipes in a ring, 1 flows in")
steep = spdiagm(-1 => fill(-10.1, 399), 0 => ones(400))
say(() -> (steep \ (steep * fill(0.1, 400)))[[1, end]], "each 10.1 times the last, all .1")
# (Krylov.jl)
import Krylov
row(wind) = spdiagm(-1 => fill(-1 - wind, 999), 0 => fill(2.0, 1000), 1 => fill(-1 + wind, 999))
by_steps(m, b, places) = ((x, stats) = Krylov.cg(m, b); "$(x[places]), solved is $(stats.solved)")
ease = [i % 20 in 11:20 || i % 20 == 0 ? 1e-4 : 1.0 for i in 1:30]
between = [2ease[i] * ease[i+1] / (ease[i] + ease[i+1]) for i in 1:29]
across = spdiagm(-1 => fill(-1.0, 29), 0 => [1; fill(2.0, 28); 1], 1 => fill(-1.0, 29))
upwards = spdiagm(-1 => -between, 0 => [2ease[1]; between] + [between; 0], 1 => -between)
layers = kron(upwards, sparse(I, 30, 30)) + kron(spdiagm(ease), across)
say(() -> by_steps(layers, layers * ones(900), 900), "above layers of felt, 1")
say(() -> by_steps(row(0.5), row(0.5) * ones(1000), [1, 1000]), "not symmetric, 1 at both ends")
n = 200
grid = spdiagm(-n => fill(-1.0, n * n - n), -1 => fill(-1.0, n * n - 1), 0 => fill(4.1, n * n), 1 => fill(-1.0, n * n - 1), n => fill(-1.0, n * n - n))
grid[1, 2] *= 1 + 1e-15
say(() -> string(nameof(typeof(factorize(grid)))), "symmetric but for rounding: is")
# (with the packages of equations.jl)
using OrdinaryDiffEqTsit5, OrdinaryDiffEqFIRK
function ode(f, start, t, method; options...)
    s = solve(ODEProblem(f, start, (0.0, t)), method; options...)
    string(s.u[end][1], s.retcode == ReturnCode.Success ? "" : ", retcode is $(s.retcode)")
end
say(() -> ode((d, y, p, t) -> (d[1] = y[2]; d[2] = -y[1]), [1.0, 0.0], 200pi, Tsit5()), "spring after 100 turns, 1")
say(() -> ode((d, y, p, t) -> (d[1] = -y[1]), [1e-9], 5.0, Tsit5()), "1e-9 dying away, 6.738e-12")
say(() -> ode((d, y, p, t) -> (d[1] = y[1]^2), [1.0], 2.0, Tsit5()), "y' = y² until 2, ends at 1")
relay(d, y, p, t) = (d[1] = y[2]; d[2] = y[1] > 0 ? -1 : 1)
say(() -> ode(relay, [0.0, 1.0], 40.0, RadauIIA5(), abstol=1e-6, reltol=1e-6), "relay by a stiff method, 0")
# (with the packages of minima.jl)
import LsqFit, NonlinearSolve, Optim, Roots
function lowest(f, start...)
    r = Optim.optimize(f, start..., Optim.BFGS())
    "$(Optim.minimizer(r)), converged is $(Optim.converged(r))"
end
say(() -> lowest(x -> exp(-x[1]), [0.0]), "lowest place of exp(-x)")
say(() -> lowest(x -> cos(x[1]), [0.0]), "lowest place of cos from 0, pi")
say(() -> lowest(x -> 1e-9 * (x[1] - 3)^2, [0.0]), "lowest of 1e-9 (x - 3)², 3")
say(() -> lowest(x -> (x[1] / 1e6 - 3)^2, [1e6]), "lowest of (x / 1e6 - 3)², 3e6")
say(() -> lowest(x -> (x[1] - 1)^2 + 10(x[2] - 2)^2, (g, x) -> (g[1] = 2(x[1] - 1); g[2] = -20(x[2] - 2)), [0.0, 0.0]), "slopes with a wrong sign, 1 2")
say(() -> Roots.find_zero(tan, (1.0, 2.0)), "zero of tan between 1 and 2")
say(() -> (s = NonlinearSolve.solve(NonlinearSolve.NonlinearProblem((x, _) -> x .^ 2 .+ 1, [1.0])); "$(s.u), retcode is $(s.retcode)"), "x² + 1 = 0 from 1")
x = collect(range(0, 4, 20))
y = 2.5exp.(-1.3x) .+ 0.5
decay(x, p) = p[1] .* exp.(-p[2] .* x) .+ p[3]
say(() -> LsqFit.coef(LsqFit.curve_fit(decay, x, 1e-9y, [1e-9, 1, 1e-9]; lower = zeros(3), upper = fill(Inf, 3))), "2.5e-9 e^(-1.3 x) + 5e-10 >= 0")
say(() -> LsqFit.coef(LsqFit.curve_fit((x, p) -> Float64.(Float32.(decay(x, p))), x, y, ones(3))), "2.5 e^(-1.3 x) + 0.5, in f32")
say(() -> LsqFit.stderror(LsqFit.curve_fit(decay, x, y, ones(4))), "a curve that ignores a parameter")
for off in (0.05, 0.5)
    say(() -> LsqFit.stderror(LsqFit.curve_fit(decay, x, y .+ 0.05sin.(50x), fill(1 / off^2, 20), ones(3))), "errors, each value off by $off")
end
