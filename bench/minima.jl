# Lowest points, fits, equations and zeros with Julia (see minima.nox).
#
#   nox run -O fast bench/minima.nox -- curves > curves.txt
#   julia bench/minima.jl curves.txt
using LinearAlgebra, LsqFit, NonlinearSolve, Optim, Printf, Roots
BLAS.set_num_threads(1)

function waves(x, z, b)
    t = 2pi * x
    b[1] + b[2] * cos(t / 12) + b[3] * sin(t / 12) + b[5] * cos(t / b[4]) + b[6] * sin(t / b[4]) + b[8] * cos(t / b[7]) + b[9] * sin(t / b[7])
end
peaks(x, z, b) = b[1] * exp(-b[2] * x) + b[3] * exp(-((x - b[4]) / b[5])^2) + b[6] * exp(-((x - b[7]) / b[8])^2)
sums(x, z, b) = b[1] * exp(-b[2] * x) + b[3] * exp(-b[4] * x) + b[5] * exp(-b[6] * x)
cubics(x, z, b) = (b[1] + x * (b[2] + x * (b[3] + x * b[4]))) / (1 + x * (b[5] + x * (b[6] + x * b[7])))
chwirut(x, z, b) = exp(-b[1] * x) / (b[2] + b[3] * x)
# (a power of a negative number is an error in Julia, and NaN in the others)
pow(x, y) = x < 0 ? oftype(x, NaN) : x^y
const CURVES = Dict{String,Any}(
    "Bennett5" => (x, z, b) -> b[1] * pow(b[2] + x, -1 / b[3]),
    "BoxBOD" => (x, z, b) -> b[1] * (1 - exp(-b[2] * x)),
    "Chwirut1" => chwirut, "Chwirut2" => chwirut,
    "DanWood" => (x, z, b) -> b[1] * x^b[2],
    "ENSO" => waves,
    "Eckerle4" => (x, z, b) -> b[1] / b[2] * exp(-0.5 * ((x - b[3]) / b[2])^2),
    "Gauss1" => peaks, "Gauss2" => peaks, "Gauss3" => peaks,
    "Hahn1" => cubics, "Thurber" => cubics,
    "Kirby2" => (x, z, b) -> (b[1] + x * (b[2] + x * b[3])) / (1 + x * (b[4] + x * b[5])),
    "Lanczos1" => sums, "Lanczos2" => sums, "Lanczos3" => sums,
    "MGH09" => (x, z, b) -> b[1] * (x * x + x * b[2]) / (x * x + x * b[3] + b[4]),
    "MGH10" => (x, z, b) -> b[1] * exp(b[2] / (x + b[3])),
    "MGH17" => (x, z, b) -> b[1] + b[2] * exp(-x * b[4]) + b[3] * exp(-x * b[5]),
    "Misra1a" => (x, z, b) -> b[1] * (1 - exp(-b[2] * x)),
    "Misra1b" => (x, z, b) -> b[1] * (1 - (1 + b[2] * x / 2)^-2),
    "Misra1c" => (x, z, b) -> b[1] * (1 - pow(1 + 2 * b[2] * x, -0.5)),
    "Misra1d" => (x, z, b) -> b[1] * b[2] * x / (1 + b[2] * x),
    "Nelson" => (x, z, b) -> b[1] - b[2] * x * exp(-b[3] * z),
    "Rat42" => (x, z, b) -> b[1] / (1 + exp(b[2] - b[3] * x)),
    "Rat43" => (x, z, b) -> b[1] / pow(1 + exp(b[2] - b[3] * x), 1 / b[4]),
    "Roszman1" => (x, z, b) -> b[1] - b[2] * x - atan(b[3] / (x - b[4])) / pi)

function helical(x)
    t = atan(x[2], x[1]) / 2pi
    x[1] < 0 && t < 0 && (t += 1)
    [10 * (x[3] - 10t), 10 * (hypot(x[1], x[2]) - 1), x[3]]
end
function watson(x)
    out = [begin
        t = i / 29
        s = sum(x[j] * t^(j - 1) for j in eachindex(x))
        sum((j - 1) * x[j] * t^(j - 2) for j in 2:length(x)) - s^2 - 1
    end for i in 1:29]
    vcat(out, x[1], x[2] - x[1]^2 - 1)
end
function variable(x)
    s = sum(j * (x[j] - 1) for j in eachindex(x))
    vcat(x .- 1, s, s^2)
end
broyden(x) = [(3 - 2x[i]) * x[i] - (i > 1 ? x[i-1] : 0) - 2 * (i < length(x) ? x[i+1] : 0) + 1 for i in eachindex(x)]
trigonometric(x) = [length(x) - sum(cos, x) + i * (1 - cos(x[i])) - sin(x[i]) for i in eachindex(x)]
const BARD = [0.14, 0.18, 0.22, 0.25, 0.29, 0.32, 0.35, 0.39, 0.37, 0.58, 0.73, 0.96, 1.34, 2.10, 4.39]
const GAUSS = [0.0009, 0.0044, 0.0175, 0.0540, 0.1295, 0.2420, 0.3521, 0.3989, 0.3521, 0.2420, 0.1295, 0.0540, 0.0175, 0.0044, 0.0009]
const MEYER = [34780, 28610, 23650, 19630, 16370, 13720, 11540, 9744, 8261, 7030, 6005, 5147, 4427, 3820, 3307, 2872.0]
const KOWALIK = [0.1957, 0.1947, 0.1735, 0.1600, 0.0844, 0.0627, 0.0456, 0.0342, 0.0323, 0.0235, 0.0246]
const K = [4, 2, 1, 0.5, 0.25, 0.167, 0.125, 0.1, 0.0833, 0.0714, 0.0625]
const OSBORNE = [0.844, 0.908, 0.932, 0.936, 0.925, 0.908, 0.881, 0.850, 0.818, 0.784, 0.751, 0.718, 0.685, 0.658, 0.628, 0.603, 0.580,
    0.558, 0.538, 0.522, 0.506, 0.490, 0.478, 0.467, 0.457, 0.448, 0.438, 0.431, 0.424, 0.420, 0.414, 0.411, 0.406]
# start, lowest sum of the squares, the numbers
const PROBLEMS = Any[
    ([-1.2, 1], 0, x -> [10 * (x[2] - x[1]^2), 1 - x[1]]),
    ([0.5, -2], 48.98425367924, x -> [-13 + x[1] + ((5 - x[2]) * x[2] - 2) * x[2], -29 + x[1] + ((x[2] + 1) * x[2] - 14) * x[2]]),
    ([0.0, 1], 0, x -> [1e4 * x[1] * x[2] - 1, exp(-x[1]) + exp(-x[2]) - 1.0001]),
    ([1.0, 1], 0, x -> [x[1] - 1e6, x[2] - 2e-6, x[1] * x[2] - 2]),
    ([1.0, 1], 0, x -> [(1.5, 2.25, 2.625)[i] - x[1] * (1 - x[2]^i) for i in 1:3]),
    ([0.3, 0.4], 124.36218235561, x -> [2 + 2i - exp(i * x[1]) - exp(i * x[2]) for i in 1:10]),
    ([-1.0, 0, 0], 0, helical),
    ([1.0, 1, 1], 8.2148773065789e-3, x -> [BARD[i] - (x[1] + i / ((16 - i) * x[2] + min(i, 16 - i) * x[3])) for i in 1:15]),
    ([0.4, 1, 0], 1.1279327696188e-8, x -> [x[1] * exp(-x[2] * ((8 - i) / 2 - x[3])^2 / 2) - GAUSS[i] for i in 1:15]),
    ([0.02, 4000, 250], 87.945855170396, x -> [x[1] * exp(x[2] / (45 + 5i + x[3])) - MEYER[i] for i in 1:16]),
    ([0.0, 10, 20], 0, x -> [exp(-0.1i * x[1]) - exp(-0.1i * x[2]) - x[3] * (exp(-0.1i) - exp(-i)) for i in 1:10]),
    ([3.0, -1, 0, 1], 0, x -> [x[1] + 10x[2], sqrt(5) * (x[3] - x[4]), (x[2] - 2x[3])^2, sqrt(10) * (x[1] - x[4])^2]),
    ([-3.0, -1, -3, -1], 0, x -> [10 * (x[2] - x[1]^2), 1 - x[1], sqrt(90) * (x[4] - x[3]^2), 1 - x[3], sqrt(10) * (x[2] + x[4] - 2), (x[2] - x[4]) / sqrt(10)]),
    ([0.25, 0.39, 0.415, 0.39], 3.0750560385e-4, x -> [KOWALIK[i] - x[1] * K[i] * (K[i] + x[2]) / (K[i] * (K[i] + x[3]) + x[4]) for i in 1:11]),
    ([25.0, 5, -5, -1], 85822.20162635628, x -> [(x[1] + i / 5 * x[2] - exp(i / 5))^2 + (x[3] + x[4] * sin(i / 5) - cos(i / 5))^2 for i in 1:20]),
    ([0.5, 1.5, -1, 0.01, 0.02], 5.4648946974942e-5, x -> [OSBORNE[i] - (x[1] + x[2] * exp(-10 * (i - 1) * x[4]) + x[3] * exp(-10 * (i - 1) * x[5])) for i in 1:33]),
    ([1.0, 2, 1, 1, 1, 1], 0, x -> [x[3] * exp(-t * x[1]) - x[4] * exp(-t * x[2]) + x[6] * exp(-t * x[5]) - (exp(-t) - 5exp(-10t) + 3exp(-4t)) for t in 0.1:0.1:1.3]),
    (zeros(6), 2.28767005355e-3, watson),
    (collect(1.0:10), 7.0876515e-5, x -> vcat(sqrt(1e-5) .* (x .- 1), sum(abs2, x) - 0.25)),
    ([1 - i / 10 for i in 1:10], 0, variable),
    (fill(0.1, 10), 0, trigonometric),
    (fill(-1.0, 30), 0, broyden)]

function woods(x)
    p, q = x[2] - x[1]^2, x[4] - x[3]^2
    [-200x[1] * p - (1 - x[1]), 200p + 20.2 * (x[2] - 1) + 19.8 * (x[4] - 1), -180x[3] * q - (1 - x[3]), 180q + 20.2 * (x[4] - 1) + 19.8 * (x[2] - 1)]
end
function watson_slopes(x)
    off = zero(x)
    for i in 1:29
        t = i / 29
        s = sum(x[j] * t^(j - 1) for j in eachindex(x))
        d = sum((j - 1) * x[j] * t^(j - 2) for j in 2:length(x)) - s^2 - 1
        for k in eachindex(x)
            off[k] += t^(k - 2) * (k - 1 - 2t * s) * d
        end
    end
    last = x[2] - x[1]^2 - 1
    off[1] += x[1] * (1 - 2last)
    off[2] += last
    off
end
function chebyquad(x)
    n = length(x)
    off = zero(x)
    for v in x
        before, this = one(v), 2v - 1
        twice = 2this
        for k in 1:n
            off[k] += this / n
            before, this = this, twice * this - before
        end
    end
    for k in 2:2:n
        off[k] += 1 / (k^2 - 1)
    end
    off
end
function brown(x)
    off = x .+ (sum(x) - length(x) - 1)
    off[end] = prod(x) - 1
    off
end
function string(x)
    n = length(x)
    h = 1 / (n + 1)
    [2x[i] - (i > 1 ? x[i-1] : 0) - (i < n ? x[i+1] : 0) + (x[i] + i * h + 1)^3 * h^2 / 2 for i in 1:n]
end
function integral(x)
    n = length(x)
    h = 1 / (n + 1)
    [x[k] + h / 2 * sum((min(j, k) * h) * (1 - max(j, k) * h) * (x[j] + j * h + 1)^3 for j in 1:n) for k in 1:n]
end
function variables(x)
    s = sum(j * (x[j] - 1) for j in eachindex(x))
    [x[k] - 1 + k * s * (1 + 2s^2) for k in eachindex(x)]
end
banded(x) = [x[k] * (2 + 5x[k]^2) + 1 - sum((x[j] * (1 + x[j]) for j in max(1, k - 5):min(length(x), k + 1) if j != k), init = zero(x[1])) for k in eachindex(x)]
parts(n) = [k / (n + 1) * (k / (n + 1) - 1) for k in 1:n]
spread(n) = [k / (n + 1) for k in 1:n]
const SYSTEMS = Any[([-1.2, 1], x -> [1 - x[1], 10 * (x[2] - x[1]^2)]), (PROBLEMS[12][1], PROBLEMS[12][3]), (PROBLEMS[3][1], PROBLEMS[3][3]),
    ([-3.0, -1, -3, -1], woods), ([-1.0, 0, 0], helical), (zeros(6), watson_slopes), (zeros(9), watson_slopes),
    ((spread(n), chebyquad) for n in (5, 6, 7, 9))..., (fill(0.5, 10), brown), (fill(0.5, 30), brown), (parts(10), string), (parts(100), string),
    (parts(10), integral), (fill(0.1, 10), trigonometric), ([1 - i / 10 for i in 1:10], variables), (fill(-1.0, 10), broyden), (fill(-1.0, 10), banded)]

# (an answer to a call with the slopes in it counts as one)
const asked = Ref(0)
function timed(run, name, of; turns = 5)
    best, right = Inf, 0
    for _ in 1:turns
        asked[] = 0
        best = min(best, @elapsed right = run())
    end
    @printf("%-40s%4d of %-4d%8d asked%10.3f ms\n", name, right, of, asked[], 1e3best)
    flush(stdout)
end

function read_curves(path)
    words = split(read(path, String))
    sets, at = [], 1
    next() = (at += 1; words[at-1])
    while at <= length(words)
        name = next()
        n, m = parse(Int, next()), parse(Int, next())
        take(count) = [parse(Float64, next()) for _ in 1:count]
        far, near, best = take(n), take(n), take(n)
        push!(sets, (name, far, near, best, permutedims(reshape(take(3m), 3, m))))
    end
    sets
end

function fits(sets; options...)
    right = 0
    for (name, far, near, best, data) in sets, start in (far, near)
        curve = CURVES[name]
        model(d, b) = (asked[] += 1; curve.(view(d, :, 1), view(d, :, 2), Ref(b)))
        try
            b = coef(curve_fit(model, data[:, 1:2], data[:, 3], start; options...))
            right += maximum(abs.(b ./ best .- 1)) < 1e-6
        catch
        end
    end
    right
end

is_right(value, lowest) = value - lowest < 1e-9 * max(lowest, 1)
function squares(algorithm)
    right = 0
    for (start, lowest, f) in PROBLEMS
        look(x, _) = (asked[] += 1; f(x))
        try
            u = solve(NonlinearLeastSquaresProblem(NonlinearFunction(look), start), algorithm; maxiters = 1000).u
            right += is_right(sum(abs2, f(u)), lowest)
        catch
        end
    end
    right
end
function heights(algorithm)
    right = 0
    for (start, lowest, f) in PROBLEMS
        try
            u = Optim.minimizer(optimize(x -> (asked[] += 1; sum(abs2, f(x))), start, algorithm))
            right += is_right(sum(abs2, f(u)), lowest)
        catch
        end
    end
    right
end
function valleys!(F, G, x)
    asked[] += 1
    s = 0.0
    @inbounds for i in 1:2:length(x)
        p, q = x[i+1] - x[i]^2, 1 - x[i]
        s += 100p^2 + q^2
        G === nothing || (G[i] = -400p * x[i] - 2q; G[i+1] = 200p)
    end
    s
end
function with_slopes(algorithm)
    u = Optim.minimizer(optimize(Optim.NLSolversBase.only_fg!(valleys!), [-1.2 + 0.1 * (i % 7) for i in 0:999], algorithm, Optim.Options(iterations = 10000)))
    maximum(abs.(u .- 1)) < 1e-6
end
# (one of them goes on for minutes without these)
function systems(algorithm...)
    right = 0
    for (start, f) in SYSTEMS, times in (1, 10, 100)
        look(x, _) = (asked[] += 1; f(x))
        try
            u = solve(NonlinearProblem(look, times .* start), algorithm...; maxiters = 200, maxtime = 2).u
            right += maximum(abs.(f(u))) < 1e-7
        catch
        end
    end
    right
end
function equations(algorithm...)
    u = solve(NonlinearProblem((x, _) -> (asked[] += 1; string(x)), zeros(100)), algorithm...).u
    maximum(abs.(string(u))) < 1e-9
end
const ZEROS = [(0.0, 1.0, 0.7390851332151607, x -> cos(x) - x), (0.0, 2pi, 0.8316604237910569, x -> x - 0.99sin(x) - 0.1),
    (-100.0, 700.0, 23.025850929940457, x -> exp(x) - 1e10), (-1.0, 4.0, 0.0, x -> x^9), (0.0, 5.0, 1.0, x -> (x - 1)^3), (0.0, 1.0, 1e-12, x -> x - 1e-12)]
zeros_of(method...) = sum(abs(find_zero(x -> (asked[] += 1; f(x)), (low, high), method...) - best) <= 1e-12 * max(1, abs(best)) for (low, high, best, f) in ZEROS)

const SETS = read_curves(ARGS[1])
timed(() -> fits(SETS), "LsqFit, 27 curves, 2 starts", 54; turns = 3)
timed(() -> fits(SETS; autodiff = :forwarddiff, maxIter = 1000, x_tol = 1e-12, g_tol = 1e-15), "  with exact slopes, tolerances 1e-12", 54; turns = 3)
timed(() -> squares(LevenbergMarquardt()), "NonlinearSolve LM, 22 problems", 22; turns = 3)
timed(() -> squares(TrustRegion()), "NonlinearSolve TrustRegion", 22; turns = 3)
timed(() -> heights(BFGS()), "Optim BFGS, 22 problems", 22; turns = 3)
timed(() -> heights(LBFGS()), "Optim L-BFGS, 22 problems", 22; turns = 3)
timed(() -> heights(NelderMead()), "Optim NelderMead, 22 problems", 22; turns = 3)
timed(() -> with_slopes(LBFGS()), "Optim L-BFGS, 1000 numbers, slopes", 1)
timed(() -> systems(), "NonlinearSolve, 20 systems, 3 starts", 60; turns = 3)
timed(() -> equations(), "NonlinearSolve, 100 equations", 1)
timed(() -> zeros_of(), "Roots, 6 zeros", 6)
timed(() -> zeros_of(Roots.Chandrupatla()), "Roots Chandrupatla, 6 zeros", 6)
