# The same as speed.nox with Julia: julia -t 1 bench/speed.jl [threads of BLAS]
# (with the packages FFTW and DSP: ] add FFTW DSP)
using LinearAlgebra, Random, Printf, FFTW, DSP

BLAS.set_num_threads(isempty(ARGS) ? 1 : parse(Int, ARGS[1]))
FFTW.set_num_threads(BLAS.get_num_threads())

function timed(f, name)
    f()
    best, began, runs = Inf, time_ns(), 0
    while runs < 5 || time_ns() - began < 250_000_000
        start = time_ns()
        f()
        best = min(best, time_ns() - start)
        runs += 1
    end
    @printf("%-28s%10.4f\n", name, best / 1e6)
end

function main()
    Random.seed!(1)
    m = rand(1000, 1000)
    n, o = 1.0 .- m, m .* 0.5
    out = similar(m)
    timed(() -> out .= m .+ 2.0 .* n .- o, "a + 2b - c")
    timed(() -> out .= m .+ n, "a + b")
    timed(() -> out .= m .+ transpose(n), "a + b, b turned")
    timed(() -> sum(m), "sum")
    # (columns are what lies side by side here, rows in the others)
    timed(() -> sum(m, dims = 2), "sum of each column")
    timed(() -> sum(m, dims = 1), "sum of each row")
    timed(() -> maximum(m), "largest")
    timed(() -> dot(m, n), "dot")
    timed(() -> norm(m), "norm")
    v = m[:, 1]
    w = similar(v)
    timed(() -> mul!(w, m, v), "matrix by vector")
    println()
    small, m32 = m[1:100, 1:100], Float32.(m)
    small_out, out32 = similar(small), similar(m32)
    p = Symmetric(m * m' + 1000.0 * I)
    tall = m[:, 1:100]
    timed(() -> mul!(small_out, small, small), "matrix by matrix, 100")
    timed(() -> mul!(out, m, m), "matrix by matrix")
    timed(() -> mul!(out32, m32, m32), "matrix by matrix, f32")
    timed(() -> m \ v, "solve")
    timed(() -> inv(m), "inverse")
    timed(() -> cholesky(p), "Cholesky")
    timed(() -> qr(m), "QR")
    timed(() -> tall \ v, "least squares, 1000 by 100")
    even = Symmetric(m + m')
    timed(() -> eigen(even), "eigen, symmetric")
    timed(() -> eigvals(even), "eigenvalues, symmetric")
    timed(() -> svd(m), "SVD")
    timed(() -> svdvals(m), "singular values")
    timed(() -> svd(tall), "SVD, 1000 by 100")
    for n in (1000, 1024, 1009, 1 << 20)
        x = rand(n)
        z = complex(x)
        timed(() -> fft(z), "FFT, $n")
        timed(() -> rfft(x), "FFT, $n, real numbers")
    end
    z = complex(m)
    half = rfft(m)
    timed(() -> fft(z), "FFT, 1000 by 1000")
    timed(() -> rfft(m), "FFT, 1000 by 1000, real")
    timed(() -> irfft(half, 1000), "and back")
    x = rand(100000)
    for n in (31, 1000)
        timed(() -> conv(x, x[1:n]), "convolve, 100000 by $n")
    end
end

main()
