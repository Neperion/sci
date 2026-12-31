# The same as speed.nox with NumPy: OPENBLAS_NUM_THREADS=1 python3 bench/speed.py
# (scipy, where it is installed, for the Cholesky and QR factors alone).
import time
import numpy as np

def timed(name, f):
    best, began, runs = 1e9, time.perf_counter(), 0
    while runs < 5 or time.perf_counter() - began < 0.25:
        start = time.perf_counter()
        f()
        best = min(best, time.perf_counter() - start)
        runs += 1
    print(f"{name:<28}{best * 1e3:10.4f}", flush=True)

random = np.random.default_rng(1)
m = random.random((1000, 1000))
n, o = 1.0 - m, m * 0.5
out = np.empty((1000, 1000))
timed("a + 2b - c", lambda: m + 2.0 * n - o)
timed("a + b", lambda: np.add(m, n, out=out))
timed("a + b, b turned", lambda: np.add(m, n.T, out=out))
timed("sum", lambda: m.sum())
timed("sum of each column", lambda: m.sum(axis=0))
timed("sum of each row", lambda: m.sum(axis=1))
timed("largest", lambda: m.max())
timed("dot", lambda: np.dot(m.ravel(), n.ravel()))
timed("norm", lambda: np.linalg.norm(m))
v = m[:, 0].copy()
w = np.empty(1000)
timed("matrix by vector", lambda: np.matmul(m, v, out=w))
print()
small, small_out = m[:100, :100].copy(), np.empty((100, 100))
m32, out32 = m.astype(np.float32), np.empty((1000, 1000), np.float32)
p = m @ m.T + 1000.0 * np.eye(1000)
tall = m[:, :100]
timed("matrix by matrix, 100", lambda: np.matmul(small, small, out=small_out))
timed("matrix by matrix", lambda: np.matmul(m, m, out=out))
timed("matrix by matrix, f32", lambda: np.matmul(m32, m32, out=out32))
timed("solve", lambda: np.linalg.solve(m, v))
timed("inverse", lambda: np.linalg.inv(m))
timed("Cholesky", lambda: np.linalg.cholesky(p))
timed("QR", lambda: np.linalg.qr(m, mode="raw"))
timed("least squares, 1000 by 100", lambda: np.linalg.lstsq(tall, v))
even = m + m.T
timed("eigen, symmetric", lambda: np.linalg.eigh(even))
timed("eigenvalues, symmetric", lambda: np.linalg.eigvalsh(even))
timed("eigen", lambda: np.linalg.eig(m))
timed("eigenvalues", lambda: np.linalg.eigvals(m))
timed("SVD", lambda: np.linalg.svd(m))
timed("singular values", lambda: np.linalg.svd(m, compute_uv=False))
timed("SVD, 1000 by 100", lambda: np.linalg.svd(tall, full_matrices=False))
for n in (1000, 1024, 1009, 1 << 20):
    x = random.random(n)
    z = x + 0j
    timed(f"FFT, {n}", lambda: np.fft.fft(z))
    timed(f"FFT, {n}, real numbers", lambda: np.fft.rfft(x))
z = m + 0j
half = np.fft.rfft2(m)
timed("FFT, 1000 by 1000", lambda: np.fft.fft2(z))
timed("FFT, 1000 by 1000, real", lambda: np.fft.rfft2(m))
timed("and back", lambda: np.fft.irfft2(half))
x = random.random(100000)
for n in (31, 1000):
    timed(f"convolve, 100000 by {n}", lambda: np.convolve(x, x[:n]))
print()
x, y = m.ravel(), o.ravel()
timed("variance", lambda: x.var(ddof=1))
timed("variance of each column", lambda: m.var(axis=0, ddof=1))
timed("variance of each row", lambda: m.var(axis=1, ddof=1))
timed("median", lambda: np.median(x))
timed("three quantiles", lambda: np.quantile(x, [0.05, 0.5, 0.95]))
timed("median of each column", lambda: np.median(m, axis=0))
timed("median of each row", lambda: np.median(m, axis=1))
timed("correlation of two", lambda: np.corrcoef(x, y))
timed("covariance of 1000", lambda: np.cov(m, rowvar=False))
timed("correlation of 1000", lambda: np.corrcoef(m, rowvar=False))
timed("histogram of 100 bins", lambda: np.histogram(x, 100))
timed("running sum", lambda: np.cumsum(x))
timed("running sum of each column", lambda: np.cumsum(m, axis=0))
timed("sorted", lambda: np.sort(x))
timed("the order to sort by", lambda: np.argsort(x, kind="stable"))
