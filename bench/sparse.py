# The same as sparse.nox with SciPy, for the matrices that `sparse.nox -- write DIRECTORY`
# leaves there: python3 bench/sparse.py DIRECTORY
import sys, time, warnings
import numpy as np, scipy.sparse as sp, scipy.sparse.linalg as sl

def timed(f):
    best, began, runs = 1e9, time.perf_counter(), 0
    while runs < 3 or time.perf_counter() - began < 0.3:
        start = time.perf_counter()
        f()
        best = min(best, time.perf_counter() - start)
        runs += 1
        if best > 5:
            break
    return best * 1e3

print(f"{'ms':<12}{'unknowns':>9}{'items':>9}{'factors':>10}{'solve':>9}{'wrong by':>10}{'· vector':>10}{'· itself':>10}{'in factors':>12}")
for name in sys.argv[2:] or ["flat", "body", "solid", "windy_flat", "windy_body", "circuit", "plant"]:
    with open(f"{sys.argv[1]}/{name}", "rb") as file:
        n, count = np.fromfile(file, np.int64, 2)
        rows, columns = np.fromfile(file, np.int32, count), np.fromfile(file, np.int32, count)
        m = sp.csr_matrix((np.fromfile(file, np.float64, count), (rows, columns)), shape=(n, n))
    turned, ones = m.tocsc(), np.ones(n)
    b = m @ ones
    vector = timed(lambda: m @ ones)
    def itself():
        (m @ m).sort_indices()
    square = timed(itself)
    f = [None]
    def factor():
        f[0] = sl.splu(turned)
    try:
        factors = timed(factor)
        x = f[0].solve(b)
        solve = timed(lambda: f[0].solve(b))
        print(f"{name:<12}{n:9}{count:9}{factors:10.1f}{solve:9.1f}{abs(x - 1).max():10.1e}{vector:10.2f}{square:10.1f}{f[0].L.nnz + f[0].U.nnz:12}", flush=True)
    except (RuntimeError, MemoryError) as error:
        print(f"{name:<12}{n:9}{count:9} {error}", flush=True)
