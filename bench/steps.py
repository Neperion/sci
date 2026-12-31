# The same as steps.nox with SciPy, for the matrices that `steps.nox -- write DIRECTORY` leaves
# there: python3 bench/steps.py DIRECTORY
#
# SciPy has the steps, but nothing that makes them few: "layers" are those of pyamg, which has to
# be told what kind of system it is; "plain" is SciPy alone.
import sys, time, warnings
import numpy as np, scipy.sparse as sp, scipy.sparse.linalg as sl, pyamg

warnings.filterwarnings("ignore")
print(f"{'':<8}{'':<8}{'unknowns':>10}{'items':>10}{'ms':>10}{'wrong by':>10}{'steps':>7}")
for name in sys.argv[2:] or ["heat", "ground", "solid", "wind", "flat"]:
    with open(f"{sys.argv[1]}/{name}", "rb") as file:
        n, count = np.fromfile(file, np.int64, 2)
        rows, columns = np.fromfile(file, np.int32, count), np.fromfile(file, np.int32, count)
        m = sp.csr_matrix((np.fromfile(file, np.float64, count), (rows, columns)), shape=(n, n))
    answer = (np.arange(n) * 7919 % 1000) / 1000
    b = m @ answer
    even = name != "wind"
    for way in ["layers", "plain"]:
        steps = [0]
        def step(_):
            steps[0] += 1
        best = 1e9
        for _ in range(1 if n > 500_000 or way == "plain" else 2):
            steps[0] = 0
            start = time.perf_counter()
            if way == "plain":
                nearly = None
            elif name == "solid":
                modes = np.zeros((n, 3))
                for k in range(3):
                    modes[k::3, k] = 1
                block = m.tobsr((3, 3))
                nearly = pyamg.smoothed_aggregation_solver(block, modes).aspreconditioner()
            elif even:
                nearly = pyamg.smoothed_aggregation_solver(m).aspreconditioner()
            else:
                nearly = pyamg.smoothed_aggregation_solver(m, symmetry="nonsymmetric").aspreconditioner()
            if even:
                x, info = sl.cg(m, b, rtol=1e-13, maxiter=3000, M=nearly, callback=step)
            else:
                x, info = sl.gmres(m, b, rtol=1e-13, maxiter=100, restart=40, M=nearly, callback=step, callback_type="pr_norm")
            best = min(best, time.perf_counter() - start)
        off = abs(x - answer).max()
        print(f"{name:<8}{way:<8}{n:10}{count:10}{best * 1e3:10.0f}{off:10.1e}{steps[0]:7}{'' if info == 0 else '  not finished'}", flush=True)
