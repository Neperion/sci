# The equations of equations.nox, with SciPy: python3 bench/equations.py
# (or only some of them: python3 bench/equations.py clock tube)
import sys
import time
import numpy as np
from scipy.integrate import solve_ivp

MASSES = np.arange(1.0, 8.0)

def orbit(t, u):
    m = 0.012277471; k = 1 - m; x, y, a, b = u
    p = ((x + m)**2 + y**2)**1.5; q = ((x - k)**2 + y**2)**1.5
    return [a, b, x + 2 * b - k * (x + m) / p - m * (x - k) / q, y - 2 * a - k * y / p - m * y / q]

def stars(t, u):
    x, y = u[:7], u[7:14]
    dx = x[None, :] - x[:, None]; dy = y[None, :] - y[:, None]
    r = dx * dx + dy * dy
    np.fill_diagonal(r, 1.0)
    w = MASSES / (r * np.sqrt(r))
    return np.concatenate([u[14:], (w * dx).sum(1), (w * dy).sum(1)])

def clock(t, y):
    return [77.27 * (y[1] + y[0] * (1 - 8.375e-6 * y[0] - y[1])), (y[2] - (1 + y[0]) * y[1]) / 77.27, 0.161 * (y[0] - y[2])]

# (the two substances side by side, so that all slopes are near the diagonal)
def tube(t, u):
    n = len(u) // 2; c = (n + 1)**2 / 50
    x = np.concatenate([[1.0], u[0::2], [1.0]]); y = np.concatenate([[3.0], u[1::2], [3.0]])
    d = np.empty_like(u); xx = x[1:-1]; yy = y[1:-1]
    d[0::2] = 1 + xx * xx * yy - 4 * xx + c * (x[:-2] - 2 * xx + x[2:])
    d[1::2] = 3 * xx - xx * xx * yy + c * (y[:-2] - 2 * yy + y[2:])
    return d

n = 500
start = np.empty(1000); start[0::2] = 1 + np.sin(2 * np.pi * np.arange(1, 501) / 501); start[1::2] = 3.0
from scipy.sparse import diags
near = diags([np.ones(1000 - abs(k)) for k in range(-2, 3)], list(range(-2, 3)))
QUICK = [("RK45", {}), ("DOP853", {}), ("LSODA", {})]
STIFF = [("Radau", {}), ("BDF", {}), ("LSODA", {})]
problems = [
    ("orbit", orbit, [0.994, 0.0, 0.0, -2.00158510637908252], 17.0652165601579625, QUICK, [0, 1], [0.99399999999990885, -3.0309430229977433e-13], 1.0),
    ("stars", stars, [3.0, 3, -1, -3, 2, -2, 2, 3, -3, 2, 0, 0, -4, 4, 0, 0, 0, 0, 0, 1.75, -1.5, 0, 0, 0, -1.25, 1, 0, 0], 3.0, QUICK, list(range(7)),
     [0.37061391439705127, 3.2372840920572332, -3.2225590324183235, 0.6597091455775308, 0.34255817071565797, 1.5621721014006311, -0.70030929222124949], 1.0),
    ("clock", clock, [1.0, 2.0, 3.0], 360.0, STIFF, [0, 1, 2], [1.0008148703185231, 1228.1785215511607, 132.0554942827215], 0.0),
    ("tube", tube, start, 10.0, [("Radau", {"jac_sparsity": near}), ("BDF", {"jac_sparsity": near}), ("LSODA", {"lband": 2, "uband": 2})], [0, 1, 498, 499],
     [0.99482519789693113, 3.0065248703015621, 0.42985550808965706, 3.6881025887871055], 0.0),
]
for name, f, u0, t, methods, places, numbers, least in problems:
    if sys.argv[1:] and name not in sys.argv:
        continue
    for method, more in methods:
        runs = []
        for k in np.arange(3, 13, 0.5):
            went = time.perf_counter()
            s = solve_ivp(f, (0, t), u0, method=method, rtol=10.0**-k, atol=10.0**-k * (1e-3 if name == "clock" else 1), t_eval=[t], **more)
            took = time.perf_counter() - went
            if not s.success or s.y.shape[1] == 0:
                continue
            off = np.max(np.abs(s.y[places, -1] - numbers) / np.maximum(np.abs(numbers), least))
            runs.append((off, 1000 * took, s.nfev))
        line = f"{name:<8}{method:<12}"
        for goal in (1e-4, 1e-8):
            # the fastest that is as exact, as are all stricter ones
            i = max([i for i, r in enumerate(runs) if r[0] > goal], default=-1) + 1
            line += f"{'-':>12}{'':9}" if i >= len(runs) else f"{runs[i][1]:12.3f}{runs[i][2]:9d}"
        print(line, flush=True)
