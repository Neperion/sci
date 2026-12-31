# Lowest points, fits, equations and zeros with SciPy (see minima.nox).
#
#   nox run -O fast bench/minima.nox -- curves > curves.txt
#   python bench/minima.py curves.txt
import sys
import time
import warnings

import numpy as np
from scipy import optimize

warnings.simplefilter("ignore")
np.seterr(all="ignore")
exp, cos, sin = np.exp, np.cos, np.sin


def waves(x, b):
    t = 2 * np.pi * x
    return (b[0] + b[1] * cos(t / 12) + b[2] * sin(t / 12) + b[4] * cos(t / b[3]) + b[5] * sin(t / b[3])
            + b[7] * cos(t / b[6]) + b[8] * sin(t / b[6]))


peaks = lambda x, z, b: b[0] * exp(-b[1] * x) + b[2] * exp(-((x - b[3]) / b[4])**2) + b[5] * exp(-((x - b[6]) / b[7])**2)
sums = lambda x, z, b: b[0] * exp(-b[1] * x) + b[2] * exp(-b[3] * x) + b[4] * exp(-b[5] * x)
cubics = lambda x, z, b: (b[0] + x * (b[1] + x * (b[2] + x * b[3]))) / (1 + x * (b[4] + x * (b[5] + x * b[6])))
chwirut = lambda x, z, b: exp(-b[0] * x) / (b[1] + b[2] * x)
CURVES = {
    "Bennett5": lambda x, z, b: b[0] * (b[1] + x)**(-1 / b[2]),
    "BoxBOD": lambda x, z, b: b[0] * (1 - exp(-b[1] * x)),
    "Chwirut1": chwirut, "Chwirut2": chwirut,
    "DanWood": lambda x, z, b: b[0] * x**b[1],
    "ENSO": lambda x, z, b: waves(x, b),
    "Eckerle4": lambda x, z, b: b[0] / b[1] * exp(-0.5 * ((x - b[2]) / b[1])**2),
    "Gauss1": peaks, "Gauss2": peaks, "Gauss3": peaks,
    "Hahn1": cubics, "Thurber": cubics,
    "Kirby2": lambda x, z, b: (b[0] + x * (b[1] + x * b[2])) / (1 + x * (b[3] + x * b[4])),
    "Lanczos1": sums, "Lanczos2": sums, "Lanczos3": sums,
    "MGH09": lambda x, z, b: b[0] * (x * x + x * b[1]) / (x * x + x * b[2] + b[3]),
    "MGH10": lambda x, z, b: b[0] * exp(b[1] / (x + b[2])),
    "MGH17": lambda x, z, b: b[0] + b[1] * exp(-x * b[3]) + b[2] * exp(-x * b[4]),
    "Misra1a": lambda x, z, b: b[0] * (1 - exp(-b[1] * x)),
    "Misra1b": lambda x, z, b: b[0] * (1 - (1 + b[1] * x / 2)**-2),
    "Misra1c": lambda x, z, b: b[0] * (1 - (1 + 2 * b[1] * x)**-0.5),
    "Misra1d": lambda x, z, b: b[0] * b[1] * x / (1 + b[1] * x),
    "Nelson": lambda x, z, b: b[0] - b[1] * x * exp(-b[2] * z),
    "Rat42": lambda x, z, b: b[0] / (1 + exp(b[1] - b[2] * x)),
    "Rat43": lambda x, z, b: b[0] / (1 + exp(b[1] - b[2] * x))**(1 / b[3]),
    "Roszman1": lambda x, z, b: b[0] - b[1] * x - np.arctan(b[2] / (x - b[3])) / np.pi,
}


def helical(x):
    t = np.arctan2(x[1], x[0]) / (2 * np.pi)
    if x[0] < 0 and t < 0:
        t += 1
    return [10 * (x[2] - 10 * t), 10 * (np.hypot(x[0], x[1]) - 1), x[2]]


def watson(x):
    n = len(x)
    t = np.arange(1, 30) / 29
    powers = t[:, None]**np.arange(n)
    s = powers @ x
    return np.concatenate([powers[:, :n - 1] @ (np.arange(1, n) * x[1:]) - s * s - 1, [x[0], x[1] - x[0]**2 - 1]])


def variable(x):
    s = np.sum(np.arange(1, len(x) + 1) * (x - 1))
    return np.concatenate([x - 1, [s, s * s]])


def broyden(x):
    return (3 - 2 * x) * x - np.concatenate([[0], x[:-1]]) - 2 * np.concatenate([x[1:], [0]]) + 1


BARD = np.array([0.14, 0.18, 0.22, 0.25, 0.29, 0.32, 0.35, 0.39, 0.37, 0.58, 0.73, 0.96, 1.34, 2.10, 4.39])
u = np.arange(1, 16.0)
GAUSS = np.array([0.0009, 0.0044, 0.0175, 0.0540, 0.1295, 0.2420, 0.3521, 0.3989])
GAUSS = np.concatenate([GAUSS, GAUSS[6::-1]])
MEYER = np.array([34780, 28610, 23650, 19630, 16370, 13720, 11540, 9744, 8261, 7030, 6005, 5147, 4427, 3820, 3307, 2872.0])
KOWALIK = np.array([0.1957, 0.1947, 0.1735, 0.1600, 0.0844, 0.0627, 0.0456, 0.0342, 0.0323, 0.0235, 0.0246])
k = np.array([4, 2, 1, 0.5, 0.25, 0.167, 0.125, 0.1, 0.0833, 0.0714, 0.0625])
OSBORNE = np.array([
    0.844, 0.908, 0.932, 0.936, 0.925, 0.908, 0.881, 0.850, 0.818, 0.784, 0.751, 0.718, 0.685, 0.658, 0.628, 0.603, 0.580,
    0.558, 0.538, 0.522, 0.506, 0.490, 0.478, 0.467, 0.457, 0.448, 0.438, 0.431, 0.424, 0.420, 0.414, 0.411, 0.406])
i10, d, o, s = np.arange(1, 11), np.arange(1, 21) / 5, 10.0 * np.arange(33), 0.1 * np.arange(1, 14)
b10 = 0.1 * i10
BIGGS = exp(-s) - 5 * exp(-10 * s) + 3 * exp(-4 * s)
# name, start, lowest sum of the squares, the numbers
PROBLEMS = [
    ("rosenbrock", [-1.2, 1], 0, lambda x: [10 * (x[1] - x[0]**2), 1 - x[0]]),
    ("freudenstein", [0.5, -2], 48.98425367924,
     lambda x: [-13 + x[0] + ((5 - x[1]) * x[1] - 2) * x[1], -29 + x[0] + ((x[1] + 1) * x[1] - 14) * x[1]]),
    ("powell bad", [0, 1], 0, lambda x: [1e4 * x[0] * x[1] - 1, exp(-x[0]) + exp(-x[1]) - 1.0001]),
    ("brown bad", [1, 1], 0, lambda x: [x[0] - 1e6, x[1] - 2e-6, x[0] * x[1] - 2]),
    ("beale", [1, 1], 0, lambda x: np.array([1.5, 2.25, 2.625]) - x[0] * (1 - x[1]**np.arange(1, 4))),
    ("jennrich", [0.3, 0.4], 124.36218235561, lambda x: 2 + 2 * i10 - exp(i10 * x[0]) - exp(i10 * x[1])),
    ("helical", [-1, 0, 0], 0, helical),
    ("bard", [1, 1, 1], 8.2148773065789e-3, lambda x: BARD - (x[0] + u / ((16 - u) * x[1] + np.minimum(u, 16 - u) * x[2]))),
    ("gauss", [0.4, 1, 0], 1.1279327696188e-8, lambda x: x[0] * exp(-x[1] * ((8 - u) / 2 - x[2])**2 / 2) - GAUSS),
    ("meyer", [0.02, 4000, 250], 87.945855170396, lambda x: x[0] * exp(x[1] / (45 + 5 * np.arange(1, 17) + x[2])) - MEYER),
    ("box", [0, 10, 20], 0, lambda x: exp(-b10 * x[0]) - exp(-b10 * x[1]) - x[2] * (exp(-b10) - exp(-10 * b10))),
    ("powell singular", [3, -1, 0, 1], 0,
     lambda x: [x[0] + 10 * x[1], 5**0.5 * (x[2] - x[3]), (x[1] - 2 * x[2])**2, 10**0.5 * (x[0] - x[3])**2]),
    ("wood", [-3, -1, -3, -1], 0,
     lambda x: [10 * (x[1] - x[0]**2), 1 - x[0], 90**0.5 * (x[3] - x[2]**2), 1 - x[2], 10**0.5 * (x[1] + x[3] - 2), (x[1] - x[3]) / 10**0.5]),
    ("kowalik", [0.25, 0.39, 0.415, 0.39], 3.0750560385e-4, lambda x: KOWALIK - x[0] * k * (k + x[1]) / (k * (k + x[2]) + x[3])),
    ("brown dennis", [25, 5, -5, -1], 85822.20162635628,
     lambda x: (x[0] + d * x[1] - exp(d))**2 + (x[2] + x[3] * sin(d) - cos(d))**2),
    ("osborne 1", [0.5, 1.5, -1, 0.01, 0.02], 5.4648946974942e-5, lambda x: OSBORNE - (x[0] + x[1] * exp(-o * x[3]) + x[2] * exp(-o * x[4]))),
    ("biggs", [1, 2, 1, 1, 1, 1], 0, lambda x: x[2] * exp(-s * x[0]) - x[3] * exp(-s * x[1]) + x[5] * exp(-s * x[4]) - BIGGS),
    ("watson 6", [0] * 6, 2.28767005355e-3, watson),
    ("penalty 10", list(range(1, 11)), 7.0876515e-5, lambda x: np.concatenate([1e-5**0.5 * (x - 1), [np.sum(x * x) - 0.25]])),
    ("variable 10", [1 - i / 10 for i in range(1, 11)], 0, variable),
    ("trigonometric 10", [0.1] * 10, 0, lambda x: 10 - np.sum(cos(x)) + i10 * (1 - cos(x)) - sin(x)),
    ("broyden 30", [-1] * 30, 0, broyden),
]

asked = 0


def counted(f):
    def g(*a):
        global asked
        asked += 1
        return f(*a)
    return g


def timed(name, of, run):
    global asked
    best = 1e9
    for _ in range(5):
        asked = 0
        began = time.perf_counter()
        right = run()
        best = min(best, time.perf_counter() - began)
    print(f"{name:<34}{right:4d} of {of:<4d}{asked:8d} asked{best * 1e3:10.3f} ms")


def read_curves(path):
    words = iter(open(path).read().split())
    sets = []
    for name in words:
        n, m = int(next(words)), int(next(words))
        take = lambda count: np.array([float(next(words)) for _ in range(count)])
        far, near, best = take(n), take(n), take(n)
        sets.append((name, far, near, best, take(3 * m).reshape(m, 3)))
    return sets


def fits(sets, **options):
    right = 0
    for name, far, near, best, data in sets:
        x, z, y = data.T
        for start in far, near:
            try:
                p, _ = optimize.curve_fit(counted(lambda _, *b: CURVES[name](x, z, b)), x, y, p0=start, **options)
                right += np.max(np.abs(p / best - 1)) < 1e-6
            except RuntimeError:
                pass
    return right


def is_right(value, lowest):
    return value - lowest < 1e-9 * max(lowest, 1)


def squares(**options):
    right = 0
    for _, start, lowest, f in PROBLEMS:
        r = optimize.least_squares(counted(lambda x: np.asarray(f(x), float)), np.array(start, float), **options)
        right += is_right(2 * r.cost, lowest)
    return right


def heights(**options):
    right = 0
    for _, start, lowest, f in PROBLEMS:
        r = optimize.minimize(counted(lambda x: float(np.sum(np.asarray(f(x))**2))), np.array(start, float), **options)
        right += is_right(r.fun, lowest)
    return right


def valleys(x):
    p, q = x[1::2] - x[::2]**2, 1 - x[::2]
    slopes = np.empty_like(x)
    slopes[::2] = -400 * p * x[::2] - 2 * q
    slopes[1::2] = 200 * p
    return np.sum(100 * p * p + q * q), slopes


def with_slopes(**options):
    r = optimize.minimize(counted(valleys), -1.2 + 0.1 * (np.arange(1000) % 7), jac=True, **options)
    return int(np.max(np.abs(r.x - 1)) < 1e-6)


def woods(x):
    p, q = x[1] - x[0]**2, x[3] - x[2]**2
    return [-200 * x[0] * p - (1 - x[0]), 200 * p + 20.2 * (x[1] - 1) + 19.8 * (x[3] - 1),
            -180 * x[2] * q - (1 - x[2]), 180 * q + 20.2 * (x[3] - 1) + 19.8 * (x[1] - 1)]


def watson_slopes(x):
    n = len(x)
    k = np.arange(n)
    off = np.zeros(n)
    for t in np.arange(1, 30) / 29:
        powers = t**k
        total = powers @ x
        off += powers / t * (k - 2 * t * total) * ((k[1:] * powers[:-1]) @ x[1:] - total * total - 1)
    last = x[1] - x[0]**2 - 1
    off[0] += x[0] * (1 - 2 * last)
    off[1] += last
    return off


def chebyquad(x):
    n = len(x)
    off, before, this = np.zeros(n), np.ones(n), 2 * x - 1
    twice = 2 * this
    for k in range(n):
        off[k] = this.sum() / n + (1 / ((k + 1)**2 - 1) if k % 2 else 0)
        before, this = this, twice * this - before
    return off


def brown(x):
    off = x + x.sum() - len(x) - 1
    off[-1] = np.prod(x) - 1
    return off


def integral(x):
    n = len(x)
    t = np.arange(1, n + 1) / (n + 1)
    both = np.where(t[None, :] <= t[:, None], (1 - t[:, None]) * t[None, :], t[:, None] * (1 - t[None, :]))
    return x + both @ (x + t + 1)**3 / (2 * (n + 1))


def variables(x):
    k = np.arange(1, len(x) + 1)
    total = np.sum(k * (x - 1))
    return x - 1 + k * total * (1 + 2 * total**2)


def banded(x):
    n = len(x)
    off = x * (2 + 5 * x * x) + 1
    for k in range(n):
        for j in range(max(0, k - 5), min(n, k + 2)):
            if j != k:
                off[k] -= x[j] * (1 + x[j])
    return off


def parts(n):
    t = np.arange(1, n + 1) / (n + 1)
    return t * (t - 1)


def string(x):
    n = len(x)
    t = x + np.arange(1, n + 1) / (n + 1) + 1
    e = np.concatenate([[0], x, [0]])
    return 2 * x - e[:-2] - e[2:] + 0.5 * t**3 / (n + 1)**2


of = {name: (start, f) for name, start, _, f in PROBLEMS}
SYSTEMS = [of[name] for name in ("rosenbrock", "powell singular", "powell bad", "helical", "trigonometric 10")] + [
    ([-3, -1, -3, -1], woods), ([0] * 6, watson_slopes), ([0] * 9, watson_slopes),
    *((np.arange(1, n + 1) / (n + 1), chebyquad) for n in (5, 6, 7, 9)), ([0.5] * 10, brown), ([0.5] * 30, brown),
    (parts(10), string), (parts(100), string), (parts(10), integral), ([1 - i / 10 for i in range(1, 11)], variables),
    ([-1] * 10, broyden), ([-1] * 10, banded)]


def systems(method):
    right = 0
    for start, f in SYSTEMS:
        for times in 1, 10, 100:
            r = optimize.root(counted(lambda x: np.asarray(f(x), float)), times * np.array(start, float), method=method)
            right += np.max(np.abs(f(r.x))) < 1e-7
    return right


def equations(method):
    r = optimize.root(counted(string), np.zeros(100), method=method)
    return int(np.max(np.abs(string(r.x))) < 1e-9)


ZEROS = [
    (0, 1, 0.7390851332151607, lambda x: np.cos(x) - x),
    (0, 2 * np.pi, 0.8316604237910569, lambda x: x - 0.99 * np.sin(x) - 0.1),
    (-100, 700, 23.025850929940457, lambda x: np.exp(x) - 1e10),
    (-1, 4, 0, lambda x: x**9),
    (0, 5, 1, lambda x: (x - 1)**3),
    (0, 1, 1e-12, lambda x: x - 1e-12),
]


def zeros(method):
    right = 0
    for low, high, best, f in ZEROS:
        try:
            right += abs(method(counted(f), low, high) - best) <= 1e-12 * max(1, abs(best))
        except RuntimeError:
            pass
    return right


sets = read_curves(sys.argv[1])
timed("curve_fit, 27 curves, 2 starts", 54, lambda: fits(sets))
timed("  with method trf, 1e-12", 54, lambda: fits(sets, method="trf", x_scale="jac", ftol=1e-12, xtol=1e-12, gtol=1e-12, max_nfev=1000))
timed("least_squares lm, 22 problems", 22, lambda: squares(method="lm"))
timed("least_squares trf, 22 problems", 22, lambda: squares())
timed("minimize BFGS, 22 problems", 22, lambda: heights())
timed("minimize L-BFGS-B, 22 problems", 22, lambda: heights(method="L-BFGS-B"))
timed("  BFGS with gtol 1e-12", 22, lambda: heights(options=dict(gtol=1e-12)))
timed("  L-BFGS-B with ftol 0, gtol 1e-14", 22, lambda: heights(method="L-BFGS-B", options=dict(ftol=0, gtol=1e-14, maxfun=100000, maxiter=10000)))
timed("minimize Nelder-Mead, 22 problems", 22, lambda: heights(method="Nelder-Mead"))
timed("L-BFGS-B, 1000 numbers, slopes", 1, lambda: with_slopes(method="L-BFGS-B"))
timed("  with ftol 0, gtol 1e-8", 1, lambda: with_slopes(method="L-BFGS-B", options=dict(ftol=0, gtol=1e-8)))
timed("root hybr, 20 systems, 3 starts", 60, lambda: systems("hybr"))
timed("root lm, 20 systems, 3 starts", 60, lambda: systems("lm"))
timed("root hybr, 100 equations", 1, lambda: equations("hybr"))
timed("brentq, 6 zeros", 6, lambda: zeros(optimize.brentq))
timed("toms748, 6 zeros", 6, lambda: zeros(optimize.toms748))
