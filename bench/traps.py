# The mistakes of traps.nox, with NumPy: python3 bench/traps.py
import numpy as np

def say(what, f):
    try:
        print(f"{what:<34}{f()}")
    except Exception as e:
        print(f"{what:<34}{type(e).__name__}: {e}")

np.set_printoptions(linewidth=200, precision=4)
singular = np.array([[0.1, 0.2, 0.3], [0.4, 0.5, 0.6], [0.7, 0.8, 0.9]])
say("solve, singular", lambda: np.linalg.solve(singular, [1.0, 2.0, 4.0]))
hilbert = np.array([[1 / (i + j + 1) for j in range(15)] for i in range(15)])
say("solve, Hilbert 15 (all 1)", lambda: np.linalg.solve(hilbert, hilbert @ np.ones(15)))
slanted = np.array([[1.0, 2.0], [3.0, 4.0]])
say("symmetric eigenvalues, it isn't", lambda: np.linalg.eigvalsh(slanted))
say("eigenvalues of (1 2, 3 4)", lambda: np.linalg.eigvals(slanted))
say("eigenvalues of (0 -1, 1 0)", lambda: np.linalg.eigvals(np.array([[0.0, -1.0], [1.0, 0.0]])))
slanted[0, 1] = np.nan
say("the same with a NaN above", lambda: np.linalg.eigvalsh(slanted))
say("column + row", lambda: (np.ones((3, 1)) + np.ones((1, 3))).shape)
say("sum of 1e7 f32 of 0.1, each row", lambda: np.full((2, 10_000_000), 0.1, np.float32).sum(axis=1))
say("the same, each column", lambda: np.full((10_000_000, 2), 0.1, np.float32).sum(axis=0))
say("sum of 100 i8 of 100", lambda: np.full(100, 100, np.int8).sum())
x = np.array([1.0, 2, 3, 4, 5])
x[1:5] = x[0:4]
say("x[1..5] = x[0..4]", lambda: x)
m = np.array([[(i * 7 + j * 13) % 11 for j in range(300)] for i in range(300)], float)
right = m[50:250, 50:250] @ m[50:250, 50:250]
np.matmul(m[50:250, 50:250], m[50:250, 50:250], out=m[:200, :200])
say("product over its own operand", lambda: "right" if np.array_equal(m[:200, :200], right) else "wrong")
x = np.array([1.0, 2, 3, 4, 5])
say("irfft of rfft of 5 numbers", lambda: np.fft.irfft(np.fft.rfft(x)))
say("5 numbers by 8 weights, inside", lambda: np.convolve(x, np.ones(8), "valid"))
say("the same, as many as before", lambda: f"{len(np.convolve(x, np.ones(8), 'same'))} numbers")
few = np.array([4, 7, 13, 16]) + 1e9
say("variance of 4, 7, 13, 16 + 1e9", lambda: few.var())
say("running sum of 1e7 f32 of 0.1", lambda: np.full(10_000_000, 0.1, np.float32).cumsum()[-1])
steps = [0.1, 0.2, 0.3, 0.3, 0.6, 0.7, 1.0]
say(".1 .2 .3 .3 .6 .7 1, by tenths", lambda: np.histogram(steps, 10, (0, 1))[0])
say("1, 2, NaN, 9 between 0 and 4", lambda: np.histogram([1, 2, np.nan, 9], 4, (0, 4))[0])
waves = np.sin(np.arange(1000.0))
say("correlation with 0.1 everywhere", lambda: np.corrcoef(np.full(1000, 0.1), waves)[0, 1])
say("covariance of 1000 days, 3 sensors", lambda: np.cov(np.outer(waves, [0, 1, 2])).shape)
# (with SciPy)
from scipy import sparse
from scipy.sparse import linalg

ring = sparse.diags_array([-1.0, -1, 2, -1, -1], offsets=[-49, -1, 0, 1, 49], shape=(50, 50), format="csc")
say("50 pipes in a ring, 1 flows in", lambda: linalg.spsolve(ring, np.eye(50)[0])[[0, -1]])
steep = sparse.diags_array([-10.1, 1], offsets=[-1, 0], shape=(400, 400), format="csc")
say("each 10.1 times the last, all .1", lambda: linalg.spsolve(steep, steep @ np.full(400, 0.1))[[0, -1]])
def row(wind):
    return sparse.diags_array([-1.0 - wind, 2, -1 + wind], offsets=[-1, 0, 1], shape=(1000, 1000), format="csr")
def by_steps(m, b, places):
    x, info = linalg.cg(m, b)
    return f"{x[places]}, info is {info}"
ease = np.where(np.arange(30) // 10 % 2 == 1, 1e-4, 1.0)
between = 2 * ease[1:] * ease[:-1] / (ease[1:] + ease[:-1])
across = sparse.diags_array([-1.0, np.r_[1, np.full(28, 2.0), 1], -1.0], offsets=[-1, 0, 1], shape=(30, 30))
upwards = sparse.diags_array([-between, np.r_[2 * ease[0], between] + np.r_[between, 0], -between], offsets=[-1, 0, 1])
layers = (sparse.kron(upwards, sparse.eye_array(30)) + sparse.kron(sparse.diags_array(ease), across)).tocsr()
say("above layers of felt, 1", lambda: by_steps(layers, layers @ np.ones(900), -1))
say("not symmetric, 1 at both ends", lambda: by_steps(row(0.5), row(0.5) @ np.ones(1000), [0, -1]))
say("symmetric but for rounding: is", lambda: "LU, as every matrix")

from scipy.integrate import solve_ivp

def ode(f, start, end, **options):
    s = solve_ivp(f, (0, end), start, **options)
    return f"{s.y[0, -1]:.6g}" + ("" if s.success else f", success is False: {s.message}")

say("spring after 100 turns, 1", lambda: ode(lambda t, y: [y[1], -y[0]], [1, 0], 200 * np.pi))
say("1e-9 dying away, 6.738e-12", lambda: ode(lambda t, y: -y, [1e-9], 5))
say("y' = y² until 2, ends at 1", lambda: ode(lambda t, y: y**2, [1], 2))
say("relay by a stiff method, 0", lambda: ode(lambda t, y: [y[1], -1 if y[0] > 0 else 1], [0, 1], 40, method="Radau", rtol=1e-6, atol=1e-6))

from scipy import optimize

def lowest(f, start, **options):
    r = optimize.minimize(f, start, **options)
    return f"{r.x}, success is {r.success}"

say("lowest place of exp(-x)", lambda: lowest(lambda x: np.exp(-x[0]), [0.0]))
say("lowest place of cos from 0, pi", lambda: lowest(lambda x: np.cos(x[0]), [0.0]))
say("lowest of 1e-9 (x - 3)², 3", lambda: lowest(lambda x: 1e-9 * (x[0] - 3)**2, [0.0]))
say("lowest of (x / 1e6 - 3)², 3e6", lambda: lowest(lambda x: (x[0] / 1e6 - 3)**2, [1e6]))
say("slopes with a wrong sign, 1 2", lambda: lowest(
    lambda x: ((x[0] - 1)**2 + 10 * (x[1] - 2)**2, np.array([2 * (x[0] - 1), -20 * (x[1] - 2)])), [0.0, 0.0], jac=True, method="L-BFGS-B"))
say("zero of tan between 1 and 2", lambda: optimize.brentq(np.tan, 1, 2))
say("x² + 1 = 0 from 1", lambda: optimize.fsolve(lambda x: x**2 + 1, 1.0))
x = np.linspace(0, 4, 20)
y = 2.5 * np.exp(-1.3 * x) + 0.5
decay = lambda x, a, b, c: a * np.exp(-b * x) + c
say("2.5e-9 e^(-1.3 x) + 5e-10 >= 0", lambda: optimize.curve_fit(decay, x, 1e-9 * y, [1e-9, 1, 1e-9], bounds=(0, np.inf))[0])
say("2.5 e^(-1.3 x) + 0.5, in f32", lambda: optimize.curve_fit(lambda *a: decay(*a).astype(np.float32), x, y, [1, 1, 1])[0])
say("a curve that ignores a parameter", lambda: optimize.curve_fit(lambda x, a, b, c, d: decay(x, a, b, c), x, y, [1, 1, 1, 1])[0])
for off in 0.05, 0.5:
    say(f"errors, each value off by {off}", lambda: np.sqrt(np.diag(optimize.curve_fit(decay, x, y + 0.05 * np.sin(50 * x), sigma=np.full(20, off))[1])))
