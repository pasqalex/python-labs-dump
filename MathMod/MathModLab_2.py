import sys

import numpy as np
import sympy as sp
from scipy.integrate import quad
from scipy.linalg import solve_banded

PI = np.pi


def lin(a, b, c):
    out = ""
    for coef, name in ((a, "x"), (b, "y"), (c, "")):
        if abs(coef) < 1e-12:
            continue
        mag = abs(coef)
        term = (f"{mag:g}" if (name == "" or mag != 1) else "") + name
        out += (f" {'-' if coef < 0 else '+'} " if out else ("-" if coef < 0 else "")) + term
    return out or "0"


# ----------------------------------------------------------------- задача 1
def task1():
    print("\nЗадача 1")
    x, y, C1 = sp.symbols("x y C1")
    P, Q = x, x * y + x * sp.exp(x)
    Y = sp.Function("Y")
    slope = sp.simplify(Q / P)
    sol = sp.dsolve(sp.Eq(Y(x).diff(x), slope))
    Phi = sp.simplify(sp.solve(sol, C1)[0].subs(Y(x), y))
    print(f"Φ(x,y) = {Phi}")


# ----------------------------------------------------------------- задача 2
def task2(A=1.0, B=2.0, C=10.0):
    print("\nЗадача 2")
    a11, a12, a22 = A, B / 2, C
    D = a12 ** 2 - a11 * a22
    typ = "эллиптический" if D < -1e-12 else ("гиперболический" if D > 1e-12 else "параболический")
    print(f"Δ = {D:g}  =>  {typ}")

    sw = abs(a11) < 1e-12 and abs(a22) > 1e-12
    m11 = a22 if sw else a11
    if abs(m11) < 1e-12:
        rows = [(1.0, 0.0), (0.0, 1.0)]
    elif D < -1e-12:
        r = np.sqrt(-D)
        rows = [(-a12 / m11, 1.0), (r / m11, 0.0)]
    elif D > 1e-12:
        r = np.sqrt(D)
        l1, l2 = (a12 + r) / m11, (a12 - r) / m11
        rows = [(-l1, 1.0), (-l2, 1.0)]
    else:
        lam = a12 / m11
        rows = [(-lam, 1.0), (1.0, 0.0)]
    if sw:
        rows = [(q, p) for p, q in rows]
    J = np.array(rows)
    (p1, q1), (p2, q2) = J
    print(f"ξ = {lin(p1, q1, 0)},   η = {lin(p2, q2, 0)}")

    N = J @ np.array([[a11, a12], [a12, a22]]) @ J.T
    cxx, cxy, cyy = [0.0 if abs(v) < 1e-12 else v for v in (N[0, 0], 2 * N[0, 1], N[1, 1])]
    print(f"{cxx:g}·U_ξξ + {cxy:g}·U_ξη + {cyy:g}·U_ηη = 0")


# ----------------------------------------------------------------- вспомогательные
def sin_coeffs(g, l, N):
    return np.array([2 / l * quad(g, 0, l, weight="sin", wvar=n * PI / l, limit=200)[0]
                     for n in range(1, N + 1)])


# ----------------------------------------------------------------- задача 3
def task3(a=4.0, l=PI / 2, N=500):
    print("\nЗадача 3")
    n = np.arange(1, N + 1)
    k, w = n * PI / l, a * n * PI / l
    An = sin_coeffs(lambda x: x, l, N)
    U = lambda t, x: np.sum(An * np.cos(w * t) * np.sin(k * x))

    xs = np.array([0.25, 0.5, 0.75]) * l
    ts = [0.0, 0.1, 0.2, 0.3, 0.5]
    print(f"{'t \\ x':>8} " + " ".join(f"{x:9.3f}" for x in xs))
    print("-" * (9 + 10 * len(xs)))
    for t in ts:
        print(f"{t:8.3f} " + " ".join(f"{U(t, x):9.5f}" for x in xs))


# ----------------------------------------------------------------- задача 4
def task4(a=1.0, l=1.0, Om=2.0, N=200):
    print("\nЗадача 4")
    n = np.arange(1, N + 1)
    k, w = n * PI / l, a * n * PI / l
    fn = sin_coeffs(lambda x: x, l, N)

    def U(t, x, M=N):
        wm, km, fm = w[:M], k[:M], fn[:M]
        Tn = fm / (wm**2 - Om**2) * (np.sin(Om * t) - Om / wm * np.sin(wm * t))
        return np.sum(Tn * np.sin(km * x))

    xs = np.array([0.25, 0.5, 0.75]) * l
    ts = [0.0, 0.5, 1.0, 2.0, 3.0]
    print(f"{'t \\ x':>8} " + " ".join(f"{x:10.3f}" for x in xs))
    print("-" * (9 + 11 * len(xs)))
    for t in ts:
        print(f"{t:8.3f} " + " ".join(f"{U(t, x):10.6f}" for x in xs))


# ----------------------------------------------------------------- задача 5
F5 = lambda t, x: 2 * x * (t + 1)
G0 = lambda t: t
G1 = lambda t: np.sin(t)
U0 = lambda x: x


def heat(N, tau, theta, T=1.0, l=1.0, times=(0.5, 1.0), rannacher=False):
    h = l / N
    x = np.linspace(0, l, N + 1)
    u = U0(x)
    u[0], u[N] = G0(0.0), G1(0.0)

    def step(u, t, dt, th):
        r = dt / h**2
        src = th * F5(t + dt, x) + (1 - th) * F5(t, x)
        rhs = u[1:-1] + (1 - th) * r * (u[:-2] - 2 * u[1:-1] + u[2:]) + dt * src[1:-1]
        g0, g1 = G0(t + dt), G1(t + dt)
        if th == 0:
            sol = rhs
        else:
            rhs[0] += th * r * g0
            rhs[-1] += th * r * g1
            n = N - 1
            ab = np.zeros((3, n))
            ab[0, 1:] = ab[2, :-1] = -th * r
            ab[1] = 1 + 2 * th * r
            sol = solve_banded((1, 1), ab, rhs)
        return np.concatenate(([g0], sol, [g1]))

    want = {round(t / tau): t for t in times}
    snaps = {}
    for n in range(round(T / tau)):
        t = n * tau
        if n == 0 and rannacher:
            u = step(step(u, t, tau / 2, 1.0), t + tau / 2, tau / 2, 1.0)
        else:
            u = step(u, t, tau, theta)
        if n + 1 in want:
            snaps[want[n + 1]] = u.copy()
    return x, snaps, u


def task5(l=1.0):
    print("\nЗадача 5")
    times = (0.5, 1.0)

    N = 20
    h = l / N
    tau_e, tau_i = 0.4 * h * h, 0.01
    xe, se, _ = heat(N, tau_e, 0.0, times=times)
    _, sb, _ = heat(N, tau_i, 1.0, times=times)
    _, sc, _ = heat(N, tau_i, 0.5, times=times, rannacher=True)
    NR = 320
    tau_r = 0.5 * l / NR
    _, sr, _ = heat(NR, tau_r, 0.5, times=times, rannacher=True)
    ratio = NR // N

    for t in times:
        print(f"t = {t:g}:")
        print(f"{'x':>6} {'явная':>10} {'неявная':>10} {'КН':>10} {'эталон':>10}")
        for i in range(0, N + 1, 4):
            print(f"{xe[i]:6.2f} {se[t][i]:10.6f} {sb[t][i]:10.6f} {sc[t][i]:10.6f} {sr[t][i*ratio]:10.6f}")

    print(f"\n{'t':>6} {'явная':>10} {'неявная':>10} {'КН':>10}")
    for t in times:
        err = lambda s: np.max(abs(s[t] - sr[t][::ratio]))
        print(f"{t:6.2f} {err(se):10.2e} {err(sb):10.2e} {err(sc):10.2e}")

    print("\nУстойчивость явной схемы:")
    for r in (0.4, 0.5, 0.6):
        _, _, u = heat(N, r * h * h, 0.0)
        print(f"r = {r:.1f}:  max|U| при t≈1 = {np.max(abs(u)):.3e}")


TASKS = {"1": task1, "2": task2, "3": task3, "4": task4, "5": task5}

if __name__ == "__main__":
    for key in sys.argv[1:] or sorted(TASKS):
        TASKS[key]()