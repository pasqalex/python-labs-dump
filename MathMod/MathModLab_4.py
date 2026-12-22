import sys
import itertools
from fractions import Fraction as Fr
import numpy as np

DATA1 = dict(
    names=("A", "B"),
    usage=[[6, 3, 2],
           [3, 4, 5]],
    stock=[102, 91, 105],
    profit=[5, 9],
)

DATA2 = dict(
    products=("N1", "N2", "N3"),
    resources=("P1", "P2", "P3"),
    R=[[1, 8, 5],
       [4, 1, 6],
       [5, 2, 2]],
    stock=[43, 74, 35],
    profit=[5, 7, 6],
)


def hr(t):
    print(t)


def fmt(v, nd=4):
    s = f"{float(v):.{nd}f}".rstrip("0").rstrip(".")
    return "0" if s in ("-0", "") else s


def task1(plot=False):
    d = DATA1
    nm = d["names"]
    c = np.array(d["profit"], float)
    m = len(d["stock"])
    A = np.array([[d["usage"][j][i] for j in range(2)] for i in range(m)], float)
    b = np.array(d["stock"], float)
    hr("graphical method")
    print(f"variables: x1 = {nm[0]}, x2 = {nm[1]}")
    print(f"objective: F = {c[0]:g} x1 + {c[1]:g} x2 -> max")
    print("constraints:")
    for i in range(m):
        print(f"  resource {i+1}: {A[i,0]:g} x1 + {A[i,1]:g} x2 <= {b[i]:g}")
    print("  x1 >= 0, x2 >= 0")

    print("lines (axis intercepts):")
    for i in range(m):
        print(f"  ({i+1}) {A[i,0]:g} x1 + {A[i,1]:g} x2 = {b[i]:g}: "
              f"({b[i]/A[i,0]:.4g}, 0) and (0, {b[i]/A[i,1]:.4g})")

    lines = [(A[i, 0], A[i, 1], b[i], f"({i+1})") for i in range(m)]
    lines += [(1.0, 0.0, 0.0, "x1=0"), (0.0, 1.0, 0.0, "x2=0")]
    feas = lambda p: (p[0] >= -1e-9 and p[1] >= -1e-9 and np.all(A @ p <= b + 1e-9))
    verts = []
    for (l1, l2) in itertools.combinations(lines, 2):
        M = np.array([[l1[0], l1[1]], [l2[0], l2[1]]])
        if abs(np.linalg.det(M)) < 1e-12:
            continue
        p = np.linalg.solve(M, [l1[2], l2[2]])
        if feas(p) and not any(np.allclose(p, q[0]) for q in verts):
            verts.append((p, f"{l1[3]} / {l2[3]}"))
    cen = np.mean([v[0] for v in verts], axis=0)
    verts.sort(key=lambda v: np.arctan2(v[0][1] - cen[1], v[0][0] - cen[0]))

    print("vertices and F:")
    print("x1 x2 F intersection")
    best = max(verts, key=lambda v: c @ v[0])
    for p, lab in verts:
        mark = " max" if np.allclose(p, best[0]) else ""
        print(f"{p[0]:.4f} {p[1]:.4f} {c@p:.4f} {lab}{mark}")

    p = best[0]
    print(f"grad F = ({c[0]:g}, {c[1]:g})")
    print("level lines:")
    for C in (0.5 * (c @ p), c @ p):
        print(f"  C = {C:8.3f}: ({C/c[0]:.3f}, 0) and (0, {C/c[1]:.3f})")
    print(f"optimum: x1 = {fmt(p[0])}, x2 = {fmt(p[1])}, F_max = {fmt(c@p)}")
    print(f"answer: produce {fmt(p[0])} of {nm[0]} and {fmt(p[1])} of {nm[1]}, profit {fmt(c@p)}")
    print("resource leftovers:")
    for i in range(m):
        used = A[i] @ p
        st = "fully used" if abs(b[i] - used) < 1e-9 else "leftover"
        print(f"  resource {i+1}: used {used:g} of {b[i]:g}, left {b[i]-used:g} - {st}")
    print(f"integer solution: {'yes' if np.allclose(p, np.round(p)) else 'no'}")

    try:
        import matplotlib.pyplot as plt
        xmax = max(v[0][0] for v in verts) * 1.15 + 1
        ymax = max(v[0][1] for v in verts) * 1.15 + 1
        xs = np.linspace(0, xmax, 200)
        plt.figure(figsize=(7, 6))
        for i in range(m):
            plt.plot(xs, (b[i] - A[i, 0] * xs) / A[i, 1],
                     label=f"({i+1}) {A[i,0]:g}x1+{A[i,1]:g}x2={b[i]:g}")
        poly = np.array([v[0] for v in verts])
        plt.fill(poly[:, 0], poly[:, 1], alpha=0.25, label="feasible")
        plt.plot(xs, (c @ p - c[0] * xs) / c[1], "k--", label=f"F={c@p:g}")
        plt.arrow(0, 0, c[0], c[1], head_width=0.5, color="r")
        plt.plot(*p, "r*", ms=14)
        plt.xlim(0, xmax)
        plt.ylim(0, ymax)
        plt.grid(alpha=.3)
        plt.legend()
        plt.xlabel("x1")
        plt.ylabel("x2")
        plt.title("task1 graphical method")
        plt.tight_layout()
        plt.show()
    except ImportError:
        print("matplotlib not installed")


def simplex(c, A, b, names, slack_names):
    m, n = len(A), len(c)
    cols = list(names) + list(slack_names)
    T = [[Fr(v) for v in A[i]] + [Fr(int(i == j)) for j in range(m)] + [Fr(b[i])] for i in range(m)]
    cost = [Fr(v) for v in c] + [Fr(0)] * m
    basis = [n + i for i in range(m)]

    def zrow():
        z = [sum(cost[basis[i]] * T[i][j] for i in range(m)) - (cost[j] if j < n + m else 0)
             for j in range(n + m + 1)]
        return z

    def show(it, enter=None, leave=None, ratios=None):
        print(f"simplex table {it}")
        print("basis Cb " + " ".join(cols) + " b ratio")
        for i in range(m):
            r = ratios[i] if ratios else None
            print(f"{cols[basis[i]]} {fmt(cost[basis[i]])} " +
                  " ".join(fmt(T[i][j]) for j in range(n + m)) +
                  f" {fmt(T[i][-1])} {'' if r is None else fmt(r)}")
        z = zrow()
        print("delta " + " ".join(fmt(z[j]) for j in range(n + m)) + f" {fmt(z[-1])}")
        if enter is not None:
            print(f"enter: {cols[enter]} (delta = {fmt(z[enter])}), leave: {cols[basis[leave]]}, pivot = {fmt(T[leave][enter])}")

    it = 1
    while True:
        z = zrow()
        enter = min(range(n + m), key=lambda j: (z[j], j))
        if z[enter] >= 0:
            show(it)
            print("all delta >= 0, optimal")
            break
        ratios = [T[i][-1] / T[i][enter] if T[i][enter] > 0 else None for i in range(m)]
        cand = [(r, i) for i, r in enumerate(ratios) if r is not None]
        if not cand:
            show(it, ratios=ratios)
            raise RuntimeError("unbounded")
        leave = min(cand)[1]
        show(it, enter, leave, ratios)
        pv = T[leave][enter]
        T[leave] = [v / pv for v in T[leave]]
        for i in range(m):
            if i != leave and T[i][enter] != 0:
                f = T[i][enter]
                T[i] = [a - f * bb for a, bb in zip(T[i], T[leave])]
        basis[leave] = enter
        it += 1
    return T, basis, zrow(), cols, it


def task2():
    d = DATA2
    prod, res = d["products"], d["resources"]
    R, b, c = d["R"], d["stock"], d["profit"]
    n, m = len(c), len(b)
    hr("simplex method")
    print("model: P = " + " + ".join(f"{c[j]} {prod[j]}" for j in range(n)) + " -> max")
    for i in range(m):
        print("  " + " + ".join(f"{R[i][j]} {prod[j]}" for j in range(n)) + f" <= {b[i]} ({res[i]})")
    print("  " + ", ".join(prod) + " >= 0")
    for i in range(m):
        print("  " + " + ".join(f"{R[i][j]} {prod[j]}" for j in range(n)) + f" + s{i+1} = {b[i]}")

    sl = [f"s{i+1}" for i in range(m)]
    T, basis, z, cols, iters = simplex(c, R, b, prod, sl)
    x = [Fr(0)] * (n + m)
    for i in range(m):
        x[basis[i]] = T[i][-1]
    Z = z[-1]
    print("optimal plan:")
    for j in range(n):
        print(f"  {prod[j]} = {x[j]} approx {fmt(x[j])}" + (" (not produced)" if x[j] == 0 else ""))
    print(f"max profit: P = {Z} approx {fmt(Z)}")
    print("leftovers:")
    for i in range(m):
        used = sum(Fr(R[i][j]) * x[j] for j in range(n))
        st = "scarce" if x[n + i] == 0 else "surplus"
        print(f"  {res[i]}: stock {b[i]}, used {fmt(used)}, left s{i+1} = {x[n+i]} approx {fmt(x[n+i])} - {st}")

    print("dual prices:")
    y = [z[n + i] for i in range(m)]
    for i in range(m):
        if y[i] != 0:
            print(f"  y_{res[i]} = {y[i]} approx {fmt(y[i])}, +1 unit of {res[i]} gives {fmt(y[i])}")
        else:
            print(f"  y_{res[i]} = 0, resource surplus")
    dual = sum(Fr(b[i]) * y[i] for i in range(m))
    print(f"check: {fmt(dual)} {'=' if dual == Z else '!='} P = {fmt(Z)}")

    print("reduced costs for non-basic products:")
    any_ = False
    for j in range(n):
        if j not in basis:
            any_ = True
            print(f"  {prod[j]}: delta = {fmt(z[j])}")
    if not any_:
        print("all products in plan")

    print("stability ranges:")
    for i in range(m):
        col = [T[k][n + i] for k in range(m)]
        xb = [T[k][-1] for k in range(m)]
        lo = max([-xb[k] / col[k] for k in range(m) if col[k] > 0], default=None)
        hi = min([-xb[k] / col[k] for k in range(m) if col[k] < 0], default=None)
        lo_s = "-inf" if lo is None else fmt(b[i] + lo)
        hi_s = "+inf" if hi is None else fmt(b[i] + hi)
        print(f"  {res[i]}: stock {b[i]} in [{lo_s}, {hi_s}]")

    Afull = np.hstack([np.array(R, float), np.eye(m)])
    cfull = np.array(list(c) + [0] * m, float)
    best, bestx = -1e18, None
    for B in itertools.combinations(range(n + m), m):
        Bm = Afull[:, B]
        if abs(np.linalg.det(Bm)) < 1e-12:
            continue
        xb = np.linalg.solve(Bm, b)
        if np.all(xb >= -1e-9) and cfull[list(B)] @ xb > best:
            best = cfull[list(B)] @ xb
            bestx = (B, xb)
    print(f"brute force check: max P = {best:.6f}, simplex: {float(Z):.6f} "
          f"{'match' if abs(best - float(Z)) < 1e-8 else 'mismatch'}")


if __name__ == "__main__":
    args = [a for a in sys.argv[1:] if not a.startswith("--")]
    which = args or ["1", "2"]
    if "1" in which:
        task1()
    if "2" in which:
        task2()