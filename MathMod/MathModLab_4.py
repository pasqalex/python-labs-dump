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


def fmt(v, nd=4):
    s = f"{float(v):.{nd}f}".rstrip("0").rstrip(".")
    return "0" if s in ("-0", "") else s


def plot_task1(A, b, c, verts, p, save=None):
    try:
        import matplotlib
        if save:
            matplotlib.use("Agg")
        import matplotlib.pyplot as plt
    except ImportError:
        return

    m = len(b)
    Fmax = c @ p
    poly = np.array([v[0] for v in verts])
    cuts = sorted(b[i] / A[i, j] for i in range(m) for j in range(2) if A[i, j] > 0)
    lim = 1.1 * max(cuts[-2] if len(cuts) > 1 else cuts[-1], poly.max())

    fig, ax = plt.subplots(figsize=(9, 8))

    def line(a1, a2, rhs, **kw):
        if abs(a2) > 1e-12:
            ax.axline((0, rhs / a2), slope=-a1 / a2, **kw)
        else:
            ax.axvline(rhs / a1, **kw)

    ax.fill(poly[:, 0], poly[:, 1], color="tab:green", alpha=0.2, label="odr")
    for i in range(m):
        line(A[i, 0], A[i, 1], b[i], color=f"C{i}", lw=1.8,
             label=f"({i+1}) {A[i,0]:g}x1+{A[i,1]:g}x2={b[i]:g}")
    line(c[0], c[1], 0.5 * Fmax, color="gray", ls=":", lw=1.5,
         label=f"F={fmt(0.5*Fmax)}")
    line(c[0], c[1], Fmax, color="black", ls="--", lw=1.5,
         label=f"F={fmt(Fmax)}")

    g = c / np.linalg.norm(c) * 0.25 * lim
    ax.annotate("", xy=g, xytext=(0, 0),
                arrowprops=dict(arrowstyle="-|>", color="red", lw=2, shrinkA=0, shrinkB=0))
    ax.annotate(f"grad F=({c[0]:g},{c[1]:g})", xy=g, xytext=(6, -4),
                textcoords="offset points", color="red")

    ax.plot(poly[:, 0], poly[:, 1], "ko", ms=5)
    ax.plot(*p, "r*", ms=16, zorder=5, label="opt")
    center = poly.mean(axis=0)
    for v, _ in verts:
        d = v - center
        d = d / np.linalg.norm(d)
        ax.annotate(f"({fmt(v[0],2)};{fmt(v[1],2)})", xy=v, xytext=(24*d[0], 16*d[1]),
                    textcoords="offset points", ha="center", va="center", fontsize=9,
                    bbox=dict(boxstyle="round,pad=0.2", fc="white", ec="none", alpha=0.85))

    ax.set_xlim(-0.08 * lim, lim)
    ax.set_ylim(-0.08 * lim, lim)
    ax.set_aspect("equal")
    ax.axhline(0, color="black", lw=1)
    ax.axvline(0, color="black", lw=1)
    ax.grid(alpha=0.3)
    ax.set_xlabel("x1")
    ax.set_ylabel("x2")
    ax.set_title(f"x1={fmt(p[0])}, x2={fmt(p[1])}, Fmax={fmt(Fmax)}")
    ax.legend(loc="upper right", fontsize=9)
    fig.tight_layout()
    if save:
        fig.savefig(save, dpi=150)
    else:
        plt.show()
    plt.close(fig)


def task1(plot=True, save=None):
    d = DATA1
    nm = d["names"]
    c = np.array(d["profit"], float)
    m = len(d["stock"])
    A = np.array([[d["usage"][j][i] for j in range(2)] for i in range(m)], float)
    b = np.array(d["stock"], float)

    lines = [(A[i, 0], A[i, 1], b[i], f"({i+1})") for i in range(m)]
    lines += [(1.0, 0.0, 0.0, "x1=0"), (0.0, 1.0, 0.0, "x2=0")]
    feas = lambda p: (p[0] >= -1e-9 and p[1] >= -1e-9 and np.all(A @ p <= b + 1e-9))
    verts = []
    for (l1, l2) in itertools.combinations(lines, 2):
        M = np.array([[l1[0], l1[1]], [l2[0], l2[1]]])
        if abs(np.linalg.det(M)) < 1e-12:
            continue
        p = np.linalg.solve(M, [l1[2], l2[2]]) + 0.0
        p[np.abs(p) < 1e-9] = 0.0
        if feas(p) and not any(np.allclose(p, q[0]) for q in verts):
            verts.append((p, f"{l1[3]} / {l2[3]}"))
    cen = np.mean([v[0] for v in verts], axis=0)
    verts.sort(key=lambda v: np.arctan2(v[0][1] - cen[1], v[0][0] - cen[0]))

    best = max(verts, key=lambda v: c @ v[0])
    p = best[0]

    print(f"x1 = {fmt(p[0])}, x2 = {fmt(p[1])}, Fmax = {fmt(c @ p)}")

    if plot:
        plot_task1(A, b, c, verts, p, save)


def simplex(c, A, b, names, slack_names):
    m, n = len(A), len(c)
    cols = list(names) + list(slack_names)
    T = [[Fr(v) for v in A[i]] + [Fr(int(i == j)) for j in range(m)] + [Fr(b[i])] for i in range(m)]
    cost = [Fr(v) for v in c] + [Fr(0)] * m
    basis = [n + i for i in range(m)]

    def zrow():
        return [sum(cost[basis[i]] * T[i][j] for i in range(m)) - (cost[j] if j < n + m else 0)
                for j in range(n + m + 1)]

    while True:
        z = zrow()
        enter = min(range(n + m), key=lambda j: (z[j], j))
        if z[enter] >= 0:
            break
        ratios = [T[i][-1] / T[i][enter] if T[i][enter] > 0 else None for i in range(m)]
        cand = [(r, i) for i, r in enumerate(ratios) if r is not None]
        if not cand:
            raise RuntimeError("unbounded")
        leave = min(cand)[1]
        pv = T[leave][enter]
        T[leave] = [v / pv for v in T[leave]]
        for i in range(m):
            if i != leave and T[i][enter] != 0:
                f = T[i][enter]
                T[i] = [a - f * bb for a, bb in zip(T[i], T[leave])]
        basis[leave] = enter
    return T, basis, zrow(), cols


def task2():
    d = DATA2
    prod, res = d["products"], d["resources"]
    R, b, c = d["R"], d["stock"], d["profit"]
    n, m = len(c), len(b)

    sl = [f"s{i+1}" for i in range(m)]
    T, basis, z, cols = simplex(c, R, b, prod, sl)
    x = [Fr(0)] * (n + m)
    for i in range(m):
        x[basis[i]] = T[i][-1]
    Z = z[-1]

    print(" ".join(f"{prod[j]}={fmt(x[j])}" for j in range(n)) + f" Pmax={fmt(Z)}")
    for i in range(m):
        print(f"{res[i]}: s{i+1}={fmt(x[n + i])}")


if __name__ == "__main__":
    args = [a for a in sys.argv[1:] if not a.startswith("--")]
    which = args or ["1", "2"]
    if "1" in which:
        save = "task1.png" if "--save" in sys.argv else None
        task1(plot="--no-plot" not in sys.argv, save=save)
    if "2" in which:
        task2()