import math
import numpy as np

A = math.pi / 6
B = math.pi / 4
NODES = 7  #число узлов для гаусса и чебышева


def f(x):
    return 1.0 / math.tan(2 * x)

def exact_value():
    return 0.5 * (math.log(abs(math.sin(2 * B))) - math.log(abs(math.sin(2 * A))))

def trapezoid(a, b, n):
    h = (b - a) / n
    s = (f(a) + f(b)) / 2
    for i in range(1, n):
        s += f(a + i * h)
    return h * s

def simpson(a, b, n):
    if n % 2 != 0:
        raise ValueError("для формулы Симпсона n должно быть чётным")
    h = (b - a) / n
    s = f(a) + f(b)
    for i in range(1, n):
        s += (4 if i % 2 == 1 else 2) * f(a + i * h)
    return h / 3 * s

def newton(a, b, n):
    if n % 3 != 0:
        raise ValueError("для формулы Ньютона n должно быть кратно 3")
    h = (b - a) / n
    s = 0.0
    for i in range(n // 3):
        x0 = a + 3 * i * h
        s += f(x0) + 3 * f(x0 + h) + 3 * f(x0 + 2 * h) + f(x0 + 3 * h)
    return 3 * h / 8 * s

def chebyshev_nodes(n=NODES):
    if n != 7:
        raise ValueError("для n = 7")
    p1 = n / 6.0   # sum u
    p2 = n / 10.0  # sum u^2
    p3 = n / 14.0  # sum u^3
    e1 = p1
    e2 = (e1 * p1 - p2) / 2
    e3 = (e2 * p1 - e1 * p2 + p3) / 3
    u = np.sort(np.roots([1.0, -e1, e2, -e3]).real)
    t = np.sqrt(u)
    return np.sort(np.concatenate([-t, [0.0], t]))

def legendre(n, x):
    p_prev, p = 1.0, x
    if n == 0:
        return 1.0, 0.0
    for k in range(1, n):
        p_prev, p = p, ((2 * k + 1) * x * p - k * p_prev) / (k + 1) #P_n(x) и P_{n-1}(x) по рекуррентной формуле (k+1) P_{k+1} = (2k+1) x P_k - k P_{k-1}
    return p, p_prev

def legendre_roots(n=NODES):
    grid = np.linspace(-1.0, 1.0, 2001)
    vals = [legendre(n, x)[0] for x in grid]
    roots = []
    for i in range(len(grid) - 1): #нули Pn делением пополам. Прогоняем отрезок -1:1 и на каждом подотрезке делим пополам со сменой знака
        lo, hi = grid[i], grid[i + 1]
        flo, fhi = vals[i], vals[i + 1]
        if flo == 0.0:
            roots.append(lo)
        elif flo * fhi < 0:
            for _ in range(100):
                mid = (lo + hi) / 2
                fm = legendre(n, mid)[0]
                if flo * fm <= 0:
                    hi = mid
                else:
                    lo, flo = mid, fm
            roots.append((lo + hi) / 2)
    return np.array(roots)

def gauss_weights(t):
    n = len(t)
    V = np.vander(t, n, increasing=True).T
    rhs = np.array([2.0 / (k + 1) if k % 2 == 0 else 0.0 for k in range(n)])
    return np.linalg.solve(V, rhs)

def chebyshev(a, b, m, t):
    n = len(t)
    h = (b - a) / m
    total = 0.0
    for i in range(m):
        za, zb = a + i * h, a + (i + 1) * h
        mid, half = (za + zb) / 2, (zb - za) / 2
        total += (zb - za) / n * sum(f(mid + half * tj) for tj in t) #составная формула для чебышева
    return total

def gauss(a, b, m, t, w):
    h = (b - a) / m
    total = 0.0
    for i in range(m):
        za, zb = a + i * h, a + (i + 1) * h
        mid, half = (za + zb) / 2, (zb - za) / 2
        total += half * sum(wj * f(mid + half * tj) for tj, wj in zip(t, w)) #составная формула для гаусса
    return total

def report(title, values, exact): #дефолт аутпут
    print(f"\n{title}")
    prev_err = None
    for label, val in values:
        err = abs(val - exact)
        line = f"{label}: I = {val:.12f}, погрешность = {err:.3e}"
        # if prev_err is not None and err > 0:
        #     line += f", предыдущая/текущая = {prev_err / err:.2f}"
        print(line)
        prev_err = err

def main():
    exact = exact_value()
    t_cheb = chebyshev_nodes()
    t_gauss = legendre_roots()
    w_gauss = gauss_weights(t_gauss)
    print("\nузлы чебышева:")
    print(t_cheb)
    print("узлы гаусса:")
    print(t_gauss)
    # print("веса гаусса:")
    # print(w_gauss)
    if w_gauss.sum() < 2:
        raise ValueError(f'сумма весов гаусса {w_gauss.sum()}, а надо хотя бы 2')
    print(f"сумма весов гаусса = {w_gauss.sum():.12f}")

    ns = [6, 12, 24, 48, 96, 192, 384, 768] #для исследования точности. Просто списочек n кратных 6 (не трожь!!)
    report("трапеции",
           [(f"n = {n}", trapezoid(A, B, n)) for n in ns], exact)
    report("симпсон",
           [(f"n = {n}", simpson(A, B, n)) for n in ns], exact)
    report("ньютон",
           [(f"n = {n}", newton(A, B, n)) for n in ns], exact)

    ms = [1, 2, 4, 8, 16, 32, 64, 128, 256, 512, 1024, 2048]
    report("чебышев",
           [(f"m = {m} (узлов {7 * m})", chebyshev(A, B, m, t_cheb)) for m in ms],
           exact)
    report("гаусс",
           [(f"m = {m} (узлов {7 * m})", gauss(A, B, m, t_gauss, w_gauss)) for m in ms],
           exact)
    results = [
        ("трапеции (n = 42)", trapezoid(A, B, 42)),
        ("симпсон", simpson(A, B, 42)),
        ("ньютон", newton(A, B, 42)), #сравнение при +- на равном числе узлов
        ("чебышев (m = 6)", chebyshev(A, B, 6, t_cheb)),
        ("гаусс", gauss(A, B, 6, t_gauss, w_gauss)),
    ]
    for name, val in sorted(results, key=lambda r: abs(r[1] - exact), reverse=True):
        print(f"{name}: погрешность = {abs(val - exact):.3e}")


if __name__ == "__main__":
    main()