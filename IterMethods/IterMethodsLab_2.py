Во, нашел Фредгольма 
"""
Схема решения:
  1) преобразование Фурье:  G(λ) X(λ) = F(λ);
  2) равномерная сетка по λ:  λ_j = -A + j·A/N,  j = 0..2N;
  3) итерации в каждом узле:  X_{n+1} = X_n - γ_j (G X_n - F),  X_0 = 0,
     γ_j = 1/(2 G(λ_j))  =>  q = |1 - γ_j G(λ_j)| = 1/2  (теорема 4.1);
  4) обратное преобразование Фурье по квадратурной формуле трапеций.

Используется «обычное» преобразование Фурье  h^(λ) = ∫ h(t) e^{-iλt} dt,
для него свёртка переходит ровно в произведение: g^ · x^ = f^.
Тогда обратное преобразование:  x(t) = (1/2π) ∫ X(λ) e^{iλt} dλ.

Модельный пример: точное решение  x*(t) = sqrt(2)·exp(-t²/k).
"""
import argparse
import numpy as np
trapezoid = getattr(np, "trapezoid", None) or np.trapz


#данные задачи
def G_hat(lam, k):
    """Образ Фурье ядра g: ∫ g(t) e^{-iλt} dt = exp(-kλ²/4)."""
    return np.exp(-k * lam**2 / 4)


def F_hat(lam, k):
    """Образ Фурье правой части f: sqrt(2πk)·exp(-kλ²/2)."""
    return np.sqrt(2 * np.pi * k) * np.exp(-k * lam**2 / 2)


def x_exact(t, k):
    """Точное решение модельного примера."""
    return np.sqrt(2.0) * np.exp(-t**2 / k)


#алгоритм
def solve_frequency(k, A, N, eps, nmax):
    """Итерации в частотной области. Возвращает сетку λ, X_n и историю невязок."""
    lam = -A + np.arange(2 * N + 1) * A / N
    G = G_hat(lam, k)
    F = F_hat(lam, k)
    gamma = 1.0 / (2.0 * G)            # q_j = |1 - γ_j G_j| = 1/2
    q = np.max(np.abs(1.0 - gamma * G))

    X = np.zeros_like(F)               # X_0 = 0
    res = np.max(np.abs(G * X - F))
    history = [(0, res)]
    n = 0
    while res > eps and n < nmax:
        X = X - gamma * (G * X - F)
        n += 1
        res = np.max(np.abs(G * X - F))   # норма невязки: max по узлам
        history.append((n, res))
    return lam, X, history, q


def inverse_fourier(t, lam, X, A, N):
    """x(t) ≈ Σ w_j X_j e^{iλ_j t}, веса трапеций с множителем 1/(2π)."""
    h = A / N
    w = np.full(lam.size, h / (2 * np.pi))
    w[0] = w[-1] = h / (4 * np.pi)
    return np.real(np.exp(1j * np.outer(t, lam)) @ (w * X))


def error_norms(x_num, x_ex, t):
    """Максимальная и L2-погрешности на сетке t."""
    err = np.abs(x_num - x_ex)
    return err.max(), np.sqrt(trapezoid(err**2, t))


def theory_estimates(A, N, n, r, M, delta_M):
    """Теоретические составляющие погрешности (формулы из методички)."""
    eps1 = A * (N ** (-r) + 2.0 ** (-n))
    eps2 = (A * N ** (-r) + 2.0 ** (-n)) * delta_M + A * M ** (-r)
    return eps1, eps2


#вывод
def print_history(history, max_rows=16):
    print(f"{'n':>5} {'||G X_n - F||':>16}")
    idx = list(range(len(history)))
    if len(idx) > max_rows:
        step = int(np.ceil(len(idx) / max_rows))
        idx = sorted(set(idx[::step]) | {len(history) - 1})
    for i in idx:
        n, r = history[i]
        print(f"{n:>5} {r:>16.3e}")


def run_main(args):
    k, A, N, eps, nmax = args.k, args.A, args.N, args.eps, args.nmax

    print("=" * 64)
    print("1. ПАРАМЕТРЫ")
    print("=" * 64)
    print(f"вариант k = {k},  A = {A},  N = {N} (узлов {2 * N + 1}, шаг h = {A / N:.4g})")
    print(f"eps = {eps:g},  n_max = {nmax}")

    lam, X, history, q = solve_frequency(k, A, N, eps, nmax)
    n_done = history[-1][0]
    res_final = history[-1][1]

    print("\n" + "=" * 64)
    print("2. СХОДИМОСТЬ ИТЕРАЦИЙ")
    print("=" * 64)
    print(f"q = max|1 - γ G| = {q:.3f}")
    print_history(history)
    status = "достигнута" if res_final <= eps else "НЕ достигнута"
    print(f"Итераций выполнено: {n_done}, точность eps {status} (невязка {res_final:.3e})")

    #восстановленное решение
    T = args.T
    t_tab = np.linspace(-T, T, args.nt)
    x_tab = inverse_fourier(t_tab, lam, X, A, N)
    x_ex_tab = x_exact(t_tab, k)

    print("\n" + "=" * 64)
    print("3. ВОССТАНОВЛЕННОЕ РЕШЕНИЕ x(t)")
    print("=" * 64)
    print(f"{'t':>8} {'x_num(t)':>14} {'x*(t)':>14} {'|x_num - x*|':>14}")
    for t, xn, xe in zip(t_tab, x_tab, x_ex_tab):
        print(f"{t:>8.3f} {xn:>14.8f} {xe:>14.8f} {abs(xn - xe):>14.3e}")

    #сравнение с точным решением на мелкой сетке
    t_fine = np.linspace(-T, T, 2001)
    x_fine = inverse_fourier(t_fine, lam, X, A, N)
    e_max, e_l2 = error_norms(x_fine, x_exact(t_fine, k), t_fine)

    print("\n" + "=" * 64)
    print("4. СРАВНЕНИЕ С ТОЧНЫМ РЕШЕНИЕМ  x*(t) = sqrt(2)·exp(-t²/k)")
    print("=" * 64)
    print(f"отрезок [{-T}, {T}], 2001 точка")
    print(f"max-погрешность : {e_max:.3e}")
    print(f"L2-погрешность  : {e_l2:.3e}")

    #теоретические оценки
    r, M = args.r, args.M if args.M else 2 * N
    delta_M = res_final #принято: δ_M = достигнутая невязка
    eps1, eps2 = theory_estimates(A, N, n_done, r, M, delta_M)

    print("\n" + "=" * 64)
    print("5. ТЕОРЕТИЧЕСКАЯ ОЦЕНКА ПОГРЕШНОСТИ (порядок величины)")
    print("=" * 64)
    print(f"принято: r = {r}, M = {M}, δ_M = {delta_M:.2e} (достигнутая невязка)")
    print(f"ε1 = A(N^-r + 2^-n)                = {eps1:.3e}   (итерации)")
    print(f"ε2 = (A N^-r + 2^-n)δ_M + A M^-r   = {eps2:.3e}   (обратное Фурье)")
    print(f"оценка ||x* - x_n|| ≲ ε1 + ε2       = {eps1 + eps2:.3e}")
    print(f"фактическая max-погрешность         = {e_max:.3e}")
    print("(константы в оценках методички неизвестны, оценка завышена)")


def run_study(args):
    """Влияние N, A и eps на число итераций и точность."""
    k, T = args.k, args.T
    t = np.linspace(-T, T, 2001)

    def one(A, N, eps):
        lam, X, hist, _ = solve_frequency(k, A, N, eps, args.nmax)
        x = inverse_fourier(t, lam, X, A, N)
        return hist[-1][0], error_norms(x, x_exact(t, k), t)

    print("\n" + "=" * 64)
    print("6. ИССЛЕДОВАНИЕ ВЛИЯНИЯ ПАРАМЕТРОВ")
    print("=" * 64)

    print(f"\nВлияние N (A = {args.A}, eps = {args.eps:g}):")
    print(f"{'N':>6} {'h':>9} {'итераций':>9} {'max-погр.':>12} {'L2-погр.':>12}")
    for N in [5, 10, 20, 40, 80, 160]:
        n, (m, l2) = one(args.A, N, args.eps)
        print(f"{N:>6} {args.A / N:>9.4f} {n:>9} {m:>12.3e} {l2:>12.3e}")

    print(f"\nВлияние A (N = {args.N}, eps = {args.eps:g}):")
    print(f"{'A':>6} {'h':>9} {'итераций':>9} {'max-погр.':>12} {'L2-погр.':>12}")
    for A in [2, 4, 6, 8, 10, 12]:
        n, (m, l2) = one(A, args.N, args.eps)
        print(f"{A:>6} {A / args.N:>9.4f} {n:>9} {m:>12.3e} {l2:>12.3e}")

    print(f"\nВлияние eps (A = {args.A}, N = {args.N}):")
    print(f"{'eps':>8} {'итераций':>9} {'max-погр.':>12} {'L2-погр.':>12}")
    for e in [1e-2, 1e-4, 1e-6, 1e-8, 1e-10, 1e-12]:
        n, (m, l2) = one(args.A, args.N, e)
        print(f"{e:>8.0e} {n:>9} {m:>12.3e} {l2:>12.3e}")


def parse_args():
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--k", type=float, default=1.0, help="вариант k (по умолч. 1)")
    p.add_argument("--A", type=float, default=10.0, help="полуширина частотной сетки")
    p.add_argument("--N", type=int, default=100, help="число интервалов (узлов 2N+1)")
    p.add_argument("--eps", type=float, default=1e-10, help="порог невязки")
    p.add_argument("--nmax", type=int, default=200, help="макс. число итераций")
    p.add_argument("--T", type=float, default=4.0, help="t ∈ [-T, T] для вывода")
    p.add_argument("--nt", type=int, default=17, help="число строк в таблице x(t)")
    p.add_argument("--r", type=float, default=2.0, help="параметр гладкости r в оценках")
    p.add_argument("--M", type=int, default=0, help="число узлов M в оценке (0 → 2N)")
    p.add_argument("--study", action="store_true", help="исследование влияния N, A, eps")
    return p.parse_args()


if __name__ == "__main__":
    args = parse_args()
    run_main(args)
    if args.study:
        run_study(args)