import argparse
import numpy as np

EPS1 = 1e-7 #точность по невязке
EPS2 = 1e-10 #точность по шагу
MAX_ITER = 100

def F(v):
    x, y = v
    return np.array([
        np.tan(x * y + 0.2) - x**2,
        3 * x**2 + y**2 - 1,
    ])


def J(v):
    """Матрица Якоби"""
    x, y = v
    c = 1.0 / np.cos(x * y + 0.2) ** 2
    return np.array([
        [y * c - 2 * x, x * c],
        [6 * x,         2 * y],
    ])


#методы
def newton(x0, criterion, eps, kantorovich=False, max_iter=MAX_ITER):
    """
    Метод Ньютона.
      criterion: 'residual' (||F|| < eps) или 'step' (||Δx|| < eps)
      kantorovich: True — якобиан считается один раз в x0
    Возвращает (x, число итераций, сошёлся ли, история).
    """
    x = np.array(x0, dtype=float)
    J0 = J(x) if kantorovich else None
    history = []
    for p in range(1, max_iter + 1):
        Fx = F(x)
        Jx = J0 if kantorovich else J(x)
        try:
            dx = np.linalg.solve(Jx, -Fx)
        except np.linalg.LinAlgError:
            return x, p - 1, False, history
        x = x + dx
        if not np.all(np.isfinite(x)):
            return x, p, False, history
        res = np.max(np.abs(F(x)))
        step = np.max(np.abs(dx))
        history.append((p, x.copy(), res, step))
        value = res if criterion == "residual" else step
        if value < eps:
            return x, p, True, history
    return x, max_iter, False, history


#поиск всех корней
def find_roots():
    """Грубый поиск корней: перебор начальных точек на эллипсе 3x^2+y^2=1."""
    roots = []
    for phi in np.linspace(0, 2 * np.pi, 73)[:-1]:
        x0 = (np.cos(phi) / np.sqrt(3), np.sin(phi))
        x, it, ok, _ = newton(x0, "step", EPS2)
        if ok and np.max(np.abs(F(x))) < 1e-9:
            if not any(np.allclose(x, r, atol=1e-6) for r in roots):
                roots.append(x)
    return sorted(roots, key=lambda r: (r[0], r[1]))

def show_history(history):
    print(f"    {'p':>3} {'x':>16} {'y':>16} {'||F||':>11} {'||dx||':>11}")
    for p, x, res, step in history:
        print(f"    {p:>3} {x[0]:>16.10f} {x[1]:>16.10f} {res:>11.2e} {step:>11.2e}")


def solve_and_print(x0, show_hist=False):
    print(f"Начальное приближение x0 = ({x0[0]}, {x0[1]})\n")
    print(f"{'Метод':<26}{'Критерий':<22}{'Итераций':>9}  {'x':>15} {'y':>15} {'||F||':>10}")
    for name, kant in (("Ньютон", False), ("Канторович", True)):
        for crit, eps, label in (("residual", EPS1, "невязка < 1e-7"),
                                 ("step", EPS2, "шаг < 1e-10")):
            x, it, ok, _ = newton(x0, crit, eps, kantorovich=kant)
            mark = "" if ok else " (не сошёлся)"
            print(f"{name:<26}{label:<22}{it:>9}  {x[0]:>15.10f} {x[1]:>15.10f} "
                  f"{np.max(np.abs(F(x))):>10.2e}{mark}")
    if show_hist:
        for name, kant in (("Ньютон", False), ("Канторович", True)):
            _, _, _, hist = newton(x0, "step", EPS2, kantorovich=kant)
            print(f"\nХод итераций, {name} (критерий по шагу):")
            show_history(hist)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--x0", type=float, nargs=2, default=[0.6, 0.2],
                        help="начальное приближение (по умолч. 0.6 0.2)")
    parser.add_argument("--history", action="store_true",
                        help="показать ход итераций")
    args = parser.parse_args()

    print("Система:  tan(xy + 0.2) = x^2,   3x^2 + y^2 = 1\n")
    roots = find_roots()
    print(f"Найдено корней: {len(roots)}")
    for i, r in enumerate(roots, 1):
        print(f"  корень {i}: x = {r[0]:.10f}, y = {r[1]:.10f}")
    print()
    solve_and_print(tuple(args.x0), args.history)