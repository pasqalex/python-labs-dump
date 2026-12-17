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
    x, y = v
    c = 1.0 / np.cos(x * y + 0.2) ** 2
    return np.array([
        [y * c - 2 * x, x * c],
        [6 * x, 2 * y],
    ])


def newton(x0, criterion, eps, kantorovich=False, max_iter=MAX_ITER):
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


def find_roots():
    roots = []
    for phi in np.linspace(0, 2 * np.pi, 73)[:-1]:
        x0 = (np.cos(phi) / np.sqrt(3), np.sin(phi))
        x, it, ok, _ = newton(x0, "step", EPS2)
        if ok and np.max(np.abs(F(x))) < 1e-9:
            if not any(np.allclose(x, r, atol=1e-6) for r in roots):
                roots.append(x)
    return sorted(roots, key=lambda r: (r[0], r[1]))


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--x0", type=float, nargs=2, default=[0.6, 0.2])
    parser.add_argument("--history", action="store_true")
    args = parser.parse_args()

    print("Система: tan(xy + 0.2) = x^2,  3x^2 + y^2 = 1\n")

    roots = find_roots()
    print(f"Найдено корней: {len(roots)}")
    for i, r in enumerate(roots, 1):
        print(f"  {i}: x = {r[0]:.10f}, y = {r[1]:.10f}")

    x0 = tuple(args.x0)
    print(f"\nНачальное приближение: ({x0[0]}, {x0[1]})")

    for name, kant in (("Ньютон", False), ("Канторович", True)):
        for crit, eps in (("residual", EPS1), ("step", EPS2)):
            x, it, ok, _ = newton(x0, crit, eps, kantorovich=kant)
            status = "OK" if ok else "FAIL"
            print(f"{name:12} {crit:8} it={it:3} {status} x={x[0]:.10f}, y={x[1]:.10f}")

    if args.history:
        for name, kant in (("Ньютон", False), ("Канторович", True)):
            _, _, _, hist = newton(x0, "step", EPS2, kantorovich=kant)
            print(f"\nИстория итераций ({name}):")
            print("p x y norm(F) norm(dx)")
            for p, x, res, step in hist:
                print(f"  {p:2}  {x[0]:12.8f}  {x[1]:12.8f}  {res:10.2e}  {step:10.2e}")


if __name__ == "__main__":
    main()