"""
Приближение f(x) = sign(x) * sqrt(|x|) на [-1, 1] кубическими сплайнами.
Сравнение равномерной и адаптивной (сгущённой около нуля) сеток.

Зависимости: numpy, scipy
    pip install numpy scipy
"""
import numpy as np
from scipy.interpolate import CubicSpline

# np.trapz переименован в np.trapezoid в numpy 2.0
trapezoid = getattr(np, "trapezoid", None) or np.trapz

A, B = -1.0, 1.0
N_LIST = [10, 20, 40, 80, 160, 320, 640, 1280]
N_CONTROL = 2000   # больше контрольных точек, чтобы точнее поймать особенность


def f(x):
    return np.sign(x) * np.sqrt(np.abs(x))


def build_spline_uniform(n, bc_type="not-a-knot"):
    """Равномерная сетка."""
    nodes = np.linspace(A, B, n)
    return CubicSpline(nodes, f(nodes), bc_type=bc_type)


def build_spline_adaptive(n, bc_type="not-a-knot"):
    """Адаптивная сетка: x = sign(t) * t^2, t равномерно на [-1, 1]."""
    t = np.linspace(A, B, n)
    nodes = np.sign(t) * t**2
    return CubicSpline(nodes, f(nodes), bc_type=bc_type)


def errors(spline, x_ctrl):
    err = np.abs(f(x_ctrl) - spline(x_ctrl))
    max_err = err.max()
    l2_err = np.sqrt(trapezoid(err**2, x_ctrl))
    return max_err, l2_err


def convergence_orders(h, e):
    p = [np.nan]
    for k in range(1, len(e)):
        p.append(np.log(e[k - 1] / e[k]) / np.log(h[k - 1] / h[k]))
    return p


def study(grid_type="uniform", bc_type="not-a-knot", ns=N_LIST, verbose=True):
    x_ctrl = np.linspace(A, B, N_CONTROL)
    h_list, max_list, l2_list = [], [], []
    h_min_list, h_max_list = [], []

    for n in ns:
        if grid_type == "uniform":
            nodes = np.linspace(A, B, n)
            s = CubicSpline(nodes, f(nodes), bc_type=bc_type)
        elif grid_type == "adaptive":
            t = np.linspace(A, B, n)
            nodes = np.sign(t) * t**2
            s = CubicSpline(nodes, f(nodes), bc_type=bc_type)
        else:
            raise ValueError("grid_type must be 'uniform' or 'adaptive'")

        dh = np.diff(nodes)
        h_min, h_max = dh.min(), dh.max()
        h_eff = (B - A) / (n - 1)  # эффективный шаг (для порядка сходимости)

        m, l2 = errors(s, x_ctrl)
        h_list.append(h_eff)
        h_min_list.append(h_min)
        h_max_list.append(h_max)
        max_list.append(m)
        l2_list.append(l2)

    p_max = convergence_orders(h_list, max_list)
    p_l2 = convergence_orders(h_list, l2_list)

    if verbose:
        print(f"\nСетка: {grid_type}")
        print(f"{'N':>5} {'h_min':>10} {'h_max':>10} {'max|f-S|':>12} "
              f"{'p_max':>7} {'L2':>12} {'p_L2':>7}")
        for i, n in enumerate(ns):
            print(f"{n:>5} {h_min_list[i]:>10.5f} {h_max_list[i]:>10.5f} "
                  f"{max_list[i]:>12.3e} {p_max[i]:>7.3f} "
                  f"{l2_list[i]:>12.3e} {p_l2[i]:>7.3f}")

    return h_list, max_list, l2_list


def print_profile(n, grid_type="adaptive", bc_type="not-a-knot", n_points=20):
    """
    Выводит профиль ошибки в контрольных точках на [A, B].
    """
    if grid_type == "uniform":
        nodes = np.linspace(A, B, n)
    elif grid_type == "adaptive":
        t = np.linspace(A, B, n)
        nodes = np.sign(t) * t**2
    else:
        raise ValueError("grid_type must be 'uniform' or 'adaptive'")

    s = CubicSpline(nodes, f(nodes), bc_type=bc_type)
    x_ctrl = np.linspace(A, B, n_points)
    y_true = f(x_ctrl)
    y_approx = s(x_ctrl)
    err = np.abs(y_true - y_approx)

    print(f"\nПрофиль для N={n}, сетка={grid_type}")
    print(f"{'x':>10} {'f(x)':>12} {'S(x)':>12} {'|f-S|':>12}")
    for xi, fi, si, ei in zip(x_ctrl, y_true, y_approx, err):
        print(f"{xi:>10.5f} {fi:>12.6f} {si:>12.6f} {ei:>12.3e}")

if __name__ == "__main__":
    # Сводка по сеткам (как у тебя)
    study("uniform", "not-a-knot")
    study("adaptive", "not-a-knot")

    # Детальный профиль в точках для сравнения
    print_profile(160, "uniform", "not-a-knot")
    print_profile(160, "adaptive", "not-a-knot")