import numpy as np
from scipy.interpolate import CubicSpline

trapezoid = getattr(np, "trapezoid", None) or np.trapz

A, B = -1.0, 1.0
N_LIST = [10, 20, 40, 80, 160, 320, 640, 1280]
N_CONTROL = 2000 #желательно увеличить


def f(x):
    return np.sign(x) * np.sqrt(np.abs(x))


def print_profile(n, grid_type="adaptive", bc_type="not-a-knot", n_points=20):
    if grid_type == "uniform":
        nodes = np.linspace(A, B, n)
    elif grid_type == "adaptive":
        t = np.linspace(A, B, n)
        nodes = np.sign(t) * t**2
    else:
        raise ValueError("grid_type must be 'uni' or 'adapt'")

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
    print_profile(160, "uniform", "not-a-knot")
    print_profile(160, "adaptive", "not-a-knot") #детали