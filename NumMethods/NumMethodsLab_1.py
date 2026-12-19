import sys
import numpy as np

EPS_ZERO = 1e-14


def gauss_solve(A, F):
    n = len(F)
    M = np.hstack([np.array(A, dtype=float), np.array(F, dtype=float).reshape(n, 1)])
    det = 1.0

    for k in range(n):
        p = k + int(np.argmax(np.abs(M[k:, k])))
        if abs(M[p, k]) < EPS_ZERO:
            return None, 0.0
        if p != k:
            M[[k, p]] = M[[p, k]]
            det = -det
        det *= M[k, k]
        M[k, k:] /= M[k, k]
        for i in range(k + 1, n):
            M[i, k:] -= M[i, k] * M[k, k:]

    x = np.zeros(n)
    for i in range(n - 1, -1, -1):
        x[i] = M[i, n] - M[i, i + 1:n] @ x[i + 1:]
    return x, det


def gauss_jordan_solve(A, F):
    n = len(F)
    M = np.hstack([np.array(A, dtype=float), np.array(F, dtype=float).reshape(n, 1)])
    det = 1.0

    for k in range(n):
        p = k + int(np.argmax(np.abs(M[k:, k])))
        if abs(M[p, k]) < EPS_ZERO:
            return None, 0.0
        if p != k:
            M[[k, p]] = M[[p, k]]
            det = -det
        det *= M[k, k]
        M[k, k:] /= M[k, k]
        for i in range(n):
            if i != k:
                M[i, k:] -= M[i, k] * M[k, k:]

    return M[:, n].copy(), det


def normalized_det(A, det):
    return det / np.prod(np.linalg.norm(A, axis=1))

def model():
    A_model = np.array([
        [4.0, 1.0, 1.0, 2.0],
        [1.0, 5.0, 1.0, 3.0],
        [5.0, 1.0, 6.0, 1.0],
        [2.0, 3.0, 1.0, 7.0],
    ], dtype=float)
    x_exact_model = np.array([1.0, 2.0, 3.0, 4.0])
    F_model = A_model @ x_exact_model

    print("x_exact =", x_exact_model)
    print("F =", F_model)

    x_gauss, det = gauss_solve(A_model, F_model)
    if x_gauss is None:
        print("матрица вырождена.")
        return

    print(f"det A = {det:.6e}")
    print(f"нормированный определитель = {normalized_det(A_model, det):.6e}")
    print("решение гауссом:", x_gauss)
    print(f"ошибка = {np.linalg.norm(x_gauss - x_exact_model):.6e}")
    print(f"невязка = {np.linalg.norm(F_model - A_model @ x_gauss):.6e}")
    
    x_np_model = np.linalg.solve(A_model, F_model)
    print(f"||x_gauss - x_NumPy|| = {np.linalg.norm(x_gauss - x_np_model):.6e}")
    print(f"||det_gauss - det_NumPy|| = {abs(det - np.linalg.det(A_model)):.6e}")


def run_method(name, solver, A, A_pert, F, x_exact, x_np, x_np_pert):
    print(f"\n{name}")
    x, det = solver(A, F)
    if x is None:
        print("матрица вырождена.")
        return

    print(f"det A = {det:.6e}")
    print(f"нормированный определитель = {normalized_det(A, det):.6e}")
    print("решение:", x)
    print(f"ошибка = {np.linalg.norm(x - x_exact):.6e}")

    x_p, det_p = solver(A_pert, F)
    if x_p is not None:
        print("решение для возмущённой матрицы:", x_p)
        print(f"нормированный определитель возмущённой = "
              f"{normalized_det(A_pert, det_p):.6e}")

    print(f"разность с NumPy = {np.linalg.norm(x - x_np):.6e}")
    if x_p is not None:
        print(f"разность с NumPy для возмущённой = "
              f"{np.linalg.norm(x_p - x_np_pert):.6e}")

    print(f"невязка = {np.linalg.norm(F - A @ x):.6e}")


def main():
    eps = float(sys.argv[1]) if len(sys.argv) > 1 else 1e-3

    A = np.array([
        [15.21, 1.46, 17.34, -2.34],
        [0.08, 1.49, 13.28, -0.97],
        [11.16, 21.73, 3.51, 6.28],
        [7.48, 3.96, 11.21, 9.99],
    ], dtype=float)
    F = np.array([1.28, 7.48, -1.13, 21.64], dtype=float)
    n = len(F)

    rng = np.random.default_rng(1)
    E = rng.uniform(-1, 1, (n, n))
    E = (E + E.T) / 2
    A_pert = A * (1 + eps * E)

    x_np = np.linalg.solve(A, F)
    x_np_pert = np.linalg.solve(A_pert, F)
    x_exact = x_np

    model()

    print(f"число обусловленности = {np.linalg.cond(A):.6e}")
    print("решение NumPy:", x_np)
    print(f"невязка NumPy F - Ax_np = {np.linalg.norm(F - A @ x_np):.6e}")

    run_method("метод гаусса", gauss_solve, A, A_pert, F, x_exact, x_np, x_np_pert)
    run_method("метод гаусса–жордана", gauss_jordan_solve, A, A_pert, F, x_exact, x_np, x_np_pert)


if __name__ == "__main__":
    main()