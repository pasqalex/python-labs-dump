import sys
import numpy as np

EPS_ZERO = 1e-14


def gauss_solve(A, F):
    n = len(F)
    M = np.hstack([np.array(A, dtype=float), np.array(F, dtype=float).reshape(n, 1)]) #расширенная матрица
    det = 1.0

    for k in range(n):
        p = k + int(np.argmax(np.abs(M[k:, k]))) #берем макс эл по столбцу (я не придумал, как иначе проверить деление на нуль)
        if abs(M[p, k]) < EPS_ZERO:
            return None, 0.0
        if p != k:
            M[[k, p]] = M[[p, k]] #если главный эл не на диагонали - меняем строки местами
            det = -det
        det *= M[k, k]
        M[k, k:] /= M[k, k]
        for i in range(k + 1, n): #прямой ход 
            M[i, k:] -= M[i, k] * M[k, k:]

    x = np.zeros(n)
    for i in range(n - 1, -1, -1): 
        x[i] = M[i, n] - M[i, i + 1:n] @ x[i + 1:] #обратная подстановка
    return x, det #возвращает решение и определитель. Если вырожденная бахнет None и зеро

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
                M[i, k:] -= M[i, k] * M[k, k:] #исключаем неизвестную, кроме j

    return M[:, n].copy(), det #возвращаем диагольную


def sqrt_solve(A, F): #метод квадртаных корней. СДохнет, если примет не симметричную положительно опрд матрицу. Не удивляйся, если закинешь случайные значения
    A = np.array(A, dtype=float)
    F = np.array(F, dtype=float)
    n = len(F)
    S = np.zeros((n, n))

    for i in range(n):
        s = A[i, i] - np.sum(S[:i, i] ** 2)
        if s < EPS_ZERO:
            return None, 0.0
        S[i, i] = np.sqrt(s)
        for j in range(i + 1, n):
            S[i, j] = (A[i, j] - S[:i, i] @ S[:i, j]) / S[i, i]

    K = np.zeros(n)
    for i in range(n):
        K[i] = (F[i] - S[:i, i] @ K[:i]) / S[i, i] #gрямая подстановка S^T K = F

    x = np.zeros(n)
    for i in range(n - 1, -1, -1):
        x[i] = (K[i] - S[i, i + 1:] @ x[i + 1:]) / S[i, i] #обратная подсткновка sx = k

    det = np.prod(np.diag(S)) ** 2
    return x, det #вернем нормированный определеитель


def normalized_det(A, det):
    return det / np.prod(np.linalg.norm(A, axis=1))


def run_method(name, solver, A, A_pert, F, x_exact, x_np, x_np_pert):
    print(f"\n{name}")

    x, det = solver(A, F) #определитель
    if x is None:
        print("Матрица вырождена, решение не найдено.")
        return
    print(f"Определитель det A = {det:.6e}")
    print(f"Нормированный определитель = {normalized_det(A, det):.6e}")
    print("Решение:")
    print(x)
    print(f"Норма невязки F - AX = {np.linalg.norm(F - A @ x):.6e}")
    print(f"Норма ошибки X - X_точн = {np.linalg.norm(x - x_exact):.6e}")

    x_p, det_p = solver(A_pert, F) #решение для матрицы с погрешностью
    if x_p is None:
        print("возмущённая матрица вырождена.")
    else:
        print("решение для изменённой матрицы:")
        print(x_p)
        print(f"нормированный определитель изменённой матрицы = "
              f"{normalized_det(A_pert, det_p):.6e}")
        print(f"норма невязки для изменённой матрицы = "
              f"{np.linalg.norm(F - A_pert @ x_p):.6e}")
        print(f"относительное изменение решения = "
              f"{np.linalg.norm(x_p - x) / np.linalg.norm(x):.6e}")

    print(f"норма разности с NumPy X - X_NumPy = {np.linalg.norm(x - x_np):.6e}")
    if x_p is not None:
        print(f"для изменённой матрицы X - X_NumPy = "
              f"{np.linalg.norm(x_p - x_np_pert):.6e}")


def main():
    n = int(sys.argv[1]) if len(sys.argv) > 1 else 5
    eps = float(sys.argv[2]) if len(sys.argv) > 2 else 1e-3

    rng = np.random.default_rng(1)

    B = rng.uniform(-5, 5, (n, n))
    A = B.T @ B + np.eye(n)
    x_exact = np.arange(1, n + 1, dtype=float)
    F = A @ x_exact

    E = rng.uniform(-1, 1, (n, n)) #погрешности через дефолтный рандом
    E = (E + E.T) / 2
    A_pert = A * (1 + eps * E)

    x_np = np.linalg.solve(A, F)
    x_np_pert = np.linalg.solve(A_pert, F)

    print(f"Порядок системы n = {n}")
    print(f"Число обусловленности (NumPy) = {np.linalg.cond(A):.6e}")
    print(f"Погрешность в матрице: относительная, до {eps}")
    print("Решение NumPy (numpy.linalg.solve):")
    print(x_np)
    print(f"Норма невязки NumPy = {np.linalg.norm(F - A @ x_np):.6e}")

    run_method("Метод Гаусса", gauss_solve, A, A_pert, F, x_exact, x_np, x_np_pert)
    run_method("Метод Гаусса-Жордана", gauss_jordan_solve, A, A_pert, F, x_exact, x_np, x_np_pert)
    run_method("Метод квадратных корней", sqrt_solve, A, A_pert, F, x_exact, x_np, x_np_pert)


if __name__ == "__main__":
    main()