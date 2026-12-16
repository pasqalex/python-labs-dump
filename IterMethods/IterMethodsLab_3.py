import numpy as np


T = 1.0
gamma = 10.0 #можно разогнать до 60, дальше упадём в кап
alpha = 0.0
eps = 1e-11
max_iter = 200000
N_list = [25, 50, 100, 200, 400]

h = lambda s: np.exp(s)
f = lambda t: t
x_exact = lambda t: 1 - t


#Другие варианты задач. Не то чтобы нужны, просто их тут было легко реализовать, вот и сделад

# 2: h = lambda s: np.exp(2*s);
# f = lambda t: np.sin(t)

# 3: h = lambda s: np.exp(s);
# f = lambda t: t**2

# 4: h = lambda s: np.cos(s);
# f = lambda t: t*np.sin(t)

# 5: h = lambda s: np.cos(s);
# f = lambda t: t + t**3

# 6: h = lambda s: np.cosh(s);
# f = lambda t: t

# 7: h = lambda s: np.sinh(s);
# f = lambda t: t**3*np.exp(-t)

def solve(N, gamma, alpha):
    dt = T / N #шаг сетки
    tau = (np.arange(N) + 0.5) * dt
    t = (np.arange(N) + 1.0) * dt
    F = f(t)
    I, J = np.indices((N, N)) #костыльные индексы
    A = np.where(J <= I, h(t[I] - tau[J]), 0.0) * dt #нижнетреугольная матрица (потом пригодится)

    x = np.zeros(N)
    step = (1 - alpha) * gamma #коэф релаксации. в дефолте совпадает с альфой
    n, res = 0, np.inf
    for n in range(1, max_iter + 1):
        r = A @ x - F #невязка
        res = np.sqrt(dt) * np.linalg.norm(r)
        if res < eps or not np.isfinite(res): #если энорма невязки станет меньше вышеобозначенного значения, выходим с цикла
            break
        x = x - step * r

    e = x - x_exact(tau)
    return n, res, np.max(np.abs(e)), np.sqrt(dt) * np.linalg.norm(e) #возвращаем вычисленную ошибку относительно точного решения

print(f"{'N':>5} {'итераций':>9} {'невязка':>11} {'max|x-x*|':>11} {'L2-ошибка':>11}")
prev = None
for N in N_list:
    n, res, err_max, err_l2 = solve(N, gamma, alpha)
    order = "" if prev is None else f"{np.log2(prev / err_max):.2f}"
    print(f"{N:5d} {n:9d} {res:11.2e} {err_max:11.2e} {err_l2:11.2e} {order:>8}")
    prev = err_max  