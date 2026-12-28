import numpy as np
k = 17 #bruh

#формирование сетки (по сути всё что тут делаем, так это заменяем бескончный промежуток отрезочком -l; l)
L = 5 * np.sqrt(k)
N = 201
t = np.linspace(-L, L, N)
dt = t[1] - t[0]

#замена интеграла суммой для получения матрицы
T, Tau = np.meshgrid(t, t, indexing="ij")
A = np.exp(-(T - Tau) ** 2 / k) / np.sqrt(np.pi) * dt

f = np.exp(-t ** 2 / (2 * k))

#чисто итерации
beta = 1 / np.sqrt(k) #сходимость при 0 < beta < 2 / sqrt(k)
eps = 1e-4 #допустимая невязка
max_iter = 10000

x = np.zeros(N)
for n in range(1, max_iter + 1):
    x = x + beta * (f - A @ x)
    residual = np.max(np.abs(f - A @ x))
    if residual < eps:
        break

x_exact = np.sqrt(2 / k) * np.exp(-t ** 2 / k)

print(f"итераций: {n}")
print(f"невязка: {residual:.2e}")
print(f"максимальная погрешность: {np.max(np.abs(x - x_exact)):.2e}")


print()
print(f"{'t':>8} {'итерации':>14} {'точное':>12} {'погрешность':>12}")
for i in range(0, N, 10):
    err = abs(x[i] - x_exact[i])
    print(f"{t[i]:8.3f} {x[i]:14.6f} {x_exact[i]:12.6f} {err:12.2e}")