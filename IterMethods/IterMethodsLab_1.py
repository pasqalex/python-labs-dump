import numpy as np
import matplotlib.pyplot as plt

T = 1.0
N = 200
gamma = 1.0
alpha = 0.0
eps = 1e-6
max_iter = 50000

h = lambda s: np.exp(s)
f = lambda t: t
x_exact = lambda t: 1 - t

# Другие варианты задач. Не то чтобы нужны, просто их тут было легко реализовать, вот и сделад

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

dt = T / N
tau = (np.arange(N) + 0.5) * dt
t = (np.arange(N) + 1.0) * dt
F = f(t)

I, J = np.indices((N, N))
A = np.where(J <= I, h(t[I] - tau[J]), 0.0) * dt # Матрица свёртки

x = np.zeros(N) # Начальное приближение
step = (1 - alpha) * gamma
history = []

for n in range(1, max_iter + 1):
    r = A @ x - F                   # невязка
    res = np.sqrt(dt) * np.linalg.norm(r)
    history.append(res)
    if res < eps:
        break
    x = x - step * r

print(f"Итераций: {n}, невязка: {res:.3e}")
if x_exact is not None:
    err = np.max(np.abs(x - x_exact(tau)))
    print(f"Максимальная погрешность: {err:.3e}")