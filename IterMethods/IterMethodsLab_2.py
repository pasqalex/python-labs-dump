import numpy as np

k = 17 #bruh

#пространственственная сетка
L = 5 * np.sqrt(k)
Nt = 201
t = np.linspace(-L, L, Nt)

#сетка частот lambda k
A_freq = 20.0 / np.sqrt(k)
Nf = 200
lam = -A_freq + np.arange(2 * Nf + 1) * A_freq / Nf
step = lam[1] - lam[0]

#сами образвы собсна
G = np.sqrt(k) * np.exp(-k * lam**2 / 4.0)
F = np.sqrt(2 * np.pi * k) * np.exp(-k * lam ** 2 / 2.0)
#выбор гаммы (просто подбираем её так чтобы выполнялось то чудо для коэф сжатия)
sig = G > 1e-8
gamma = np.where(sig, 0.5 / G, 0.0)
q = np.where(sig, np.abs(1 - gamma * G), 1.0)
#итерации по образам
X = np.zeros_like(lam, dtype=complex)
eps = 1e-8
max_iter = 10000

for n in range(1, max_iter + 1):
    X_new = X - gamma * (G * X - F)
    res = np.max(np.abs(G * X_new - F)[sig])
    if res < eps:
        X = X_new
        break
    X = X_new

print("X(0) =", X[len(lam)//2].real)
print("F(0)/G(0) =", (F[len(lam)//2] / G[len(lam)//2]).real)

#обратное фурье
X_t = np.zeros_like(t)
for i, ti in enumerate(t):
    X_t[i] = np.real(np.sum(X * np.exp(1j * lam * ti)) * step / (2 * np.pi))

x_exact = np.sqrt(2 / k) * np.exp(-t ** 2 / k)

print(f"число итераций: {n}")
print(f"невязка в образах (значимые λ): {res:.2e}")
print(f"max abs(qk): {np.max(q[sig]):.3f}")
print(f"максимальная погрешность: {np.max(np.abs(X_t - x_exact)):.2e}")
print()
print(f"{'t':>8} {'моё':>16} {'точное':>12} {'погрешность':>12}")
for i in range(0, Nt, 10):
    err = abs(X_t[i] - x_exact[i])
    print(f"{t[i]:8.3f} {X_t[i]:16.6f} {x_exact[i]:12.6f} {err:12.2e}")