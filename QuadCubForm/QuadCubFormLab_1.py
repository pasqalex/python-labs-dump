from fractions import Fraction as F
import math

a, b = F(1), F(3)
nodes = [F(1), F(3, 2), F(2), F(5, 2), F(3)]
n = len(nodes) - 1

def f(x):
    return x * math.exp(2 * x)

def solve(A, y): #гаусс (ну вообще гаусс жордан)
    m = len(y)
    M = [row[:] + [y[i]] for i, row in enumerate(A)] #строим расширенную матрицу
    for c in range(m):
        p = next(r for r in range(c, m) if M[r][c] != 0) #опред ведущую строку
        M[c], M[p] = M[p], M[c] #перестановки
        M[c] = [v / M[c][c] for v in M[c]] #нормировка
        for r in range(m):
            if r != c:
                k = M[r][c]
                M[r] = [vr - k * vc for vr, vc in zip(M[r], M[c])] #нулим  поле
    return [M[i][m] for i in range(m)]

#раз
V = [[x ** k for x in nodes] for k in range(n + 1)] #матрица сист
rigth = [(b ** (k + 1) - a ** (k + 1)) / (k + 1) for k in range(n + 1)]
A1 = solve(V, rigth)

#два
def multi(p, q):
    r = [F(0)] * (len(p) + len(q) - 1)
    for i, u in enumerate(p):
        for j, v in enumerate(q):
            r[i + j] += u * v
    return r

def integ(p):
    return sum(c * (b ** (k + 1) - a  ** (k + 1)) / (k + 1) for k, c in enumerate(p))

A2 = []
for i, xi in enumerate(nodes):
    p = [F(1)]
    denom = F(1)
    for j, xj in enumerate(nodes):
        if j != i:
            p = multi(p, [-xj, F(1)]) #усножим на на x - xj
            denom *= xi - xj #знаменатель
    A2.append(integ(p) / denom)

exact = 1.25 * math.exp(6) - 0.25 * math.exp(2)

approx = sum(float(A) * f(float(x)) for A, x in zip(A1, nodes))
print(f"приближенное: {approx:.10f}")
print(f"точное: {exact:.10f}")
print(f"погрешность: {abs(approx - exact):.6e}")