import sys
import math

def left(x, y):
    return sum(y[i] * (x[i + 1] - x[i]) for i in range(len(x) - 1))

def right(x, y):
    return sum(y[i + 1] * (x[i + 1] - x[i]) for i in range(len(x) - 1))

def lagrange(xs, ys, t):
    s = 0.0
    for i, xi in enumerate(xs):
        p = ys[i]
        for j, xj in enumerate(xs):
            if j != i:
                p *= (t - xj) / (xi - xj)
        s += p
    return s

def rect(x, y):
    n = len(x) - 1 #сборка конфига предела для циклов
    if n < 2:
        raise ValueError("нужно хотя б 3 узла для квадратичной интерполяции")
    total = 0.0
    for i in range(n):
        lo = min(max(i - 1, 0), n - 2) #окно на три узла
        xs = x[lo:lo + 3] #список значений для абсцисс (то есть по сути срез дефолтный)
        ys = y[lo:lo + 3] #список значний для ординат
        m = (x[i] + x[i + 1]) / 2
        ym = lagrange(xs, ys, m)
        total += ym * (x[i + 1] - x[i])
    return total

def trapezoid(x, y):
    return sum((y[i] + y[i + 1]) / 2 * (x[i + 1] - x[i]) for i in range(len(x) - 1))

def report(title, x, y):
    print(title)
    print("  x =", x)
    print("  y =", y)
    print(f"левые прямоугольники: {left(x, y):.6f}")
    print(f"правые прямоугольники: {right(x, y):.6f}")
    print(f"средние прямоугольники: {rect(x, y):.6f}")
    print(f"трапеции: {trapezoid(x, y):.6f}")


x1 = [1, 1.5, 2, 2.5, 3]
y1 = [0.99, 2.31, 4.1, 6.01, 8.97]
report("равноотстоящие узлы", x1, y1)

x2 = [1, 1.7, 2, 2.3, 2.7, 3]
y2 = [0.99, 2.91, 4.1, 5.72, 6.83, 8.97]
report("неравноотстоящие узлы", x2, y2)