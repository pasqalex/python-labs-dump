def left_rect(x, y):
    return sum(y[i] * (x[i + 1] - x[i]) for i in range(len(x) - 1))


def right_rect(x, y):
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


def mid_rect(x, y):
    n = len(x) - 1
    if n < 2:
        raise ValueError("нужно хотя б 3 узла для квадратичной интерполяции")
    total = 0.0
    for i in range(n):
        lo = min(max(i - 1, 0), n - 2)
        xs = x[lo:lo + 3]
        ys = y[lo:lo + 3]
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
    print(f"левые прямоугольники:    {left_rect(x, y):.6f}")
    print(f"правые прямоугольники:   {right_rect(x, y):.6f}")
    print(f"средние прямоугольники:  {mid_rect(x, y):.6f}")
    print(f"трапеции:                {trapezoid(x, y):.6f}")


x1 = [1, 1.5, 2, 2.5, 3]
y1 = [0.99, 2.31, 4.1, 6.01, 8.97]
report("Равноотстоящие узлы (h = 0.5)", x1, y1)

x2 = [1, 1.7, 2, 2.3, 2.7, 3]
y2 = [0.99, 2.91, 4.1, 5.72, 6.83, 8.97]
report("Неравноотстоящие узлы", x2, y2)