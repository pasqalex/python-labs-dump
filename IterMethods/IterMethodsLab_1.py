import math

EPS = 1e-6 #точность по длине
MAX_ITER = 10000 #ограничение для числа итераций

#дефолтный инпут
def input_positive(prompt): 
    while True:
        try:
            value = float(input(prompt).replace(",", "."))
            if value > 0 and math.isfinite(value):
                return value
        except ValueError:
            pass
        print("Введите положительное число: ")

def resistance(l, b, h):
    return 25 / (math.pi * l) * math.log(2 * l ** 2 / (b * h))

def phi(l, b, h, R):
    return 25 / (math.pi * R) * math.log(2 * l ** 2 / (b * h))

def solve(b, h, R):
    #точка максимума функции R(l)
    l = math.e * math.sqrt(b * h / 2)
    R_max = resistance(l, b, h)

    if R > R_max * (1 + 1e-12):
        print(f"наибольшее возможное R = {R_max:.4f}. Решения нет")
        return None
    if math.isclose(R, R_max, rel_tol=1e-9):
        return l, 0

    print("\n k l, м")
    for k in range(1, MAX_ITER + 1):
        l_new = phi(l, b, h, R)
        print(f"{k:3d}  {l_new:12.6f}")

        q = 50 / (math.pi * R * l_new)  # q = abs(phi'(l)) для сходимости q < 1
        if q < 1 and abs(l_new - l) <= EPS * (1 - q) / q:
            return l_new, k
        l = l_new

    print("метод не сошёлся за отведённое число итераций")
    return None


def main():
    h = input_positive("h: ")
    b = input_positive("b: ")
    R = input_positive("R: ")

    result = solve(b, h, R)
    if result is None:
        return

    l, k = result
    print(f"\nДлина заземлителя l = {l:.4f} метров, уложились в итераций: {k}")
    print(f"дебаг: R(l) = {resistance(l, b, h):.6f} Ом")
if __name__ == "__main__":
    main()