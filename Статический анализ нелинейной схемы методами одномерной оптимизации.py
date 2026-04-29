
import math

E = 5.0
R = 3.0
I0 = 1.2e-10
phi_T = 0.025

def target(phi: float) -> float:
    if phi < 0 or phi > E:
        return float('inf')
    current_resistor = (E - phi) / R
    current_diode = I0 * (math.exp(phi / phi_T) - 1.0)
    return abs(current_resistor - current_diode)

def dichotomy_method(a, b, eps):
    print("\n" + "="*80)
    print("МЕТОД ДИХОТОМИИ (деление на 4 части)")
    print("="*80)
    print(f"{'i':>3} | {'a':>10} {'x1':>10} {'x2':>10} {'b':>10} | "
          f"{'Ф(a)':>12} {'Ф(x1)':>12} {'Ф(x2)':>12} {'Ф(b)':>12} | {'#выч':>5}")
    print("-"*110)

    iteration = 1
    while True:
        p1 = a + (b - a) / 4.0
        p2 = a + (b - a) / 2.0
        p3 = a + 3.0 * (b - a) / 4.0

        fa = target(a)
        f1 = target(p1)
        f2 = target(p2)
        f3 = target(p3)
        fb = target(b)

        if iteration == 1:
            n_eval = 5
        else:
            n_eval = 2

        print(f"{iteration:3d} | {a:10.6f} {p1:10.6f} {p3:10.6f} {b:10.6f} | "
              f"{fa:12.6e} {f1:12.6e} {f3:12.6e} {fb:12.6e} | {n_eval:5d}")

        points = [a, p1, p2, p3, b]
        values = [fa, f1, f2, f3, fb]
        idx_min = values.index(min(values))
        x_min = points[idx_min]

        if idx_min == 0:
            new_a, new_b = a, p1
        elif idx_min == 1:
            new_a, new_b = a, p2
        elif idx_min == 2:
            new_a, new_b = p1, p3
        elif idx_min == 3:
            new_a, new_b = p2, b
        else:
            new_a, new_b = p3, b

        if new_b - new_a < eps:
            a, b = new_a, new_b
            break

        a, b = new_a, new_b
        iteration += 1

    phi_star = (a + b) / 2.0
    f_star = target(phi_star)
    print("-"*110)
    print(f"Результат: φ* ≈ {phi_star:.6f} В, Ф(φ*) = {f_star:.6e}")
    print(f"Интервал неопределённости: [{a:.6f}, {b:.6f}], длина = {b-a:.6f}")
    return phi_star, f_star

def golden_section_method(a, b, eps):
    print("\n" + "="*80)
    print("МЕТОД ЗОЛОТОГО СЕЧЕНИЯ")
    print("="*80)
    print(f"{'i':>3} | {'a':>10} {'x1':>10} {'x2':>10} {'b':>10} | "
          f"{'Ф(a)':>12} {'Ф(x1)':>12} {'Ф(x2)':>12} {'Ф(b)':>12} | {'#выч':>5}")
    print("-"*110)

    gold = (math.sqrt(5) - 1) / 2.0
    iteration = 1

    x1 = b - gold * (b - a)
    x2 = a + gold * (b - a)
    f1 = target(x1)
    f2 = target(x2)
    n_eval = 2

    while (b - a) >= eps:
        fa = target(a)
        fb = target(b)
        print(f"{iteration:3d} | {a:10.6f} {x1:10.6f} {x2:10.6f} {b:10.6f} | "
              f"{fa:12.6e} {f1:12.6e} {f2:12.6e} {fb:12.6e} | {n_eval:5d}")

        if f1 < f2:
            b = x2
            x2 = x1
            f2 = f1
            x1 = b - gold * (b - a)
            if (b - a) >= eps:
                f1 = target(x1)
                n_eval = 1
            else:
                n_eval = 0
        else:
            a = x1
            x1 = x2
            f1 = f2
            x2 = a + gold * (b - a)
            if (b - a) >= eps:
                f2 = target(x2)
                n_eval = 1
            else:
                n_eval = 0
        iteration += 1

    fa = target(a)
    fb = target(b)
    print(f"{iteration:3d} | {a:10.6f} {x1:10.6f} {x2:10.6f} {b:10.6f} | "
          f"{fa:12.6e} {f1:12.6e} {f2:12.6e} {fb:12.6e} | {n_eval:5d}")
    print("-"*110)

    phi_star = (a + b) / 2.0
    f_star = target(phi_star)
    print(f"Результат: φ* ≈ {phi_star:.6f} В, Ф(φ*) = {f_star:.6e}")
    print(f"Интервал неопределённости: [{a:.6f}, {b:.6f}], длина = {b-a:.6f}")
    return phi_star, f_star

def step_doubling_method(x0, eps, max_iter=100):
    print("\n" + "="*80)
    print("МЕТОД УДВОЕНИЯ ШАГА")
    print("="*80)
    print(f"{'i':>3} | {'Текущий шаг h':>15} | {'Потенциал p, В':>15} | {'Ф(p)':>15}")
    print("-"*60)

    h = eps
    direction = 1
    x_curr = x0
    f_curr = target(x_curr)

    iteration = 1
    print(f"{0:3d} | {h:15.6e} | {x_curr:15.6f} | {f_curr:15.6e}")

    while True:
        x_next = x_curr + direction * h
        if x_next < 0:
            x_next = 0
        if x_next > E:
            x_next = E

        f_next = target(x_next)
        iteration += 1
        print(f"{iteration-1:3d} | {h:15.6e} | {x_next:15.6f} | {f_next:15.6e}")

        if f_next < f_curr:
            h *= 2.0
            x_curr, f_curr = x_next, f_next
        else:
            direction *= -1
            h /= 2.0
            if abs(h) < eps:
                break

        if iteration > max_iter:
            break

        if abs(x_next - x_curr) < eps:
            break

    print("-"*60)
    print("Метод удвоения шага завершён. Минимум находится в окрестности последней лучшей точки.")
    return x_curr, f_curr

if __name__ == "__main__":
    eps = 0.001
    a0, b0 = 0.0, E

    print("\n" + "="*80)
    print("ЛАБОРАТОРНАЯ РАБОТА №4: СТАТИЧЕСКИЙ АНАЛИЗ НЕЛИНЕЙНОЙ СХЕМЫ")
    print("="*80)

    phi_dich, f_dich = dichotomy_method(a0, b0, eps)

    phi_gold, f_gold = golden_section_method(a0, b0, eps)

    phi_step, f_step = step_doubling_method(x0=0.0, eps=eps)

    print("\n" + "="*80)
    print("СВОДНАЯ ТАБЛИЦА РЕЗУЛЬТАТОВ")
    print("="*80)
    print(f"{'Метод':<20} | {'φ*, В':<12} | {'Ф(φ*)':<12}")
    print("-"*50)
    print(f"{'Дихотомия':<20} | {phi_dich:12.6f} | {f_dich:12.6e}")
    print(f"{'Золотое сечение':<20} | {phi_gold:12.6f} | {f_gold:12.6e}")
    print(f"{'Удвоение шага':<20} | {phi_step:12.6f} | {f_step:12.6e}")