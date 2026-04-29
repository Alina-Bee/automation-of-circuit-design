
import math

E_NOM = 5.0
R = 10.0
I0 = 100e-12
PHI_T = 0.025
EPS = 0.001
C = 0.2

E_STEPS = [1.0, 2.0, 3.0, 4.0, 5.0]

MAX_ITER = 1000

def f(phi, E):
    """Значение функции невязки при заданном phi и напряжении питания E."""
    return (E - phi) / R - I0 * (math.exp(phi / PHI_T) - 1.0)

def fprime(phi, E):
    """Производная функции невязки по phi (E считается константой)."""
    return -1.0 / R - (I0 / PHI_T) * math.exp(phi / PHI_T)

def newton_method(phi0, E, alpha_type='classic', alpha_const=0.1):
    phi = phi0
    history = []
    i = 0

    for _ in range(MAX_ITER):
        f_val = f(phi, E)
        fp_val = fprime(phi, E)

        if fp_val == 0:
            print("Ошибка: производная равна нулю. Метод не может продолжать.")
            break

        D_full = -f_val / fp_val

        if alpha_type == 'classic':
            alpha = 1.0
        elif alpha_type == 'constant':
            alpha = alpha_const
        elif alpha_type == 'adaptive':
            if abs(D_full) < C:
                alpha = 1.0
            else:
                alpha = C / abs(D_full)
        else:
            raise ValueError("Неизвестный тип alpha_type")

        delta = alpha * D_full
        phi_new = phi + delta

        history.append((i, phi, abs(delta)))

        if abs(delta) < EPS:
            phi = phi_new
            break

        phi = phi_new
        i += 1
    else:
        print("Внимание: достигнуто максимальное число итераций.")

    return phi, i + 1, history

def accelerated_newton(phi0):
    phi_current = phi0
    total_iter = 0
    full_history = []

    for step, E_val in enumerate(E_STEPS):
        phi_new, iter_count, hist = newton_method(phi_current, E_val, alpha_type='classic')

        for (local_i, phi_val, delta) in hist:
            full_history.append((local_i + total_iter, phi_val, delta, E_val))

        total_iter += iter_count
        phi_current = phi_new

    return phi_current, total_iter, full_history

def print_iter_table(history, accelerated=False):
    if accelerated:
        print(f"{'i':<4} {'φ, В':<12} {'|Δ|':<12} {'E, В':<6}")
        print("-" * 40)
        for (i, phi, delta, E_val) in history:
            print(f"{i:<4} {phi:<12.6f} {delta:<12.6f} {E_val:<6.1f}")
    else:
        print(f"{'i':<4} {'φ, В':<12} {'|Δ|':<12}")
        print("-" * 30)
        for (i, phi, delta) in history:
            print(f"{i:<4} {phi:<12.6f} {delta:<12.6f}")


def main():
    phi0_list = [0.0, 0.6, 0.7]

    results = {
        'Классический Ньютон': [],
        'Ускоренный Ньютон': [],
        'Ньютон с α=0.1 (пост.)': [],
        'Ньютон с адаптивным α': []
    }

    for phi0 in phi0_list:
        print(f"\n{'='*60}")
        print(f"НАЧАЛЬНОЕ ПРИБЛИЖЕНИЕ φ0 = {phi0} В")
        print('='*60)

        print("\n--- Классический метод Ньютона ---")
        phi_final, iter_count, history = newton_method(phi0, E_NOM, alpha_type='classic')
        print_iter_table(history, accelerated=False)
        print(f"Результат: φ = {phi_final:.6f} В, итераций: {iter_count}")
        results['Классический Ньютон'].append((phi0, phi_final, iter_count))

        print("\n--- Метод Ньютона с постоянным α = 0.1 ---")
        phi_final, iter_count, history = newton_method(phi0, E_NOM, alpha_type='constant', alpha_const=0.1)
        print_iter_table(history, accelerated=False)
        print(f"Результат: φ = {phi_final:.6f} В, итераций: {iter_count}")
        results['Ньютон с α=0.1 (пост.)'].append((phi0, phi_final, iter_count))

        print("\n--- Метод Ньютона с адаптивным α (c=0.2) ---")
        phi_final, iter_count, history = newton_method(phi0, E_NOM, alpha_type='adaptive')
        print_iter_table(history, accelerated=False)
        print(f"Результат: φ = {phi_final:.6f} В, итераций: {iter_count}")
        results['Ньютон с адаптивным α'].append((phi0, phi_final, iter_count))

        print("\n--- Ускоренный метод Ньютона (E от 1 до 5 В) ---")
        phi_final, iter_count, history = accelerated_newton(phi0)
        print_iter_table(history, accelerated=True)
        print(f"Результат: φ = {phi_final:.6f} В, суммарное число итераций: {iter_count}")
        results['Ускоренный Ньютон'].append((phi0, phi_final, iter_count))

    print("\n\n" + "="*80)
    print("ИТОГОВАЯ ТАБЛИЦА РЕЗУЛЬТАТОВ")
    print("="*80)

    header = f"{'Метод':<30} | {'φ₀=0.0':<20} | {'φ₀=0.6':<20} | {'φ₀=0.7':<20}"
    print(header)
    print("-" * len(header))

    methods_order = ['Классический Ньютон', 'Ускоренный Ньютон', 'Ньютон с α=0.1 (пост.)', 'Ньютон с адаптивным α']
    for method in methods_order:
        row = f"{method:<30} |"
        for phi0 in phi0_list:
            for (p0, phi_final, iters) in results[method]:
                if abs(p0 - phi0) < 1e-9:
                    row += f" {phi_final:.4f} ({iters}) |"
                    break
            else:
                row += "  ---  |"
        print(row)

if __name__ == "__main__":
    main()