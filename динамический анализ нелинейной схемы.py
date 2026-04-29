
import math
import matplotlib.pyplot as plt

E0 = 5.0
R1 = 10.0
R2 = 1000.0
I0 = 100e-12
phiT = 0.025
eps = 0.001
C = 100e-12
td = 1e-6
tr = 100e-9
pw = 1e-6
tf = 100e-9
t_end = 3e-6
h = 1e-9
max_iter = 50

def E_source(t):
    if t < td:
        return 0.0
    elif t < td + tr:
        return E0 * (t - td) / tr
    elif t < td + tr + pw:
        return E0
    elif t < td + tr + pw + tf:
        return E0 * (1 - (t - (td + tr + pw)) / tf)
    else:
        return 0.0

t = 0.0
phi1 = 0.0
phi2 = 0.0

t_list = [t]
phi1_list = [phi1]
phi2_list = [phi2]
E_list = [E_source(t)]
iter_list = [0]

phi1_prev = phi1
phi2_prev = phi2
t_current = t

while t_current < t_end:
    t_next = t_current + h
    E_next = E_source(t_next)

    x1 = phi1_prev
    x2 = phi2_prev

    converged = False
    n_iter = 0

    for iter_count in range(1, max_iter + 1):
        n_iter = iter_count

        exp_arg = x1 / phiT
        if exp_arg > 700:
            exp_term = math.exp(700)
        else:
            exp_term = math.exp(exp_arg)

        f1 = (E_next - x1) / R1 - I0 * (exp_term - 1) \
             - (C / h) * ((x1 - x2) - (phi1_prev - phi2_prev))
        f2 = (C / h) * ((x1 - x2) - (phi1_prev - phi2_prev)) - x2 / R2

        J11 = -1.0 / R1 - (I0 / phiT) * exp_term - C / h
        J12 = C / h
        J21 = C / h
        J22 = -C / h - 1.0 / R2

        detJ = J11 * J22 - J12 * J21
        if abs(detJ) < 1e-20:
            print(f"Предупреждение: очень малый определитель на t = {t_next:.3e}")
            break

        dx1 = (-f1 * J22 + f2 * J12) / detJ
        dx2 = (-J11 * f2 + f1 * J21) / detJ

        x1 += dx1
        x2 += dx2

        if max(abs(dx1), abs(dx2)) < eps and max(abs(f1), abs(f2)) < eps:
            converged = True
            break

    if not converged:
        print(f"Внимание: метод Ньютона не сошёлся за {max_iter} итераций на t = {t_next:.3e}")

    phi1_prev = x1
    phi2_prev = x2
    t_current = t_next

    t_list.append(t_current)
    phi1_list.append(phi1_prev)
    phi2_list.append(phi2_prev)
    E_list.append(E_next)
    iter_list.append(n_iter)

with open("lab3_results.txt", "w", encoding="utf-8") as f:
    f.write("t (с)\tφ1 (В)\tφ2 (В)\tE (В)\tИтерации\n")
    for i in range(len(t_list)):
        f.write(f"{t_list[i]:.3e}\t{phi1_list[i]:.6f}\t{phi2_list[i]:.6f}\t{E_list[i]:.6f}\t{iter_list[i]}\n")

print("Расчёт завершён. Результаты сохранены в файл lab3_results.txt")

plt.figure(figsize=(10, 6))
plt.plot(t_list, phi1_list, label="φ₁")
plt.plot(t_list, phi2_list, label="φ₂")
plt.plot(t_list, E_list, '--', label="E(t)", alpha=0.7)
plt.xlabel("Время, с")
plt.ylabel("Напряжение, В")
plt.title("Динамический анализ нелинейной схемы")
plt.legend()
plt.grid(True)
plt.show()