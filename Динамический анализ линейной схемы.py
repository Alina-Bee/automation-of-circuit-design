
import numpy as np
import matplotlib.pyplot as plt

R, C, U0 = 1.0, 1e-9, 5.0
tau = R * C

def solve(h_ns, K=15):
    h = h_ns * 1e-9
    t = np.linspace(0, K*h, K+1)

    analit = U0 * np.exp(-t / tau)

    euler = np.zeros(K+1)
    euler[0] = U0
    impl = np.zeros(K+1)
    impl[0] = U0
    trap = np.zeros(K+1)
    trap[0] = U0

    for k in range(K):
        euler[k+1] = euler[k] * (1 - h/tau)
        impl[k+1]   = impl[k]   / (1 + h/tau)
        trap[k+1]   = trap[k]   * (1 - h/(2*tau)) / (1 + h/(2*tau))

    print(f"\nh = {h_ns} нс")
    print("Время, нс / Аналитический / Явный / Неявный / Трапеции")
    print("-" * 50)
    for i in range(K+1):
        print(f"{t[i]*1e9:8.3f}  | {analit[i]:8.4f} | {euler[i]:8.4f} | "
              f"{impl[i]:8.4f} | {trap[i]:8.4f}")

    filename = f"results_{h_ns}ns.txt"
    np.savetxt(filename, np.column_stack([t*1e9, analit, euler, impl, trap]),
               header="Время(нс) Аналитический Явный Неявный Трапеции", fmt='%.4f')
    print(f"Результаты сохранены в {filename}")

    plt.figure()
    plt.plot(t*1e9, analit, 'k-', label='Аналитическое')
    plt.plot(t*1e9, euler, 'ro--', label='Явный Эйлер')
    plt.plot(t*1e9, impl, 'bs--', label='Неявный Эйлер')
    plt.plot(t*1e9, trap, 'g^--', label='Трапеции')
    plt.xlabel('Время, нс')
    plt.ylabel('Напряжение, В')
    plt.title(f'Разряд конденсатора, h = {h_ns} нс')
    plt.legend()
    plt.grid(True)
    plt.savefig(f"plot_{h_ns}ns.png")
    plt.show()


for h_ns in [1.0, 2.0, 3.0]:
    solve(h_ns)