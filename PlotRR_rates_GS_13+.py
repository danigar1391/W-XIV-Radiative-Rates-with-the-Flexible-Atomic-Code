

#integrand = sigma_cm2 * v *100 * MB_dist * delta_E
import numpy as np
import matplotlib.pyplot as plt
from scipy.integrate import trapezoid

# 1. Carregar os dados do FAC (Com Hidrogenóide)
data_h = np.loadtxt('RR_GS_13__H_TotalCS')
energy_h = data_h[:, 0]
sigma_h = data_h[:, 1] * 1e-20

# 2. Carregar os dados do FAC (Sem Hidrogenóide - o que fizeste antes)
data_noh = np.loadtxt('RR_GS_13_n-H_TotalCS')
energy_noh = data_noh[:, 0]
sigma_noh = data_noh[:, 1] * 1e-20

# 3. Dados de Literatura (Preval e Trzhaskovskaya)
preval_x = [1729.43, 1897.69, 2044.01, 2263.80, 2461.10, 2700.55, 2990.93, 3281.93, 3702.95, 4063.23, 4500.14, 4937.97, 5368.32, 5836.18, 6404.00, 7027.07, 7568.89, 8228.54, 8862.99, 9546.38, 10378.37, 11178.59, 11929.24, 12849.05, 13839.78, 14906.89, 16206.06, 17618.45, 18976.92, 20440.14, 22221.54, 24158.20, 26020.92, 28027.26, 30188.30, 33125.41, 36348.28, 39884.71, 43360.75, 48023.26, 53187.12, 56758.68, 62280.89, 67708.81, 73609.77, 79285.46, 84609.54, 92841.45, 100000.0, 110752.83, 120405.18, 129689.03, 140991.70, 156152.30, 174556.28, 191539.37, 212135.28, 228491.98, 255421.86, 282886.94, 293590.46, 945815.55, 1047517.51, 1170977.06, 1296890.25, 1409917.00, 1561523.01, 1713448.15, 1845563.67]
preval_y = [2.81e-10, 2.65e-10, 2.49e-10, 2.35e-10, 2.18e-10, 2.05e-10, 1.94e-10, 1.80e-10, 1.67e-10, 1.55e-10, 1.44e-10, 1.35e-10, 1.28e-10, 1.20e-10, 1.13e-10, 1.07e-10, 1.01e-10, 9.47e-11, 8.92e-11, 8.53e-11, 8.04e-11, 7.57e-11, 7.24e-11, 6.82e-11, 6.53e-11, 6.15e-11, 5.79e-11, 5.46e-11, 5.22e-11, 4.92e-11, 4.63e-11, 4.37e-11, 4.11e-11, 3.88e-11, 3.65e-11, 3.39e-11, 3.19e-11, 2.96e-11, 2.79e-11, 2.59e-11, 2.41e-11, 2.27e-11, 2.11e-11, 1.98e-11, 1.87e-11, 1.73e-11, 1.66e-11, 1.54e-11, 1.45e-11, 1.35e-11, 1.25e-11, 1.18e-11, 1.11e-11, 1.03e-11, 9.42e-12, 8.62e-12, 8.00e-12, 7.54e-12, 6.90e-12, 6.40e-12, 6.21e-12, 2.78e-12, 2.62e-12, 2.47e-12, 2.32e-12, 2.25e-12, 2.12e-12, 2.03e-12, 1.97e-12]

trzh_x = [10**(n/10) for n in range(40,91,5)]
trzh_y = [4.03e-11, 2.10e-11, 9.94e-12, 4.21e-12, 1.67e-12, 7.79e-13, 4.44e-13, 2.48e-13, 1.13e-13, 3.94e-14, 1.01e-14]

# 4. Constantes e Função de Integração
me = 9.10938356e-31
eV_to_J = 1.602176634e-19
kB = 1.380649e-23

log10_T = np.array([4.0, 4.5, 5.0, 5.5, 6.0, 6.5, 7.0, 7.5, 8.0, 8.5, 9.0])
T_grid = 10 ** log10_T

def compute_R_T(energy_eV, sigma_cm2):
    E_J = energy_eV * eV_to_J
    v = np.sqrt(2 * E_J / me) * 100 
    results = []
    for T in T_grid:
        MB_pref = 2 / np.sqrt(np.pi) * (1 / (kB * T))**1.5
        MB_dist = MB_pref * np.sqrt(E_J) * np.exp(-E_J / (kB * T))
        rate = trapezoid(sigma_cm2 * v * MB_dist, E_J)
        results.append(rate)
    return np.array(results)

# 5. Calcular as taxas para os dois casos
taxas_H = compute_R_T(energy_h, sigma_h)
taxas_noH = compute_R_T(energy_noh, sigma_noh)

# 6. Gerar o Plot
plt.figure(figsize=(10, 7))

# Teus cálculos
plt.plot(T_grid, taxas_H, color='blue', linewidth=2.5, label='Este Trabalho (Com Hidrogenóide)')
plt.plot(T_grid, taxas_noH, color='cyan', linewidth=2, linestyle='--', label='Este Trabalho (Sem Hidrogenóide)')

# Literatura
plt.scatter(preval_x, preval_y, color='red', marker='x', s=25, alpha=0.8, label='Preval et al. (2019)')
plt.scatter(trzh_x, trzh_y, color='green', marker='s', s=20, alpha=0.8, label='Trzhaskovskaya et al. (2021)')

# Configurações
plt.xscale('log')
plt.yscale('log')
plt.xlabel('Temperatura (K)', fontsize=12)
plt.ylabel('Taxa de Recombinação Radiativa (cm$^3$/s)', fontsize=12)
plt.title('Impacto da Aproximação Hidrogenóide na Taxa RR - W$^{13+}$', fontsize=14)
plt.grid(True, which="both", ls="--", alpha=0.5)
plt.legend(loc='best', frameon=True)

# Guardar
plt.savefig('comparacao_RR_H_vs_noH.png', dpi=300, bbox_inches='tight')
print("Imagem 'comparacao_RR_H_vs_noH.png' gerada com sucesso.")
plt.close()

# ==============================================================================
# BLOCO PARA COPIAR OS PONTOS (ADICIONAR AO FIM DO TEU SCRIPT)
# ==============================================================================
print("\n" + "="*30)
print("COPIA OS ARRAYS ABAIXO PARA O TEU NOVO PLOT:")
print("="*30)

# Formata os arrays para lista com precisão científica
print(f"\ntemp_final = {T_grid.tolist()}")
print(f"\nrates_H_final = {[float(f'{x:.4e}') for x in taxas_H]}")

print("\n" + "="*30)