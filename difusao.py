import os
import matplotlib.pyplot as plt
import numpy as np


# 1. Parâmetros físicos e geométricos
L = 1.0  # Comprimento do domínio [m]
alpha = 1e-3  # Difusividade térmica [m^2/s]
t_final = 500.0  # Tempo total de simulação [s]

T_esq = 100.0  # Temperatura fixa na borda esquerda [°C]
T_dir = 20.0  # Temperatura fixa na borda direita [°C]

# 2. Discretização espacial e temporal
nx = 51  # Número de pontos na malha espacial
dx = L / (nx - 1)  # Espaçamento entre nós [m]
x = np.linspace(0, L, nx)

# Passo de tempo calculado pelo critério de estabilidade (r <= 0.5)
r = 0.4  # Número de Fourier da malha
dt = r * (dx**2) / alpha
nt = int(t_final / dt)

# 3. Perfil de temperatura inicial T(x, 0)
T = np.full(nx, T_dir)
T[0] = T_esq
T[-1] = T_dir

# Armazena perfis em instantes específicos para visualização
instantes_plot = [0, int(nt * 0.05), int(nt * 0.2), int(nt * 0.5), nt]
historico = {0: T.copy()}

# 4. Loop temporal (Diferenças Finitas Explícitas - FTCS)
for n in range(1, nt + 1):
    T_novo = T.copy()
    T_novo[1:-1] = T[1:-1] + r * (T[2:] - 2 * T[1:-1] + T[:-2])

    T_novo[0] = T_esq
    T_novo[-1] = T_dir
    T = T_novo

    if n in instantes_plot:
        historico[n] = T.copy()

# 5. Visualização dos resultados
plt.figure(figsize=(9, 5))
for passo, perfil in historico.items():
    tempo_atual = passo * dt
    plt.plot(x, perfil, linewidth=2, label=f"t = {tempo_atual:.1f} s")

plt.title("Equação da Difusão 1D por Diferenças Finitas (Esquema Explícito)")
plt.xlabel("Posição x [m]")
plt.ylabel("Temperatura [°C]")
plt.ylim(bottom = -0.01)
plt.grid(True, linestyle="--", alpha=0.6)
plt.legend()
plt.tight_layout()

# Salva resultado em uma pasta
pasta = "resultados"
os.makedirs(pasta, exist_ok = True)
caminho = os.path.join(pasta, "perfil_temperatura.png")
plt.savefig(caminho, dpi = 300, bbox_inches = "tight")
plt.close()