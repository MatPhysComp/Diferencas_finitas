import os
import matplotlib

matplotlib.use("Agg")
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

# Crank-Nicolson é incondicionalmente estável (podemos usar r > 0.5)
r = 1.0  # Número de Fourier da malha
dt = r * (dx**2) / alpha
nt = int(t_final / dt)

# 3. Perfil de temperatura inicial T(x, 0)
T = np.full(nx, T_dir)
T[0] = T_esq
T[-1] = T_dir

# 4. Montagem da matriz tridiagonal A (pontos internos: i = 1 até nx - 2)
n_internos = nx - 2
diag_principal = np.full(n_internos, 1.0 + r)
diag_secundaria = np.full(n_internos - 1, -0.5 * r)

A = (
    np.diag(diag_principal)
    + np.diag(diag_secundaria, k=1)
    + np.diag(diag_secundaria, k=-1)
)

# Armazena perfis em instantes específicos para visualização
instantes_plot = [0, int(nt * 0.05), int(nt * 0.2), int(nt * 0.5), nt]
historico = {0: T.copy()}

# 5. Loop temporal (Crank-Nicolson)
for n in range(1, nt + 1):
    # Termo conhecido no instante atual n
    b = (
        0.5 * r * T[:-2]
        + (1.0 - r) * T[1:-1]
        + 0.5 * r * T[2:]
    )

    # Contribuição das condições de contorno de Dirichlet no instante n + 1
    b[0] += 0.5 * r * T_esq
    b[-1] += 0.5 * r * T_dir

    # Resolve o sistema linear A * T_internos^{n+1} = b
    T_novo = T.copy()
    T_novo[1:-1] = np.linalg.solve(A, b)
    T_novo[0] = T_esq
    T_novo[-1] = T_dir

    T = T_novo

    if n in instantes_plot:
        historico[n] = T.copy()

# 6. Visualização e exportação dos resultados
plt.figure(figsize=(9, 5))
for passo, perfil in historico.items():
    tempo_atual = passo * dt
    plt.plot(x, perfil, linewidth=2, label=f"t = {tempo_atual:.1f} s")

plt.title("Equação da Difusão 1D por Diferenças Finitas (Crank-Nicolson)")
plt.xlabel("Posição x [m]")
plt.ylabel("Temperatura [°C]")
plt.ylim(bottom=-0.01)
plt.grid(True, linestyle="--", alpha=0.6)
plt.legend()
plt.tight_layout()

pasta = "resultados"
os.makedirs(pasta, exist_ok=True)
caminho = os.path.join(pasta, "perfil_temperatura_crank_nicolson.png")
plt.savefig(caminho, dpi=300, bbox_inches="tight")
plt.close()