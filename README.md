# Simulação da Equação da Difusão Térmica 1D

Implementação em Python de métodos numéricos de diferenças finitas para resolver a equação da condução de calor transiente unidimensional com condições de contorno de Dirichlet.

## Formulação Física e Matemática

A evolução temporal do perfil de temperatura $T(x, t)$ ao longo de uma barra homogênea de comprimento $L$ é governada pela equação do calor:

$$\frac{\partial T}{\partial t} = \alpha \frac{\partial^2 T}{\partial x^2}$$

onde $\alpha$ é a difusividade térmica do material ($\text{m}^2/\text{s}$).

### Condições Iniciais e de Contorno
* **Domínio espacial:** $x \in [0, L]$, com $L = 1{,}0\text{ m}$ e $\alpha = 10^{-3}\text{ m}^2/\text{s}$.
* **Condição inicial ($t = 0$):** $T(x, 0) = 20\,^\circ\text{C}$ para $x > 0$ e $T(0, 0) = 100\,^\circ\text{C}$.
* **Condições de contorno ($t > 0$):**
  * $T(0, t) = 100\,^\circ\text{C}$
  * $T(L, t) = 20\,^\circ\text{C}$

---

## Métodos Numéricos Implementados

### 1. Esquema Explícito — FTCS (`difusao_diff_finitas.py`)
Utiliza diferença avançada no tempo e diferença central de segunda ordem no espaço (*Forward-Time Central-Space*):

$$T_i^{n+1} = T_i^n + r \left( T_{i+1}^n - 2T_i^n + T_{i-1}^n \right)$$

* **Estabilidade:** Condicional, exigindo que o número de Fourier da malha satisfaça $r = \frac{\alpha\,\Delta t}{\Delta x^2} \le 0{,}5$.

### 2. Esquema Semi-Implícito — Crank-Nicolson (`difusao_crank_nicolson.py`)
Aplica a média aritmética da derivada espacial entre os instantes $n$ e $n+1$, resultando em um sistema linear tridiagonal $A\mathbf{T}^{n+1} = \mathbf{b}$ resolvido a cada passo de tempo:

$$-\frac{r}{2}\,T_{i-1}^{n+1} + (1 + r)\,T_i^{n+1} - \frac{r}{2}\,T_{i+1}^{n+1} = \frac{r}{2}\,T_{i-1}^n + (1 - r)\,T_i^n + \frac{r}{2}\,T_{i+1}^n$$

* **Estabilidade e Precisão:** Incondicionalmente estável e com precisão de segunda ordem no espaço e no tempo, $O(\Delta t^2, \Delta x^2)$.

---

## Estrutura do Projeto

```text
temp_profile/
├── difusao_diff_finitas.py     # Solucionador explícito (FTCS)
├── difusao_crank_nicolson.py   # Solucionador implícito (Crank-Nicolson)
├── resultados/                 # Gráficos gerados (ignorado pelo Git)
├── .gitignore
└── README.md