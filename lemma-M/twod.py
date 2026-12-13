"""2D SU(2) Wilson on a torus of area A: Z[e]/Z = (E - O)/(E + O), E = sum_{n even} u_n^A,
O = sum_{n odd} u_n^A, u_n = I_{n+1}(beta)/I_1(beta) (doubled labels n = 2j).
Lemma M in 2D <=> O/E non-decreasing in beta.  Strong form G is trivial in 2D (one twist class).
[N] float with mpmath-free scaled Bessel functions; d/dbeta log(O/E) = A(<g>_O - <g>_E) computed
analytically with g_n = d/dbeta log I_{n+1} = I_n/I_{n+1} - (n+1)/beta (no finite differences).
Also checks the closed form for A = 1: O/E = (cosh b - I_0(b))/sinh b."""
import numpy as np
from scipy.special import ive

betas = np.concatenate([np.linspace(0.01, 1, 100), np.linspace(1, 20, 1901)[1:], np.linspace(20, 400, 381)[1:]])
NM = 1200
worst = []
for A in (1, 2, 3, 4, 6, 8, 16, 32, 64, 128, 256, 1024):
    mins = []
    for b in betas:
        n = np.arange(NM)
        I = ive(n + 1, b)                     # scaled I_{n+1}
        Im = ive(n, b)
        good = I > 0
        u = I / I[0]
        g = Im[good] / I[good] - (n[good] + 1) / b
        lw = A * np.log(u[good]); w = np.zeros(NM); w[good] = np.exp(lw - lw.max())   # rescaled, ratios unchanged
        gg = np.zeros(NM); gg[good] = g
        O, E = w[1::2].sum(), w[0::2].sum()
        if O == 0:          # odd weight below double range (A large, beta tiny): skip, reported below
            continue
        dO = (w[1::2] * gg[1::2]).sum() / O
        dE = (w[0::2] * gg[0::2]).sum() / E
        mins.append(A * (dO - dE))
    nskip = len(betas) - len(mins)
    mins = np.array(mins)
    i = np.argmin(mins)
    worst.append((A, mins[i], betas[nskip + i]))
    print(f'A={A:5d}: min over beta in [{betas[0]}, {betas[-1]}] of d log(O/E)/dbeta = {mins[i]:.3e} at beta={betas[nskip + i]:.3f}'
          f'  (all > 0: {np.all(mins > 0)}; smallest beta points skipped for underflow: {nskip})')
# closed form check A=1
from scipy.special import iv
for b in (0.5, 1.5, 5.0):
    n = np.arange(200); u = iv(n + 1, b) / iv(1, b)
    print('A=1 closed form check beta', b, u[1::2].sum() / u[0::2].sum(), (np.cosh(b) - iv(0, b)) / np.sinh(b))
