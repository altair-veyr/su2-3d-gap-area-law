"""Table of the strong form (G) in its exact sector form, for the pair of cut twists z=(1,0,0), z'=(0,1,0):
 Z[110]Z[000] - Z[100]Z[010] = 4 (A0 A3 - A1 A2),  A_e = Tr(P_e T_0^t)  (electric sectors of the slice).
Also the two other pairs involving the time twist (from the full Z[z]). [N] float engine; 2I cross-check
where available (check2I output, 1x1 slice only)."""
import sys, pickle, itertools, numpy as np
sys.path.insert(0, '.')
from tmfloat import Zz
files = sys.argv[1:]
R = pickle.load(open('out/check2I.pkl', 'rb'))
for f in files:
    D = pickle.load(open(f, 'rb')); be = D['betas']; A = D['A']
    print(f"== slice {D['L']} EP={D['EP']} NCH={D['NCH']}")
    for t in (2, 3, 4, 6, 8):
        row = []
        for b in (0.5, 1.0, 1.5, 2.0, 2.5, 3.0, 3.5, 4.0):
            if b > be[-1] + 1e-9: continue
            i = np.argmin(abs(be - b)); a = A[i, :, 0, t]
            g = 4 * (a[0] * a[3] - a[1] * a[2]) / a.sum() ** 2
            s = f"b={b}:{g:+.2e}"
            if D['L'] == (1, 1) and (b, 0, 0, 0, t) in R:
                Zr = lambda x, y, m: R[(b, x, y, m, t)]
                g2 = (Zr(1, 1, 0) * Zr(0, 0, 0) - Zr(1, 0, 0) * Zr(0, 1, 0)) / Zr(0, 0, 0) ** 2
                s += f"[2I {g2:+.2e}]"
            row.append(s)
        # min over all pairs (z, z') of G/Z^2 over the grid
        Z = Zz(A, t); Z8 = [(x, y, m) for x in (0, 1) for y in (0, 1) for m in (0, 1)][1:]
        worst = (1, None)
        for z, zp in itertools.combinations(Z8, 2):
            zz = tuple((p + q) % 2 for p, q in zip(z, zp))
            G = (Z[:, zz[0], zz[1], zz[2]] * Z[:, 0, 0, 0] - Z[:, z[0], z[1], z[2]] * Z[:, zp[0], zp[1], zp[2]]) / Z[:, 0, 0, 0] ** 2
            k = np.argmin(G)
            if G[k] < worst[0]: worst = (G[k], z, zp, be[k])
        print(f" t={t}: (G)/Z^2 for (100,010): " + ' '.join(row))
        print(f"        min over all pairs and beta<= {be[-1]}: {worst[0]:+.3e} for z={worst[1]}, z'={worst[2]} at beta={worst[3]}")
