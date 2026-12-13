"""Lemma M check with cancellation-free deficits. For z=(a,b,m):
 D_z = Z - Z[z] = sum_e (A_e0 - s_e A_em), s_e = (-1)^{a c1 + b c2};  for m = 0, D_z = 2 sum_{s_e=-1} A_e0 (no cancellation).
Lemma M <=> D_z/Z non-decreasing in beta. Reports min over grid of finite-difference slope of log(D_z/Z) [N].
Also the sector variants needed by band-continuous: Y1/Y0 = A_01/A_00 non-increasing (neutral sector)."""
import sys, pickle, numpy as np
D = pickle.load(open(sys.argv[1], 'rb'))
bmax = float(sys.argv[2]) if len(sys.argv) > 2 else 99
be = D['betas']; sel = be <= bmax + 1e-9; be = be[sel]; A = D['A'][sel]
print(f"slice {D['L']} EP={D['EP']} beta {be[0]}..{be[-1]} step {be[1]-be[0]:.3f}")
for t in range(1, A.shape[-1]):
    Z = A[:, :, 0, t].sum(1)
    out = []
    for a in (0, 1):
        for b in (0, 1):
            for m in (0, 1):
                if (a, b, m) == (0, 0, 0): continue
                s = np.array([(-1) ** (a * (e % 2) + b * (e // 2)) for e in range(4)])
                if m == 0:
                    Dz = 2 * A[:, s < 0, 0, t].sum(1)
                else:
                    Dz = (A[:, :, 0, t] - A[:, :, 1, t]).sum(1) + 2 * A[:, s < 0, 1, t].sum(1)
                q = Dz / Z
                ok = q > 1e-12
                sl = np.diff(np.log(q[ok])) / np.diff(be[ok]) if ok.sum() > 1 else np.array([np.inf])
                i = np.argmin(sl)
                out.append(f"{a}{b}{m}:{sl[i]:+.2e}@{be[ok][i]:.2f}")
    neutral = np.diff(np.log(A[:, 0, 1, t] / A[:, 0, 0, t])) / np.diff(be)
    print(f" t={t}: min slope of log(1-Z[z]/Z): " + ' '.join(out) + f" | max slope log(Y1/Y0): {neutral.max():+.2e}")
