"""Analysis of tmfloat outputs: consistency checks, Lemma M (all z != 0), strong form G, sector variants.
[N] float, truncated transfer matrices. Usage: analyze.py file.pkl [file2.pkl for truncation comparison]."""
import sys, pickle, itertools
import numpy as np
sys.path.insert(0, __file__.rsplit('/', 1)[0])
from tmfloat import Zz

Z8 = [(a, b, m) for a in (0, 1) for b in (0, 1) for m in (0, 1)]


def load(f):
    with open(f, 'rb') as fh:
        return pickle.load(fh)


def report(D, D2=None, tlist=None, bmax=None):
    be, A = D['betas'], D['A']
    sel = np.ones(len(be), bool) if bmax is None else be <= bmax + 1e-9
    be, A = be[sel], A[sel]
    L1, L2 = D['L']
    tmax = A.shape[-1] - 1
    print(f"slice {L1}x{L2}, EP={D['EP']}, NCH={D['NCH']}, states/sector {D['nstates']}, beta {be[0]}..{be[-1]}")
    for t in (tlist or range(1, tmax + 1)):
        Z = Zz(A, t)                         # [b, a, b', m]
        Z0 = Z[:, 0, 0, 0]
        worstM, worstG = [], []
        line = []
        for z in Z8[1:]:
            rat = Z[:, z[0], z[1], z[2]] / Z0
            dl = np.diff(np.log(rat))
            imax = np.argmax(dl)
            worstM.append((dl[imax], z, be[imax]))
            line.append(f"{''.join(map(str, z))}:{rat[np.searchsorted(be, 1.5)] if 1.5 <= be[-1] else rat[-1]:.4g}")
        for z, zp in itertools.combinations(Z8[1:], 2):
            zz = tuple((x + y) % 2 for x, y in zip(z, zp))
            g = np.log(Z[:, zz[0], zz[1], zz[2]]) + np.log(Z0) - np.log(Z[:, z[0], z[1], z[2]]) - np.log(Z[:, zp[0], zp[1], zp[2]])
            i = np.argmin(g)
            worstG.append((g[i], z, zp, be[i]))
        wM = max(worstM)
        wG = min(worstG)
        print(f"  t={t}: ratios at 1.5 [{' '.join(line)}]")
        print(f"        max_z max_beta Delta log(Z[z]/Z) per step = {wM[0]:+.3e} (z={wM[1]}, beta={wM[2]})   "
              f"min G = {wG[0]:+.3e} (z={wG[1]}, z'={wG[2]}, beta={wG[3]})")
    # spectral limit t -> infinity: magnetic and electric gaps
    lam = D['lam'][sel]
    l00 = lam[:, 0, 0, 0]
    Em = -np.log(lam[:, 0, 1, 0] / l00)
    print(f"  t=inf: E_mag = -log(lam0(T1)/lam0(T0)) monotone nondecreasing: {np.all(np.diff(Em) >= -1e-12)}; "
          f"min step {np.diff(Em).min():+.3e}")
    for e in (1, 2, 3):
        for m in (0, 1):
            Ee = -np.log(lam[:, e, m, 0] / l00)
            print(f"         E(e={e},m={m}) nonincreasing: {np.all(np.diff(Ee) <= 1e-12)}; max step {np.diff(Ee).max():+.3e}")
    if D2 is not None:
        A2 = D2['A'][sel]
        for t in (1, 4, tmax):
            r1 = Zz(A, t)[:, 0, 0, 1] / Zz(A, t)[:, 0, 0, 0]
            r2 = Zz(A2, t)[:, 0, 0, 1] / Zz(A2, t)[:, 0, 0, 0]
            print(f"  truncation check t={t}: max |ratio diff| = {np.abs(r1 - r2).max():.2e} "
                  f"(at beta={be[np.argmax(np.abs(r1 - r2))]})")


if __name__ == '__main__':
    D = load(sys.argv[1])
    D2 = load(sys.argv[2]) if len(sys.argv) > 2 and sys.argv[2] != '-' else None
    bmax = float(sys.argv[3]) if len(sys.argv) > 3 else None
    report(D, D2, bmax=bmax)
