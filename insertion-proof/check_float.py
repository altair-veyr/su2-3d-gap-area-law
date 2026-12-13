"""Floating-point checks (label [N]) of every step of the proof in README.md, with the
tensors of seed-reimpl/ref.py (the reference model that defines psi in the seed-reimpl tests).

 (a) conventions: rep is a unitary homomorphism, conj D = eps D eps^-1, CG intertwines,
     CG <-> 3j (exact3j), C^{00} = eps/sqrt(x+1), eps (x) eps restricted to J = eps^J (P2);
 (b) identity (E) with all magnetic indices (6j from seed-reimpl/su2exact.py);
 (c) Lemma R and Lemma L (half-vertex tensors) with all indices;
 (d) Vertex lemma: A_v = (-1)^{(nW+nS+x)/2} sqrt(x+1) 6j 6j, by brute-force contraction of the
     reference tensors (iota from ref.four_valent / ref.eps exactly as in refnet.psi_eval);
 (e) vertex product lemma (9j) by brute-force contraction.
Usage: ../.venv/bin/python check_float.py [NMAX] [KMAX]
"""
import sys, os, itertools
for _v in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS'):
    os.environ.setdefault(_v, '1')
sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(os.path.dirname(HERE), 'seed-reimpl'))
import numpy as np
from math import sqrt
from ref import rep, eps, cg_tensor, four_valent, random_su2
from su2exact import sixj, ninej, sd_value, adm
from exact3j import threej_float

NMAX = int(sys.argv[1]) if len(sys.argv) > 1 else 3
KMAX = int(sys.argv[2]) if len(sys.argv) > 2 else 4
TOL = 1e-10


def tj(a, b, c):
    """3j tensor indexed by basis indices i (m = j - i, doubled m = n - 2i)."""
    T = np.zeros((a + 1, b + 1, c + 1))
    for i in range(a + 1):
        for j in range(b + 1):
            k2 = -(a - 2 * i) - (b - 2 * j)          # doubled m3
            k = (c - k2) // 2
            if (c - k2) % 2 == 0 and 0 <= k <= c:
                T[i, j, k] = threej_float(a, b, c, a - 2 * i, b - 2 * j, k2)
    return T


def Y(n, k, q):
    """Link-end tensor Y_{a c e} = sum_e' eps^q_{e e'} (n k q; a c e')."""
    return np.einsum('ef,acf->ace', eps(q), tj(n, k, q))


def check_conventions():
    rng = np.random.default_rng(1)
    U = random_su2(rng, 2)
    worst = 0.0
    for n in range(0, 7):
        D0, D1 = rep(n, U[:1])[0], rep(n, U[1:])[0]
        D01 = rep(n, U[:1] @ U[1:])[0]
        worst = max(worst, abs(D0 @ D1 - D01).max(), abs(D0 @ D0.conj().T - np.eye(n + 1)).max())
        e = eps(n)
        worst = max(worst, abs(D0.conj() - e @ D0 @ e.T).max(), abs(e @ e.T - np.eye(n + 1)).max())
        Z = cg_tensor(n, n, 0)[:, :, 0]
        worst = max(worst, abs(Z - e / sqrt(n + 1)).max())
    for a, b in itertools.product(range(0, 5), repeat=2):
        Da, Db = rep(a, U[:1])[0], rep(b, U[:1])[0]
        for J in range(abs(a - b), a + b + 1, 2):
            C = cg_tensor(a, b, J)
            lhs = np.einsum('ip,jq,pqM->ijM', Da, Db, C)
            rhs = np.einsum('ijN,NM->ijM', C, rep(J, U[:1])[0])
            worst = max(worst, abs(lhs - rhs).max())
            # (P2): sum_{ik} C^{JM}_{ai,bk} eps^a_{ii'} eps^b_{kk'} = sum_M' eps^J_{MM'} C^{JM'}_{ai',bk'}
            worst = max(worst, abs(np.einsum('ikM,ip,kq->pqM', C, eps(a), eps(b))
                                   - np.einsum('MN,pqN->pqM', eps(J), C)).max())
            # C^{J M}_{a m1 b m2} = (-1)^{ja-jb+M} sqrt(J+1) (a b J; m1 m2 -M)
            t = tj(a, b, J)
            for I in range(J + 1):
                M2 = J - 2 * I
                sgn = (-1) ** ((a - b + M2) // 2)
                worst = max(worst, abs(C[:, :, I] - sgn * sqrt(J + 1) * t[:, :, J - I]).max())
    print('(a) conventions: max deviation %.2e' % worst)
    assert worst < TOL


def check_E():
    """sum (-1)^{sum(l_i+mu_i)} (j1 l2 l3; m1 mu2 -mu3)(l1 j2 l3; -mu1 m2 mu3)(l1 l2 j3; mu1 -mu2 m3)
       = (j1 j2 j3; m1 m2 m3) {j1 j2 j3; l1 l2 l3}."""
    worst, n = 0.0, 0
    R = range(0, KMAX + 1)
    for j1, j2, j3, l1, l2, l3 in itertools.product(R, repeat=6):
        if not (adm(j1, j2, j3) and adm(j1, l2, l3) and adm(l1, j2, l3) and adm(l1, l2, j3)):
            continue
        # sign tensors s_l[mu index] = (-1)^{(l+mu)/2}, flip = index reversal (mu -> -mu)
        def sg(l):
            return np.array([(-1) ** ((l + (l - 2 * i)) // 2) for i in range(l + 1)])
        A = tj(j1, l2, l3)[:, :, ::-1]          # (m1, mu2, -mu3) -> indexed by mu3
        B = tj(l1, j2, l3)[::-1, :, :]          # (-mu1, m2, mu3) -> indexed by mu1
        C = tj(l1, l2, j3)[:, ::-1, :]          # (mu1, -mu2, m3) -> indexed by mu2
        lhs = np.einsum('abc,dec,dbf,d,b,c->aef', A, B, C, sg(l1), sg(l2), sg(l3))
        rhs = tj(j1, j2, j3) * sd_value(sixj(j1, j2, j3, l1, l2, l3))
        worst = max(worst, abs(lhs - rhs).max())
        n += 1
    print('(b) identity (E): %d label sets, max deviation %.2e' % (n, worst))
    assert worst < TOL


def vertex_cases(nmax, kmax):
    R = range(0, nmax + 1)
    for nE, nN, nW, nS in itertools.product(R, repeat=4):
        for x in range(0, 2 * nmax + 1):
            if not (adm(nE, nN, x) and adm(nW, nS, x)):
                continue
            for kNE, kNW, kSW, kSE in itertools.product(range(kmax + 1), repeat=4):
                if (adm(nE, kNE, kSE) and adm(nN, kNW, kNE) and adm(nW, kNW, kSW)
                        and adm(nS, kSW, kSE)):
                    yield nE, nN, nW, nS, x, kNE, kNW, kSW, kSE


def check_vertex():
    worstL = worstR = worstA = 0.0
    n = 0
    for nE, nN, nW, nS, x, kNE, kNW, kSW, kSE in vertex_cases(NMAX, KMAX):
        YE, YN, YW, YS = Y(nE, kNE, kSE), Y(nN, kNW, kNE), Y(nW, kNW, kSW), Y(nS, kSW, kSE)
        # brute force, iota exactly as in refnet.psi_eval
        Phi = four_valent(nE, nN, nW, nS, x)
        iota = np.einsum('ia,jb,abcd->ijcd', eps(nE), eps(nN), Phi)
        A = np.einsum('ijcd,iAD,jBA,cBG,dGD->', iota, YE, YN, YW, YS)
        s1 = sd_value(sixj(nE, nN, x, kNW, kSE, kNE))
        s2 = sd_value(sixj(nW, nS, x, kSE, kNW, kSW))
        sign = (-1) ** ((nW + nS + x) // 2)
        worstA = max(worstA, abs(A - sign * sqrt(x + 1) * s1 * s2))
        # half-vertex tensors
        L = np.einsum('ia,jb,abm,iAD,jBA->mBD', eps(nE), eps(nN), cg_tensor(nE, nN, x), YE, YN)
        Rt = np.einsum('cdm,cBG,dGD->mBD', cg_tensor(nW, nS, x), YW, YS)
        if adm(x, kNW, kSE):
            t = tj(x, kNW, kSE)
            # indices: mu doubled = x-2I, beta = kNW-2B, delta = kSE-2D
            Lf = np.zeros_like(L)
            Rf = np.zeros_like(Rt)
            for I in range(x + 1):
                mu = x - 2 * I
                for D in range(kSE + 1):
                    de = kSE - 2 * D
                    sR = (-1) ** ((nW + nS + kNW + 2 * kSE - de) // 2)
                    sL = (-1) ** ((2 * nE + 2 * nN + mu + 2 * kSE + kNW - de) // 2)
                    # (x kNW kSE; nu beta -delta): nu index I, -delta index kSE-D
                    Rf[I, :, D] = sR * sqrt(x + 1) * t[I, :, kSE - D] * s2
                    # (x kNW kSE; -mu beta -delta)
                    Lf[I, :, D] = sL * sqrt(x + 1) * t[x - I, :, kSE - D] * s1
            worstL = max(worstL, abs(L - Lf).max())
            worstR = max(worstR, abs(Rt - Rf).max())
        else:
            worstL = max(worstL, abs(L).max())
            worstR = max(worstR, abs(Rt).max())
        n += 1
    print('(c) Lemma L / Lemma R: %d cases, max deviation %.2e / %.2e' % (n, worstL, worstR))
    print('(d) vertex lemma A_v:  %d cases, max deviation %.2e' % (n, worstA))
    assert max(worstL, worstR, worstA) < TOL


def check_product_vertex(nmax=2):
    """Phi^y(a) (x) Phi^z(b), projected on (aE bE)JE ... , equals sum_x c1 cA cB Phi^x(J)."""
    worst, n = 0.0, 0
    R = range(0, nmax + 1)
    for a in itertools.product(R, repeat=4):
        for b in itertools.product(R, repeat=4):
            if sum(a) + sum(b) > 3 * nmax + 1:
                continue
            for y in range(0, 2 * nmax + 1):
                if not (adm(a[0], a[1], y) and adm(a[2], a[3], y)):
                    continue
                for z in range(0, 2 * nmax + 1):
                    if not (adm(b[0], b[1], z) and adm(b[2], b[3], z)):
                        continue
                    Pa, Pb = four_valent(*a, y), four_valent(*b, z)
                    Jopts = [range(abs(a[i] - b[i]), a[i] + b[i] + 1, 2) for i in range(4)]
                    for J in itertools.product(*Jopts):
                        C = [cg_tensor(a[i], b[i], J[i]) for i in range(4)]
                        lhs = np.einsum('abcd,efgh,aeA,bfB,cgC,dhD->ABCD', Pa, Pb, *C)
                        rhs = np.zeros_like(lhs)
                        for x in range(0, 4 * nmax + 1):
                            if not (adm(J[0], J[1], x) and adm(J[2], J[3], x)):
                                continue
                            c1 = (x + 1) * sd_value(ninej(y, y, 0, z, z, 0, x, x, 0))
                            cA = sqrt((y + 1) * (z + 1) * (J[0] + 1) * (J[1] + 1)) * sd_value(
                                ninej(a[0], a[1], y, b[0], b[1], z, J[0], J[1], x))
                            cB = sqrt((y + 1) * (z + 1) * (J[2] + 1) * (J[3] + 1)) * sd_value(
                                ninej(a[2], a[3], y, b[2], b[3], z, J[2], J[3], x))
                            rhs += c1 * cA * cB * four_valent(*J, x)
                        worst = max(worst, abs(lhs - rhs).max())
                        n += 1
    print('(e) vertex product lemma (9j): %d cases, max deviation %.2e' % (n, worst))
    assert worst < TOL


if __name__ == '__main__':
    check_conventions()
    check_E()
    check_vertex()
    check_product_vertex()
    print('ALL FLOAT CHECKS PASSED')
