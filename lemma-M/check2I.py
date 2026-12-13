"""Independent check of the 1x1-slice engine: exact transfer matrix of the binary icosahedral group 2I
(120 elements, a spherical 11-design in SU(2)) with the same Wilson weights.
[N] The 2I gauge model is not SU(2); at moderate beta its partition functions agree with SU(2) up to
small corrections (Haar integrals of polynomials of degree <= 11 are exact on 2I). Used only to
validate signs/magnitudes of the SU(2) float engine (tmfloat.py), never as a proof.

1x1 slice: links U1, U2, one site; temporal link V. One time step:
 T(U,U') = W(U)^{1/2} [ (1/|G|) sum_V k(U1 V U1'^-1 V^-1) k(U2 V U2'^-1 V^-1) ] W(U')^{1/2},
 W(U) = exp(beta/2 tr[U1,U2]) (sign - inside for m=1), k(g) = exp(beta/2 tr g).
Cut twists: S_1 replaces U1' by -U1' (S_2 likewise U2') in one step.
Reduced to orbits of pairs under simultaneous conjugation. Output: sector traces A[e,m,t].
"""
import sys, itertools, pickle
import numpy as np


def group_2I():
    phi = (1 + 5 ** 0.5) / 2
    els = set()
    def add(q):
        els.add(tuple(np.round(q, 12)))
    for s in itertools.product((1, -1), repeat=1):
        for i in range(4):
            q = np.zeros(4); q[i] = s[0]; add(q)
    for s in itertools.product((0.5, -0.5), repeat=4):
        add(np.array(s))
    # even permutations of (0, ±1, ±phi, ±1/phi)/2
    base = [0, 1, phi, 1 / phi]
    evens = [p for p in itertools.permutations(range(4))
             if sum(1 for i in range(4) for j in range(i + 1, 4) if p[i] > p[j]) % 2 == 0]
    for p in evens:
        for s in itertools.product((1, -1), repeat=3):
            v = np.array([0, s[0] * 1, s[1] * phi, s[2] / phi]) / 2
            q = np.zeros(4)
            for i in range(4):
                q[p[i]] = v[i]
            add(q)
    G = np.array(sorted(els))
    assert len(G) == 120, len(G)
    return G


def qmul(a, b):
    a0, a1, a2, a3 = np.moveaxis(a, -1, 0)
    b0, b1, b2, b3 = np.moveaxis(b, -1, 0)
    return np.stack([a0 * b0 - a1 * b1 - a2 * b2 - a3 * b3,
                     a0 * b1 + a1 * b0 + a2 * b3 - a3 * b2,
                     a0 * b2 - a1 * b3 + a2 * b0 + a3 * b1,
                     a0 * b3 + a1 * b2 - a2 * b1 + a3 * b0], -1)


def qinv(a):
    return a * np.array([1, -1, -1, -1])


def main(betas, tmax, out):
    G = groupG = group_2I()
    n = len(G)
    key = {tuple(np.round(g, 9)): i for i, g in enumerate(G)}
    def idx(q):
        return np.array([key[tuple(x)] for x in np.round(q.reshape(-1, 4), 9)]).reshape(q.shape[:-1])
    mul = np.array([[key[tuple(np.round(qmul(G[i], G[j]), 9))] for j in range(n)] for i in range(n)])
    inv = idx(qinv(G))
    neg = idx(-G)
    re = G[:, 0]                                      # (1/2) tr g = q0
    # orbits of pairs (i,j) under conjugation
    orb = -np.ones((n, n), int); reps = []
    for i in range(n):
        for j in range(n):
            if orb[i, j] >= 0:
                continue
            o = len(reps); reps.append((i, j))
            for v in range(n):
                a = mul[mul[v, i], inv[v]]; b = mul[mul[v, j], inv[v]]
                orb[a, b] = o
    no = len(reps)
    print('orbits', no, flush=True)
    comm = mul[mul[mul[np.arange(n)[:, None], np.arange(n)[None, :]], inv[:, None]], inv[None, :]]  # i j i^-1 j^-1
    res = {}
    for beta in betas:
        k = np.exp(beta * re)                          # k(g) = exp(beta/2 tr g)
        A = np.zeros((4, 2, tmax + 1))
        for m in (0, 1):
            Wc = np.exp((1 - 2 * m) * beta * re[comm])           # W(U1,U2)
            for a in (0, 1):
                for b in (0, 1):
                    B = np.zeros((no, no))
                    for o, (i, j) in enumerate(reps):
                        # sum over U1', U2', V of k(U1 V U1'^-1 V^-1) k(U2 V U2'^-1 V^-1) W(U')^{1/2}
                        acc = np.zeros((n, n))
                        for v in range(n):
                            vi = inv[v]
                            # g1(i') = U1 V U1'^-1 V^-1 ; with cut: U1' -> -U1'
                            x1 = mul[mul[mul[i, v], inv], vi]          # over i' (array n)
                            x2 = mul[mul[mul[j, v], inv], vi]
                            if a: x1 = neg[x1]
                            if b: x2 = neg[x2]
                            acc += np.outer(k[x1], k[x2])
                        acc = acc * np.sqrt(Wc) / n / (n * n)
                        B[o] = np.bincount(orb.ravel(), weights=acc.ravel(), minlength=no)
                        B[o] *= np.sqrt(Wc[i, j])
                    if a == 0 and b == 0:
                        B0 = B.copy()
                    P = B.copy()                      # matrix of S_1^a S_2^b T_m (cut inserted once)
                    for t in range(1, tmax + 1):
                        res[(beta, a, b, m, t)] = np.trace(P).real
                        P = P @ B0
        print('beta', beta, 'done', flush=True)
    pickle.dump(res, open(out, 'wb'))


if __name__ == '__main__':
    betas = [float(x) for x in sys.argv[1].split(',')]
    main(betas, int(sys.argv[2]), sys.argv[3])
