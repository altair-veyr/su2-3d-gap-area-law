"""Bounds for Wilson SU(2) on three-dimensional tori."""
import argparse
import ctypes
from functools import cache
from pathlib import Path

import numpy as np
from scipy.special import iv

HERE = Path(__file__).resolve().parent
N = 28
ELECTRIC_CUT = 8
library = ctypes.CDLL(str(HERE / "electric.so"))
array = np.ctypeslib.ndpointer(dtype=np.float64, flags="C_CONTIGUOUS")
library.electric_rows.argtypes = [ctypes.c_int, ctypes.c_int, array, array, ctypes.c_int]
library.electric_rows.restype = None


def c0(beta):
    return 2 * iv(1, beta) / beta


def ratios(beta, last):
    return iv(np.arange(last + 1) + 1, beta) / iv(1, beta)


def geometric_term(beta, start, dimension_power, time_power):
    """Bound sum (n+1)^dimension_power r_n^time_power from start."""
    from math import factorial

    x = beta / 2
    first = (start + 1)**dimension_power * (x**start / factorial(start + 1))**time_power
    quotient = ((start + 2) / (start + 1))**dimension_power * (x / (start + 2))**time_power
    return first / (1 - quotient)


@cache
def spatial_eta(beta):
    return np.exp(beta)*c0(beta)*geometric_term(beta, N+1, 2, 1)


@cache
def vacuum(L, beta):
    return np.sum(ratios(beta, N)**(L*L)) / (1-spatial_eta(beta))**(L*L)


def states(L, cap, wind):
    """Each state is (kind, orientation, position, 2j, length, center)."""
    out = [("vac", 0, 0, 0, 0, 0)]
    for n in range(1, cap + 1):
        out.extend(("plaq", 0, p, n, 4, 0) for p in range(L*L))
        if wind:
            for axis in range(2):
                out.extend(("wind", axis, p, n, L, (n % 2) << axis) for p in range(L))
    return out


class Spatial:
    def __init__(self, L, beta, cap):
        self.L = L
        self.A = L*L
        self.r = ratios(beta, N + 2*cap)
        self.r[N+1:] = 0
        self.d = np.arange(len(self.r)) + 1
        self.c = self.r * self.d
        left, right = np.meshgrid(self.d - 1, self.d - 1, indexing="ij")
        self.fusion = [
            ((np.abs(left - right) <= n) & (n <= left + right)
             & ((left + right + n) % 2 == 0)).astype(float)
            for n in range(cap + 1)
        ]
        self.insertion = [(m @ self.c) / self.d for m in self.fusion]
        q = N + cap + 2
        theta = np.pi * np.arange(1, q + 1) / (q + 1)
        x = np.cos(theta)
        u, weights = np.polynomial.legendre.leggauss(q)
        self.xy = x
        self.comm = 1 - 2 * (1 - x[:, None, None]**2) * (1 - x[None, :, None]**2) * (1 - u**2)
        self.wxy = 2/(q+1) * np.sin(theta)**2
        self.wu = weights / 2

    def rectangle(self, n, area):
        disk = self.d * self.r**area
        punctured_torus = self.r**(self.A-area) / self.d
        return disk @ self.fusion[n] @ punctured_torus

    @cache
    def crossed(self, a, b):
        angles = np.arccos(self.xy)
        ha = np.sin((a + 1)*angles) / np.sin(angles)
        hb = np.sin((b + 1)*angles) / np.sin(angles)
        weight = (self.wxy*ha)[:, None, None] * (self.wxy*hb)[None, :, None] * self.wu
        prev, curr = 0, np.ones_like(self.comm)
        total = 0.0
        for n in range(N + 1):
            total += self.d[n] * self.r[n]**self.A * np.sum(weight*curr)
            prev, curr = curr, 2*self.comm*curr - prev
        return total

    @cache
    def entry(self, kind, a, b, separation=0):
        r, A = self.r, self.A
        ma, mb = self.fusion[a], self.fusion[b]
        ia, ib = self.insertion[a], self.insertion[b]
        if kind == "plaq":
            return np.dot(r**(A-2), ia*ib)
        if kind == "same":
            return np.dot(r**(A-1), (ma @ (mb @ self.c))/self.d)
        if kind == "strip":
            return float(r**(separation*self.L) @ (ma*mb) @ r**(A-separation*self.L))
        if kind == "mixed":
            return np.dot(r**(A-1), ia * np.diag(mb))
        return self.crossed(a, b)

    def matrix(self, selected):
        mat = np.empty((len(selected), len(selected)))
        for i, (ki, di, pi, a, _, _) in enumerate(selected):
            for j, (kj, dj, pj, b, _, _) in enumerate(selected[:i+1]):
                if ki == "wind" and kj == "wind":
                    if di == dj:
                        value = self.entry("strip", a, b, (pi-pj) % self.L)
                    else:
                        value = self.entry("crossed", min(a,b), max(a,b))
                elif ki == "wind":
                    value = self.entry("mixed", b, a)
                elif kj == "wind":
                    value = self.entry("mixed", a, b)
                else:
                    kind = "same" if pi == pj else "plaq"
                    value = self.entry(kind, min(a,b), max(a,b))
                mat[i, j] = mat[j, i] = value
        return mat


@cache
def electric_total(L, beta, power):
    k = ELECTRIC_CUT
    r = ratios(beta, k)
    d = np.arange(k+1) + 1
    q = np.ascontiguousarray(d * r**power)
    rows = np.empty(((k+1)**L,)*2)
    library.electric_rows(L, k, q, rows, 0)
    value = np.sum(rows * (rows.T if L == 2 else (rows @ rows).T))
    remainder = geometric_term(beta, k+1, 3, power)
    links = 2*L*L
    tail = links * remainder * (np.sum(d*d*q) + remainder)**(links-1)
    return value, tail


def purity_defect(reserved):
    mass = np.sum(reserved)
    return -np.log1p(-2*mass + mass**2 + np.dot(reserved, reserved))


def momentum_basis(block, L, kx, ky):
    groups = {}
    for index, (kind, axis, pos, n, _, _) in enumerate(block):
        if kind == "vac":
            if kx or ky:
                continue
            phase, norm = 0, 1
        elif kind == "plaq":
            phase, norm = kx*(pos % L) + ky*(pos//L), L
        else:
            along, transverse = (kx, ky) if axis == 0 else (ky, kx)
            if along:
                continue
            phase, norm = transverse*pos, np.sqrt(L)
        key = (kind, axis, n)
        if key not in groups:
            groups[key] = np.zeros(len(block), dtype=complex)
        groups[key][index] = np.exp(2j*np.pi*phase/L)/norm
    return np.array(list(groups.values())).T if groups else np.empty((len(block),0))


def symmetry_eigenvalues(block, matrix, L, center):
    values = []
    for kx in range(L):
        for ky in range(L):
            orbit = set()
            swapped = ((center & 1) << 1) | (center >> 1)
            for sx in (-1, 1):
                for sy in (-1, 1):
                    x, y = (sx*kx) % L, (sy*ky) % L
                    orbit.update(((center,x,y), (swapped,y,x)))
            if (center,kx,ky) != min(orbit):
                continue
            basis = momentum_basis(block,L,kx,ky)
            if basis.shape[1]:
                eigs = np.linalg.eigvalsh(basis.conj().T @ matrix @ basis)
                values.extend(np.tile(eigs,len(orbit)))
    return values


def second_direction(L, beta, small_high):
    """Purity for time L on section L x 2L after the first doubling."""
    r = ratios(beta, N + 1)
    r[-1] = 0
    n = np.arange(len(r))
    fundamental = (np.abs(n[:, None] - n) == 1)
    area = 2*L*L
    correlations = np.array([
        r**(k*L) @ fundamental @ r**(area-k*L) for k in range(2*L)
    ])
    offsets = np.arange(2*L)[:, None] - np.arange(2*L)
    winding = r[1]**L * correlations[offsets % (2*L)]
    ritz = np.maximum(np.linalg.eigvalsh(winding), 0)
    assert ritz[-1] < np.sum(r**area)  # vacuum trial supplies one larger eigenvalue
    reserved = ritz**L * np.exp(-2*small_high) / (1+spatial_eta(beta))**(L*area)
    return purity_defect(reserved)


def calculate(L, beta, cap):
    chosen = states(L, cap, wind=True)
    spatial = Spatial(L, beta, cap)
    spatial2 = Spatial(L, 2*beta, cap)
    r = ratios(beta, cap)
    eigs, leakage, leakage_with_block = [], 0.0, 0.0
    eta = spatial_eta(beta)
    rhalf = r[1]
    # For n >= 2 the adjacent ratio is at most beta/(2(n+1)).
    assert rhalf >= beta/6

    def omitted_trace(t):
        wmoment = (c0(t*beta) / c0(beta)**t)**(L*L) * vacuum(L, t*beta)
        full, beyond = electric_total(L, beta, t)
        included = sum(((n+1)*r[n]**t)**length for _, _, _, n, length, _ in chosen)
        return (1+eta)**(t*L*L) * wmoment * (max(0., full-included) + beyond + 2e-13*full)

    trace_c2 = omitted_trace(2)
    for center in range(4):
        block = [state for state in chosen if state[-1] == center]
        if not block:
            continue
        D = np.array([r[n]**length for _, _, _, n, length, _ in block])
        W = spatial.matrix(block)
        scale = (c0(2*beta)/c0(beta)**2 * (1+eta)**2 / (1-spatial_eta(2*beta)))**(L*L)
        W2 = spatial2.matrix(block) * scale
        root_D = np.sqrt(D)
        B = root_D[:, None] * W * root_D
        eigs.extend(symmetry_eigenvalues(block, B, L, center))
        # All omitted center-neutral states on L=3 have total 2j >= 6.
        min_energy = 4 if L == 2 else (6 if center == 0 else 5)
        dmax = rhalf**min_energy
        variance = root_D[:, None] * (W2 - W @ W) * root_D
        if L == 3 and center == 0 and cap >= 2:
            # The E=6 neutral states outside the trial space are 18 rectangle
            # characters and 6 pairs of parallel fundamental windings.
            shell = 18*spatial.rectangle(1, 2)**2 + 6*spatial.entry("strip", 1, 1, 1)**2
            u = rhalf**8*variance[0, 0] + (dmax-rhalf**8)*shell
            v = dmax*np.trace(variance[1:, 1:])
            leakage += u + v
            leakage_with_block += (B[0, 0]*u + 2*np.linalg.norm(B[0, 1:])*np.sqrt(u*v)
                                   + np.linalg.norm(B[1:, 1:], ord=2)*v)
        else:
            leakage += dmax * np.trace(variance)
            leakage_with_block += dmax * np.sum(B * variance)
    assert len(eigs) == len(chosen)
    eigs = np.maximum(np.sort(eigs)[::-1], 0)
    finite = np.sum(eigs**L)
    kap = (np.exp(beta) / c0(beta) * (1+eta))**(L*L)
    norm_c = min(kap*rhalf**(4 if L == 2 else 5), np.sqrt(trace_c2))
    correction = (2*leakage + trace_c2 if L == 2 else
                  3*(leakage_with_block + norm_c*leakage) + omitted_trace(3))
    # Bessel truncation affects each spatial factor by at most eta.
    small_low = np.log(finite) - L**3*np.log1p(eta)
    small_high = np.log(finite + correction) - L**3*np.log1p(-eta)
    reserved = eigs[1:]**L * np.exp(-small_high - L**3*np.log1p(eta))
    delta_low = 4*purity_defect(reserved) + 2*second_direction(L, beta, small_high)
    doubled = Spatial(2*L, beta, cap)
    trial = states(2*L, cap, wind=False)
    root_D = np.array([r[n]**(length/2) for _, _, _, n, length, _ in trial])
    mat = root_D[:, None] * doubled.matrix(trial) * root_D
    large_lb = 2*L*np.log(np.linalg.eigvalsh(mat)[-1]) - (2*L)**3*np.log1p(eta)
    return [L, beta, cap, len(chosen), small_low, small_high,
            L**3*3*np.log(c0(beta)) + small_low,
            L**3*3*np.log(c0(beta)) + small_high, large_lb,
            max(0, delta_low), 8*small_high - large_lb,
            correction, leakage, trace_c2, eta]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--beta", type=float, nargs="+", default=[.05, .5, 1., 1.5, 2.])
    parser.add_argument("--cap", type=int, nargs="+", default=[1, 2, 3, 7, 8])
    args = parser.parse_args()
    print("L beta 2J dim logZhat_lo logZhat_hi logZ_lo logZ_hi logZhat_doubled_lo delta_lo delta_hi trace_err leakage trace_C2 eta", flush=True)
    for beta in args.beta:
        for L in (2, 3):
            for cap in args.cap:
                print(*[f"{v:.13g}" for v in calculate(L, beta, cap)], flush=True)


if __name__ == "__main__":
    main()
