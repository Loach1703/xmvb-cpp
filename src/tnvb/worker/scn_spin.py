"""Dense fixed-orbital spin-word environment for the covalent singlet SCN.

Spin words are ordered by their alpha occupation mask, as in PySCF CI strings.
The local decoder uses a LIFO stack of open singlet ends in site order.
No VB structure columns, reference eigenvectors, or RDMs are required.
"""
import math
from importlib.util import find_spec
from itertools import combinations

import numpy as np


def available(K):
    return K % 2 == 0 and K >= 2 and find_spec("pyscf") is not None


def prefer_for_fixed_energy(K):
    """Cost crossover for standalone ENERGY; not an orbital-gradient limit."""
    return K <= 10 and available(K)


def spin_edge(x, opening, eta, adjoint=False):
    """Apply or transpose the signed stack transition, independently for every word."""
    n, stacks, d = x.shape
    rows = np.arange(n)[:, None]
    top = eta if opening else 1 - eta
    if not opening:
        x = x * ((2 * eta - 1) / np.sqrt(2.))[:, None, None]
    if bool(opening) != adjoint:
        y = np.zeros((n, 2 * stacks, d), dtype=x.dtype)
        y[rows, 2 * np.arange(stacks) + top[:, None], :] = x
        return y
    return x[rows, 2 * np.arange(stacks // 2) + top[:, None], :]


def center_map(C, site, spins):
    """Jacobian from the unfixed center entries to formal spin-word amplitudes."""
    n = len(spins)
    left = {0: np.ones((n, 1, 1))}
    right = {0: np.ones((n, 1, 1))}
    for k in range(site):
        nxt = {}
        for (h, b), a in C[k].items():
            hp = h + 2*b - 1
            z = spin_edge(left[h], b, spins[:, k]) @ a
            nxt[hp] = nxt.get(hp, 0) + z
        left = nxt
    for k in reversed(range(site + 1, len(C))):
        nxt = {}
        for (h, b), a in C[k].items():
            hp = h + 2*b - 1
            z = spin_edge(right[hp] @ a.T, b, spins[:, k], adjoint=True)
            nxt[h] = nxt.get(h, 0) + z
        right = nxt
    cols = []
    for h, b in sorted(C[site]):
        x = spin_edge(left[h], b, spins[:, site])
        y = right[h + 2*b - 1]
        cols.append((x.transpose(0, 2, 1) @ y).reshape(n, -1))
    return np.concatenate(cols, axis=1)


class SpinActions:
    def __init__(self, R, h, g, *, observables_only=False):
        from pyscf import fci, lib

        K = len(R)
        if not available(K):
            raise ValueError("spin cache requires PySCF and a positive even orbital count")
        # R maps formal orbitals to the orthonormal frame of h,g. Its exterior
        # power W gives the corresponding one-spin determinant transformation.
        m = K // 2
        occ = np.array(sorted(combinations(range(K), m), key=lambda o: sum(1<<i for i in o)))
        n = math.comb(K, m)
        W = np.empty((n, n))
        for j, o in enumerate(occ):
            W[:, j] = np.linalg.det(R[occ[:, :, None], o])
        self.spins = np.ones((n, K), dtype=int)
        self.spins[np.arange(n)[:, None], occ] = 0
        # alpha-before-beta CI order relative to site-ordered singlet creators
        sign = (-1.) ** np.sum((self.spins.cumsum(axis=1) - self.spins)
                                * (1 - self.spins), axis=1)
        # Retain this bounded one-spin lift for observables of a requested
        # fixed tensor state. Normal energy sweeps never form its RDMs.
        self._W, self._sign = W, sign
        gram = W.T @ W
        self.S = (sign[:, None] * sign) * gram * gram[::-1, ::-1]
        if observables_only:
            return  # Resume the stationary network; no new H or center solve.
        # Beta complements reverse mask order. Pack once so all H columns can
        # use BLAS without a negative-stride right operand.
        beta = np.ascontiguousarray(W[:, ::-1])
        self.H = np.empty_like(self.S)
        with lib.with_omp_threads(1):
            eri = fci.direct_spin1.absorb_h1e(h, g, K, (m, m), .5)
            links = fci.cistring.gen_linkstr_index_trilidx(range(K), m)
            for j in range(n):
                ket = sign[j] * np.outer(W[:, j], beta[:, j])
                hk = fci.direct_spin1.contract_2e(eri, ket, K, (m, m), link_index=(links, links))
                self.H[:, j] = sign * np.sum(W * (hk @ beta), axis=0)
        if not np.allclose(self.H, self.H.T, rtol=0, atol=1.e-11):
            raise ArithmeticError("non-Hermitian fixed-orbital spin environment")
        self.H = (self.H + self.H.T) * .5

    def bind(self, C, k):
        self.F = center_map(C, k, self.spins)
        self.n = self.F.shape[1]

    def physical_state(self, C):
        """Return normalized real alpha/beta CI amplitudes and pre-normalization norm²."""
        t = np.concatenate([C[0][key].ravel() for key in sorted(C[0])])
        x = center_map(C, 0, self.spins) @ t
        ci = (self._W * (self._sign * x)) @ self._W[:, ::-1].T
        n2 = float(np.vdot(ci, ci).real)
        if not np.isfinite(n2) or n2 <= 0 or not np.isclose(n2, x @ self.S @ x, rtol=1e-10, atol=0):
            raise ArithmeticError("invalid SCN physical-state norm")
        return ci / np.sqrt(n2), n2

    def state_observables(self, C):
        """Full spin-summed densities for a fixed Θ, in the orthogonal TNVB frame.

        Array axes are in operator order: creation indices then annihilation
        indices. Spin partners are the outermost two axes, then the next two,
        etc. All arrays refer to the same normalized active-electron state.
        """
        from pyscf import fci, lib

        ci, n2 = self.physical_state(C)
        K = self.spins.shape[1]
        ne = (K // 2, K // 2)
        with lib.with_omp_threads(1):
            if K == 2:
                d1, d2 = fci.direct_spin1.make_rdm12(ci, K, ne)
                d3 = np.zeros((K,) * 6)
            else:
                raw = fci.rdm.make_dm123("FCI3pdm_kern_sf", ci, ci, K, ne)
                d1, d2, d3 = fci.rdm.reorder_dm123(*raw)
        return n2, d1.T, d2.transpose(0, 2, 3, 1), d3.transpose(0, 2, 4, 5, 3, 1)

    def g(self, v):
        return self.F.T @ (self.S @ (self.F @ v))

    def both(self, v):
        x = self.F @ v
        return self.F.T @ (self.S @ x), self.F.T @ (self.H @ x)

    def close(self):
        pass
