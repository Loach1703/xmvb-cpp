"""Matrix-free raw SU(2) transition contractions for a fixed coefficient-network center."""
from collections import Counter
from concurrent.futures import ProcessPoolExecutor
import multiprocessing as mp
import tempfile
import os
import numpy as np
import pair_core as core
import scn_metric as mt


def eliminate(Q):
    A = Q.copy()
    ops = []
    for col in range(len(A) - 1):
        for i in reversed(range(col, len(A) - 1)):
            x, y = A[i : i + 2, col]
            if y == 0:
                continue
            o = np.array([[x, y], [-y, x]]) / np.hypot(x, y)
            A[i : i + 2] = o @ A[i : i + 2]
            ops.append((i, o))
    assert np.linalg.norm(A - np.diag(np.diag(A))) < 1e-12
    return ops, np.sign(np.diag(A))


class Lift:
    def __init__(self, R):
        u, s, vt = np.linalg.svd(R)
        l, du = eliminate(u)
        r, dv = eliminate(vt.T)
        self.d = du * s * dv
        self.f = ([mt.Gate(i, o) for i, o in r], [mt.Gate(i, o.T) for i, o in reversed(l)])
        self.a = ([mt.Gate(i, o) for i, o in l], [mt.Gate(i, o.T) for i, o in reversed(r)])
        self.stats = dict(max_multiplets=0, largest_qr_elements=0)

    def apply(self, M, adjoint=False):
        M = list(M)
        pre, post = self.a if adjoint else self.f
        for gate in pre:
            mt.move(M, gate, self.stats)
        for i, site in enumerate(M):
            M[i] = {key: t * self.d[i] ** key[1] for key, t in site.items()}
        for gate in post:
            mt.move(M, gate, self.stats)
        return M


class Direct:
    def __init__(self, R, h, g, tmp):
        self.K = len(R)
        self.lift = Lift(R)
        d = self.driver = core.DMRGDriver(
            scratch=tmp, symm_type=core.SymmetryTypes.SU2, n_threads=1, stack_mem=600_000_000
        )
        d.initialize_system(n_sites=self.K, n_elec=self.K, spin=0, orb_sym=[0] * self.K)
        self.mpo = core.get_hamiltonian_mpo(d, h.copy(), g, log=False)

    def native(self, M, tag):
        Q = self.driver.bw.SX
        ts = []
        basis = []
        for i, site in enumerate(M):
            blocks = []
            for ((n, j), p, (m, J)), a in sorted(site.items()):
                labels = (Q(n, j, 0), Q(p, p % 2, 0), Q(m, J, 0))
                v = a[:, None, :]
                if i == 0:
                    labels = labels[1:]
                    v = v[0]
                if i == len(M) - 1:
                    labels = labels[:-1]
                    v = v[..., 0]
                blocks.append(core.SubTensor(q_labels=labels, reduced=v))
            ts.append(core.Tensor(blocks=blocks))
            basis.append(Counter({Q(p, p % 2, 0): 1 for p in range(3)}))
        return core.sum_from_python(self.driver, core.PyMPS(tensors=ts), basis, tag)

    def state(self, C, k, v, tag):
        B = C.copy()
        B[k] = {}
        off = 0
        for key, t in sorted(C[k].items()):
            B[k][key] = v[off : off + t.size].reshape(t.shape)
            off += t.size
        if off != len(v):
            raise ValueError("wrong center dimension")
        M = self.lift.apply(mt.physical(B)[0])
        state = self.native(M, tag)
        state, _ = self.driver.adjust_mps(state, dot=1)
        return state

    def pair(self, b, k):
        return self.driver.expectation(b, self.mpo, k)


def init(R, h, g):
    global scratch, op
    scratch = tempfile.TemporaryDirectory(
        prefix="scn-", dir=os.environ.get("XMVB_BLOCK2_SCRATCH_PARENT")
    )
    op = Direct(R, h, g, scratch.name)


def setup(C, k, indices, n):
    global state, site, bras
    state, site, bras = C, k, []
    for i in indices:
        e = np.zeros(n)
        e[i] = 1.0
        bras.append(op.state(C, k, e, f"B{i}"))
    return len(bras)


def part(v):
    ket = op.state(state, site, v, "V")
    return [op.pair(b, ket) for b in bras]


class Actions:
    def __init__(self, nw, s, R, h, g):
        # One executor per shard guarantees that its private on-disk MPS cache
        # is read on the same process that wrote it.
        self.pool = [
            ProcessPoolExecutor(
                max_workers=1,
                mp_context=mp.get_context("spawn"),
                initializer=init,
                initargs=(R, h, g),
            )
            for _ in range(nw)
        ]
        self.metric = mt.Metric(s)
        self.count = 0

    def bind(self, C, k):
        self.C, self.k = C, k
        self.n = sum(a.size for a in C[k].values())
        parts = np.array_split(np.arange(self.n), min(self.n, len(self.pool)))
        self.live = self.pool[: len(parts)]
        jobs = [p.submit(setup, C, k, ids, self.n) for p, ids in zip(self.live, parts)]
        assert sum(f.result() for f in jobs) == self.n

    def g(self, v):
        if np.iscomplexobj(v):
            return self.g(v.real) + 1j * self.g(v.imag)
        return self.metric.apply(self.C, self.k, v)

    def h(self, v):
        if np.iscomplexobj(v):
            return self.h(v.real) + 1j * self.h(v.imag)
        if not np.any(v):
            return np.zeros_like(v)
        self.count += 1
        jobs = [p.submit(part, v) for p in self.live]
        return np.concatenate([f.result() for f in jobs])

    def both(self, v):
        return self.g(v), self.h(v)

    def close(self):
        for p in self.pool:
            p.shutdown()
