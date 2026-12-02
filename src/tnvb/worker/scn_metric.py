"""SU(2) multiplicity MPS action for the singly occupied pullback of U(s).
All global electronic objects are chains of local tensors (n,2j) sectors.
"""
from collections import defaultdict
from functools import lru_cache
from itertools import combinations
import numpy as np
import scn_decoder as dec

# Local Fock basis: 0, alpha, beta, alpha-beta (creators in site-major order).
fock = ((0,), (1, 2), (3,))


def js(j, p):
    return [j] if p != 1 else [x for x in (j - 1, j + 1) if x >= 0]


def cg(j, m, p, eta, J):
    if p != 1:
        return float(j == J)
    return dec.cg(j, m, 1 if eta == 1 else -1, J)


@lru_cache(None)
def channels(j, num, J):
    # Columns give normalized two-site coupling channels at fixed final M=J.
    labels = []
    vectors = []
    for p in (0, 1, 2):
        q = num - p
        if not 0 <= q <= 2:
            continue
        for t in js(j, p):
            if J not in js(t, q):
                continue
            arr = np.zeros((j + 1, 16))
            for im, m in enumerate(range(-j, j + 1, 2)):
                for e in fock[p]:
                    m1 = m + {1: 1, 2: -1}.get(e, 0)
                    for f in fock[q]:
                        if m1 + {1: 1, 2: -1}.get(f, 0) == J:
                            arr[im, e * 4 + f] = cg(j, m, p, e, t) * cg(t, m1, q, f, J)
            labels.append((p, q, t))
            vectors.append(arr)
    return tuple(labels), np.stack(vectors)


def local_fock(o):
    """Second quantization of two adjacent spatial orbitals, 16 x 16 only."""
    a = np.kron(o, np.eye(2))
    out = np.zeros((16, 16))
    sets = [
        tuple(i for i in range(4) if ((word // 4) | ((word % 4) << 2)) >> i & 1)
        for word in range(16)
    ]
    for n in range(5):
        ids = [i for i, x in enumerate(sets) if len(x) == n]
        rows = np.array([sets[i] for i in ids], int).reshape(-1, n) if n else None
        out[np.ix_(ids, ids)] = (
            np.linalg.det(a[rows[:, None, :, None], rows[None, :, None, :]]) if n else 1.0
        )
    return out


class Gate:
    def __init__(self, i, o):
        self.i = i
        self.local = local_fock(o)
        self.cache = {}

    def recouple(self, j, num, J):
        key = j, num, J
        if key not in self.cache:
            labels, V = channels(*key)
            self.cache[key] = labels, np.einsum("ams,st,bmt->ab", V, self.local, V, optimize=True)
        return self.cache[key]


def orbital_circuit(s):
    # U(s) = U(Q) U(diag(w)) U(Q)^T on Fock space. Factor Q with adjacent Givens.
    if not np.allclose(s, s.T, rtol=0, atol=1e-13):
        raise ValueError("non-Hermitian orbital metric")
    w, Q = np.linalg.eigh(s)
    if w[0] <= 0:
        raise ValueError("nonpositive orbital metric")
    A = Q.copy()
    ops = []
    for col in range(len(A) - 1):
        for i in reversed(range(col, len(A) - 1)):
            x, y = A[i : i + 2, col]
            rr = np.hypot(x, y)
            if y == 0:
                continue
            rot = np.array([[x, y], [-y, x]]) / rr
            A[i : i + 2] = rot @ A[i : i + 2]
            ops.append((i, rot))
    # Residual diagonal signs cancel on the two sides of diag(w).
    assert np.linalg.norm(A - np.diag(np.diag(A))) < 1e-12
    return [Gate(i, o) for i, o in ops], w, [Gate(i, o.T) for i, o in reversed(ops)]


def offsets(keys):
    pos = 0
    parts = {}
    for k in sorted(keys):
        parts[k] = slice(pos, pos + keys[k])
        pos += keys[k]
    return parts, pos


def physical(C):
    red = dec.forward(C)
    sites = []
    charts = []
    for k, site in enumerate(red):

        def layouts(which):
            group = defaultdict(dict)
            for edge, a in site.items():
                path = edge[which]
                group[dec.last(path)][path] = a.shape[which]
            return {j: offsets(d) for j, d in group.items()}

        l = layouts(0)
        r = layouts(1)
        out = {}
        chart = {}
        for (p, q), a in site.items():
            j, J = dec.last(p), dec.last(q)
            key = ((k, j), 1, (k + 1, J))
            L, n = l[j]
            R, m = r[J]
            if key not in out:
                out[key] = np.zeros((n, m), dtype=a.dtype)
            out[key][L[p], R[q]] = a
            chart[p, q] = (key, L[p], R[q])
        sites.append(out)
        charts.append(chart)
    return sites, charts


def move(M, gate, stats):
    i = gate.i
    A, B = M[i : i + 2]
    bypair = defaultdict(dict)
    out = defaultdict(dict)
    for (l, p, t), u in A.items():
        for (t0, q, r), v in B.items():
            if t0 == t:
                bypair[l, r][p, q, t[1]] = u @ v
    for (l, r), mats in bypair.items():
        labels, T = gate.recouple(l[1], r[0] - l[0], r[1])
        for row, (p, q, J) in enumerate(labels):
            mat = None
            for col, key in enumerate(labels):
                if key in mats and T[row, col] != 0.0:
                    term = T[row, col] * mats[key]
                    mat = term if mat is None else mat + term
            if mat is not None:
                out[l[0] + p, J][(l, p), (q, r)] = mat
    A = {}
    B = {}
    for t, blocks in out.items():
        L, n = offsets({a: v.shape[0] for (a, b), v in blocks.items()})
        R, m = offsets({b: v.shape[1] for (a, b), v in blocks.items()})
        buf = np.zeros((n, m), dtype=next(iter(blocks.values())).dtype)
        for (a, b), v in blocks.items():
            buf[L[a], R[b]] = v
        # Full thin QR: rank decided solely by matrix shape. No value-based pruning.
        if n >= m:
            q, rr = np.linalg.qr(buf)
        else:
            u, v = np.linalg.qr(buf.T)
            q, rr = v.T, u.T
        for (l, p), sl in L.items():
            A[l, p, t] = q[sl, :]
        for (p, r), sl in R.items():
            B[t, p, r] = rr[:, sl]
        stats["largest_qr_elements"] = max(stats["largest_qr_elements"], n * m)
    dims = {t: v.shape[1] for (l, p, t), v in A.items()}
    stats["max_multiplets"] = max(stats["max_multiplets"], sum(dims.values()))
    M[i : i + 2] = [A, B]


def pullback(C, k, bra, charts, ket):
    # Multiplet CG paths with singlet ends are orthonormal; no dimension
    # factors when the norm sums over complete fusion paths.
    L = {(0, 0): np.ones((1, 1))}
    for a, b in zip(bra[:k], ket[:k]):
        N = {}
        for (l, p, r), u in a.items():
            v = b.get((l, p, r))
            if v is not None and l in L:
                N[r] = N.get(r, 0) + u.conj().T @ L[l] @ v
        L = N
    R = {(len(C), 0): np.ones((1, 1))}
    for i in reversed(range(k + 1, len(C))):
        N = {}
        for (l, p, r), u in bra[i].items():
            v = ket[i].get((l, p, r))
            if v is not None and r in R:
                N[l] = N.get(l, 0) + u.conj() @ R[r] @ v.T
        R = N
    grad = {
        (l, p, r): L[l] @ v @ R[r].T
        for (l, p, r), v in ket[k].items()
        if (l, p, r) in bra[k] and l in L and r in R
    }
    parts = []
    for (h, b), v in sorted(C[k].items()):
        val = np.zeros(v.shape, dtype=np.result_type(*[u.dtype for u in grad.values()]))
        for p, q, f in dec.reduced_edges(h, b):
            if (p, q) in charts[k]:
                key, ls, rs = charts[k][p, q]
                if key in grad:
                    val += f * grad[key][ls, rs]
        parts.append(val.ravel())
    return np.concatenate(parts)


class Metric:
    def __init__(self, s):
        self.left, self.diag, self.right = orbital_circuit(s)
        self.stats = dict(max_multiplets=0, largest_qr_elements=0)

    def apply(self, C, k, v):
        bra, chart = physical(C)
        trial = C.copy()
        trial[k] = {}
        off = 0
        for key, a in sorted(C[k].items()):
            trial[k][key] = v[off : off + a.size].reshape(a.shape)
            off += a.size
        if off != len(v):
            raise ValueError("wrong center dimension")
        ket, _ = physical(trial)
        for g in self.left:
            move(ket, g, self.stats)
        for i, site in enumerate(ket):
            ket[i] = {key: a * self.diag[i] ** key[1] for key, a in site.items()}
        for g in self.right:
            move(ket, g, self.stats)
        return pullback(C, k, bra, chart, ket)
