"""Fixed-orbital finite-rank all-covalent singlet energy. No reference CI or H/S matrices."""
import math
import os
import time
from copy import deepcopy
from collections import Counter, defaultdict
import numpy as np
from scipy.linalg import eigh
from scn_action import Actions
import pair_core as core


def shift(C, k, right):
    """Exact block QR gauge move; fixed stored shapes, no truncation."""
    A = C[k]
    B = C[k + (1 if right else -1)]
    groups = defaultdict(list)
    for key in sorted(A):
        h, b = key
        groups[h + 2 * b - 1 if right else h].append(key)
    for h, keys in groups.items():
        mats = [A[key] if right else A[key].T for key in keys]
        stack = np.concatenate(mats)
        # A TT-SVD cap can annihilate every outgoing branch of a previously
        # stored sector. Leave overcomplete gauges alone; local metric handles them.
        if stack.shape[0] < stack.shape[1]:
            continue
        q, r = np.linalg.qr(stack, mode="reduced")
        p = 0
        for key, m in zip(keys, mats):
            v = q[p : p + len(m)]
            p += len(m)
            A[key] = v.copy() if right else v.T.copy()
        for (l, b), v in list(B.items()):
            if (l if right else l + 2 * b - 1) == h:
                B[l, b] = r @ v if right else v @ r.T


def unpack(A, t):
    off = 0
    for key in sorted(A):
        a = A[key]
        A[key] = t[off : off + a.size].reshape(a.shape)
        off += a.size


def initial(K, rank):
    # Forward/backward path counts from height rules, no exact coefficients.
    counts = [Counter({0: 1})]
    for k in range(K):
        c = Counter()
        for h, n in counts[-1].items():
            for hp in (h + 1, h - 1):
                if hp >= 0:
                    c[hp] += n
        counts.append(c)
    ranks = [
        {h: min(rank, n, counts[K - k][h]) for h, n in counts[k].items() if counts[K - k][h]}
        for k in range(K + 1)
    ]
    rng = np.random.default_rng(20261121)
    C = [
        {
            (h, b): rng.normal(size=(n, ranks[k + 1][h + 2 * b - 1]))
            for h, n in sorted(ranks[k].items())
            for b in (0, 1)
            if h + 2 * b - 1 in ranks[k + 1]
        }
        for k in range(K)
    ]
    for k in range(K - 1, 0, -1):
        shift(C, k, False)
    return C, ranks


def flat(site):
    return np.concatenate([site[key].ravel() for key in sorted(site)])


def lowest(v, action, rtol=1e-11):
    V = []
    G = []
    H = []
    trace = []
    for _ in range(len(v)):
        v = v / np.linalg.norm(v)
        g, h = action(v)
        if V:
            Q, B, T = map(np.column_stack, (V, G, H))
            for i in range(2):
                c = Q.T @ g
                v -= Q @ c
                g -= B @ c
                h -= T @ c
        sq = v @ g
        if sq <= 1e-14:
            raise ArithmeticError("metric-null search direction")
        n = np.sqrt(sq)
        V.append(v / n)
        G.append(g / n)
        H.append(h / n)
        Q, B, T = map(np.column_stack, (V, G, H))
        # Only projected search-space matrices, not raw structure H/S.
        t = Q.T @ T
        b = Q.T @ B
        e, Y = eigh((t + t.T) / 2, (b + b.T) / 2, subset_by_index=[0, 0])
        z = Y[:, 0]
        x = Q @ z
        hx = T @ z
        gx = B @ z
        r = hx - e[0] * gx
        res = np.linalg.norm(r) / max(1.0, np.linalg.norm(hx) + abs(e[0]) * np.linalg.norm(gx))
        trace.append(dict(E=float(e[0]), residual=float(res)))
        if res <= rtol:
            # Fresh action to exclude an apparent convergence from orthogonalization noise.
            gx, hx = action(x)
            fresh = np.linalg.norm(hx - e[0] * gx) / max(
                1.0, np.linalg.norm(hx) + abs(e[0]) * np.linalg.norm(gx)
            )
            if fresh > rtol:
                raise ArithmeticError(f"fresh residual {fresh}")
            return x, trace, float(fresh)
        v = r.copy()
    raise ArithmeticError("local Ritz solve did not converge")


def dual(op, a):
    # CG for sqrt(a^T G^{-1}a). Only Gv is requested even in the audit of
    # the stopping condition, with a unit RHS to retain tiny residuals.
    n = np.linalg.norm(a)
    if n == 0:
        return 0.0
    b = a / n
    x = np.zeros_like(b)
    r = b.copy()
    p = r.copy()
    rr = r @ r
    for _ in range(5 * len(a) + 8):
        g = op.g(p)
        den = p @ g
        if den <= 0:
            raise ArithmeticError("nonpositive metric")
        al = rr / den
        x += al * p
        r -= al * g
        new = r @ r
        if new < 1e-24:
            break
        p = r + (new / rr) * p
        rr = new
    if np.linalg.norm(op.g(x) - b) > 1e-9:
        raise ArithmeticError("metric solve failed")
    return n * np.sqrt(max(0.0, b @ x))


def scan(op, K, rank, seed=None):
    C = initial(K, rank)[0] if seed is None else deepcopy(seed)
    rng = np.random.default_rng(61483)
    prev = None
    for sw in range(1, 151):
        for dr in (1, -1):
            for k in range(K) if dr == 1 else reversed(range(K)):
                op.bind(C, k)
                x, tr, _ = lowest(rng.normal(size=op.n), op.both, rtol=1e-13)
                E = tr[-1]["E"]
                unpack(C[k], x if flat(C[k]) @ op.g(x) >= 0 else -x)
                if 0 <= k + dr < K:
                    shift(C, k, dr == 1)
        de = None if prev is None else E - prev
        rs = []
        if de is not None and de > 1e-10:
            raise ArithmeticError(("energy increased", sw, de))
        if de is not None and abs(de) < 1e-10:
            B = deepcopy(C)
            for k in range(K):
                op.bind(B, k)
                g, h = op.both(flat(B[k]))
                rs.append(
                    float(
                        dual(op, h - E * g)
                        / max(1.0, dual(op, h) + abs(E) * np.sqrt(flat(B[k]) @ g))
                    )
                )
                if k < K - 1:
                    shift(B, k, True)
        print(
            f"[TNVBSCN] sweep={sw} E_active={E:.13f} dE={de} max_residual={max(rs) if rs else None}",
            flush=True,
        )
        if rs and max(rs) < 1e-10:
            return E, sw, de, max(rs), C
        prev = E
    raise ArithmeticError("TNVBSCN: 150 sweeps without convergence")


def paths_from_request(table, K):
    """Prove coverage by uniqueness, Dyck validity and the Catalan count."""
    ncore = (len(table) - K) // 2
    if table.shape[1] != math.comb(K, K // 2) // (K // 2 + 1):
        raise ValueError("TNVBSCN requires the complete covalent Rumer family")
    paths = {}
    core_row = np.repeat(np.arange(1, ncore + 1), 2)
    for row in table.T:
        if not np.array_equal(row[: 2 * ncore], core_row):
            raise ValueError("TNVBSCN requires a common closed-shell core")
        pairs = [tuple(sorted(p)) for p in (row[2 * ncore :] - ncore - 1).reshape(-1, 2)]
        if sorted(x for p in pairs for x in p) != list(range(K)):
            raise ValueError("TNVBSCN requires one active electron per orbital")
        openings = {i for i, j in pairs}
        path = tuple(i in openings for i in range(K))
        stack = []
        decoded = []
        for i, b in enumerate(path):
            if b:
                stack.append(i)
            elif stack:
                decoded.append((stack.pop(), i))
            else:
                raise ValueError("invalid Rumer path")
        if stack or sorted(decoded) != sorted(pairs) or path in paths:
            raise ValueError("crossed or duplicate covalent Rumer pairing")
        paths[path] = None
    return paths


def energy(request, frame):
    _, K, ne, _, rank, table, s, h, eri = request
    if ne != K or K < 2 or K % 2 or rank < 1:
        raise ValueError("invalid TNVBSCN space/rank")
    paths = paths_from_request(table, K)
    R, h, g = core.accept_orthogonal_integrals(s, h, eri, frame)
    nw = min(
        8,
        int(os.environ.get("SLURM_CPUS_PER_TASK", os.environ.get("OMP_NUM_THREADS", "1"))),
        len(os.sched_getaffinity(0)),
    )
    if nw < 1:
        raise ValueError("invalid worker count")
    import scn_spin

    use_spin = scn_spin.prefer_for_fixed_energy(K)
    mode = "fixed-orbital spin-cache" if use_spin else "matrix-free raw SU2"
    print(f"[TNVBSCN] sites={K} rank_per_height={rank} workers={1 if use_spin else nw} mode={mode}",
          flush=True)
    tick = time.perf_counter()
    op = scn_spin.SpinActions(R, h, g) if use_spin else Actions(nw, s, R, h, g)
    setup_s = time.perf_counter() - tick
    tick = time.perf_counter()
    try:
        E, sw, de, res, C = scan(op, K, rank)
    finally:
        op.close()
    print(f"[TNVBSCN-TIMING] setup={setup_s:.3f}s scan={time.perf_counter()-tick:.3f}s", flush=True)
    # A post-solve diagnostic on small families only; never used in a matvec.
    # Canonical oriented, raw pair convention; already unit physical norm.
    if len(paths) <= 64:
        for i, path in enumerate(paths, 1):
            h = 0
            v = np.ones(1)
            for site, b in zip(C, path):
                v = v @ site[h, int(b)]
                h += 2 * int(b) - 1
            bits = "".join("1" if b else "0" for b in path)
            print(f"[TNVBSCN-RAW] structure={i} path={bits} d={v.item():.16e}", flush=True)
    return E, sw, de, res
