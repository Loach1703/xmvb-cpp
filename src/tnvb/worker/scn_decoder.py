"""SU(2) reduction of the noncrossing singlet-pair path decoder (doubled spins)."""
from functools import lru_cache
import numpy as np


def cg(j, m, s, J):
    """Condon–Shortley <j m; 1/2 s | J,m+s>, all arguments doubled."""
    if abs(m) > j or (j - m) % 2 or abs(m + s) > J:
        return 0.0
    if J == j + 1:
        return np.sqrt((j + s * m + 2) / (2 * (j + 1)))
    if J == j - 1:
        return -s * np.sqrt((j - s * m) / (2 * (j + 1)))
    return 0.0


@lru_cache(None)
def branches(h):
    if h == 0:
        return ((),)
    return tuple(p + (J,) for p in branches(h - 1) for J in (last(p) - 1, last(p) + 1) if J >= 0)


def last(p):
    return p[-1] if p else 0


@lru_cache(None)
def close_factor(j, J):
    # j is the spin before the pop, J is the previous stack's spin.
    # Project C(J,M+s;1/2,-s|j,M) eps[-s,s] on C(j,M;1/2,s|J,M+s).
    v = []
    w = []
    for m in range(-j, j + 1, 2):
        for s in (1, -1):
            if abs(m + s) > J:
                continue
            v.append(cg(j, m, s, J))
            w.append(cg(J, m + s, -s, j) * (-s) / np.sqrt(2.0))
    v, w = np.array(v), np.array(w)
    return float(v @ w / (v @ v))


def reduced_edges(h, b):
    for p in branches(h):
        if b:
            for J in (last(p) - 1, last(p) + 1):
                if J >= 0:
                    yield p, p + (J,), 1.0
        elif p:
            yield p, p[:-1], close_factor(last(p), last(p[:-1]))


def forward(cores):
    """Contract path label locally. SU(2) stores no magnetic sublevels."""
    out = []
    # A P2 rank layout may contain dangling sectors. Intersect both boundary
    # reachability sets; no completed path or tensor singular value is dropped.
    reach = [{0}]
    for site in cores:
        reach.append({h + 2 * b - 1 for h, b in site if h in reach[-1]})
    if 0 not in reach[-1]:
        raise ValueError("layout has no closed path")
    live = {0}
    sites = []
    for k in range(len(cores) - 1, -1, -1):
        site = {
            (h, b): t for (h, b), t in cores[k].items() if h in reach[k] and h + 2 * b - 1 in live
        }
        sites.append(site)
        live = {h for h, b in site}
    for site in reversed(sites):
        out.append(
            {(p, q): fac * t for (h, b), t in site.items() for p, q, fac in reduced_edges(h, b)}
        )
    return out
