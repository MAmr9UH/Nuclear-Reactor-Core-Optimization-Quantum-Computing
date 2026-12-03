"""QUBO for the 193-assembly core with three fuel types, solved with simulated annealing.

x[k, i] = 1 if cell i holds fuel type k (0 = fresh, 1 = once-burned, 2 = twice-burned).
Minimize same-type neighbouring pairs. One-fuel-per-cell and inventory constraints
become squared penalties with weight LAM.

By default this uses a NumPy simulated annealing sampler (single-variable Metropolis
updates, geometric inverse-temperature schedule, 16 reads x 10,000 sweeps).
Pass --openjij to run OpenJij's SASampler on the same QUBO instead.

Run:  python qubo_sa_193_3type.py               # LAM = 1.5 and LAM = 5
      python qubo_sa_193_3type.py --openjij
"""
import sys
import json
import time
import numpy as np
from core193 import build_core

POS, EDGES = build_core()
N = len(POS)
K = 3
CASES = [(65, 64, 64), (49, 72, 72)]
LAMS = [1.5, 5.0]


def var(k, i):
    return k * N + (i - 1)


def build_qubo(inv, lam):
    """E(x) = 1/2 x.J.x + h.x + c with J symmetric, zero diagonal."""
    n = K * N
    J = np.zeros((n, n)); h = np.zeros(n); c = 0.0
    for i, j in EDGES:                                   # same-type pairs
        for k in range(K):
            J[var(k, i), var(k, j)] += 1
    for i in range(1, N + 1):                            # one fuel per cell
        idx = [var(k, i) for k in range(K)]
        J[np.ix_(idx, idx)] += 2 * lam; h[idx] -= lam; c += lam
    for k in range(K):                                   # inventory
        idx = [var(k, i) for i in range(1, N + 1)]
        J[np.ix_(idx, idx)] += 2 * lam; h[idx] += lam * (1 - 2 * inv[k]); c += lam * inv[k] ** 2
    J = np.triu(J, 1); J = J + J.T
    return J, h, c


def numpy_sa(J, h, c, reads=16, sweeps=10000, beta=(0.2, 20.0), seed=0):
    rng = np.random.default_rng(seed); n = len(h)
    X = rng.integers(0, 2, size=(reads, n)).astype(float); F = X @ J
    for b in np.geomspace(*beta, sweeps):
        for p in rng.permutation(n):
            dE = (1 - 2 * X[:, p]) * (h[p] + F[:, p])
            acc = (dE <= 0) | (rng.random(reads) < np.exp(-b * np.clip(dE, 0, 50)))
            if acc.any():
                d = np.where(acc, 1 - 2 * X[:, p], 0.0); X[:, p] += d; F += np.outer(d, J[p])
    return X, 0.5 * np.einsum("rp,pq,rq->r", X, J, X) + X @ h + c


def openjij_sa(J, h, c, reads=1000):
    import openjij as oj
    n = len(h)
    Q = {(p, p): h[p] for p in range(n)}
    rows, cols = np.nonzero(np.triu(J, 1))
    Q.update({(p, q): J[p, q] for p, q in zip(rows, cols)})
    res = oj.SASampler().sample_qubo(Q, num_reads=reads)
    X = np.array([[s[p] for p in range(n)] for s in res.record.sample])
    return X, res.record.energy + c


def decode(x, inv):
    types = []
    for i in range(1, N + 1):
        v = [x[var(k, i)] for k in range(K)]
        types.append(int(np.argmax(v)) if sum(v) == 1 else -1)
    valid = all(t >= 0 for t in types) and [types.count(k) for k in range(K)] == list(inv)
    pairs = sum(1 for i, j in EDGES if types[i - 1] >= 0 and types[i - 1] == types[j - 1])
    return types, valid, pairs


if __name__ == "__main__":
    use_oj = "--openjij" in sys.argv
    out = {}
    for inv in CASES:
        for lam in LAMS:
            J, h, c = build_qubo(inv, lam)
            runs = []
            t = time.perf_counter()
            for seed in range(1 if use_oj else 3):
                X, E = openjij_sa(J, h, c) if use_oj else numpy_sa(J, h, c, seed=seed)
                types, valid, pairs = decode(X[int(np.argmin(E))], inv)
                runs.append((pairs if valid else None, types))
            secs = time.perf_counter() - t
            ok = [r[0] for r in runs if r[0] is not None]
            best = min(ok) if ok else None
            hits = sum(1 for r in ok if r == best)
            print(f"fresh/once/twice {inv}, lambda {lam}: best {best} same-type pairs "
                  f"({hits}/{len(runs)} runs, {secs:.0f} s)", flush=True)
            out[f"{'/'.join(map(str, inv))} lam={lam}"] = {
                "pairs": best, "hits": hits, "runs": len(runs),
                "layout": next(r[1] for r in runs if r[0] == best) if ok else None}
    json.dump(out, open("results_qubo_3type.json", "w"))
