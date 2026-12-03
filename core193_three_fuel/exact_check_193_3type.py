"""Exact check for the 193-assembly core with three fuel types.

Types: 0 = fresh, 1 = once-burned, 2 = twice-burned. Minimize the number of
neighbouring pairs holding the same type (MILP, HiGHS via SciPy).

Run:  python exact_check_193_3type.py
"""
import time
import numpy as np
from scipy.optimize import milp, LinearConstraint, Bounds
from scipy.sparse import lil_matrix
from core193 import build_core

POS, EDGES_1 = build_core()
N = len(POS)
EDGES = [(u - 1, v - 1) for u, v in EDGES_1]
K = 3
CASES = [((65, 64, 64), "equal thirds"),
         ((49, 72, 72), "about one-quarter fresh")]


def solve(inv, time_limit=900):
    m = len(EDGES)
    nx, ny = K * N, K * m
    nv = nx + ny
    xv = lambda k, i: k * N + i
    yv = lambda k, e: nx + k * m + e
    c = np.r_[np.zeros(nx), np.ones(ny)]
    A = lil_matrix((K * m + N + K, nv)); lb = []; ub = []; r = 0
    for k in range(K):
        for e, (u, v) in enumerate(EDGES):           # x_ku + x_kv - 1 <= y_ke
            A[r, xv(k, u)] = 1; A[r, xv(k, v)] = 1; A[r, yv(k, e)] = -1
            lb.append(-np.inf); ub.append(1); r += 1
    for i in range(N):                               # one type per cell
        for k in range(K):
            A[r, xv(k, i)] = 1
        lb.append(1); ub.append(1); r += 1
    for k in range(K):                               # inventory
        for i in range(N):
            A[r, xv(k, i)] = 1
        lb.append(inv[k]); ub.append(inv[k]); r += 1
    t = time.perf_counter()
    res = milp(c, constraints=LinearConstraint(A.tocsr(), lb, ub),
               integrality=np.r_[np.ones(nx), np.zeros(ny)], bounds=Bounds(0, 1),
               options={"time_limit": time_limit})
    secs = time.perf_counter() - t
    X = np.round(res.x[:nx]).reshape(K, N)
    layout = [int(np.argmax(X[:, i])) for i in range(N)]
    return round(res.fun), secs, layout, res.status, getattr(res, "mip_dual_bound", None)


if __name__ == "__main__":
    import json
    out = {}
    for inv, label in CASES:
        best, secs, layout, status, bound = solve(inv)
        tag = "proven minimum" if status == 0 else f"best found, lower bound {bound} (status {status})"
        print(f"fresh/once/twice = {inv} ({label}) -> {tag} = {best} same-type pairs ({secs:.1f} s)")
        out["/".join(map(str, inv))] = {"pairs": best, "layout": layout, "proven": status == 0}
    json.dump(out, open("results_exact_3type.json", "w"))
