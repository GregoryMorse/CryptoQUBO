"""Joint integer coefficients and exact two-view disagreement budgets."""

from itertools import combinations
from types import SimpleNamespace

import numpy as np
from scipy.optimize import Bounds, LinearConstraint, milp
from scipy.sparse import coo_matrix, csr_matrix, hstack, vstack


def guard_rows(n, axes, cap, native_lo, native_hi):
    """Same balanced template as the independent fixed-parent constructor."""
    terms = [*range(n), *combinations(range(n), 2), None]
    chosen = frozenset(axes)
    lo, hi = list(native_lo), list(native_hi)
    extra = []; values = []; x = []; y = []

    def var(a, b):
        i = len(lo)
        lo.append(a); hi.append(b)
        return i

    def row(terms, a=-np.inf, b=np.inf):
        i = len(extra)
        for j, q in terms:
            x.append(i); y.append(j); values.append(q)
        extra.append((a, b))

    lambdas = {i: var(1, cap//2) for i in axes}
    positive = {i: [] for i in axes}; negative = {i: [] for i in axes}
    for j, term in enumerate(terms):
        diagonal = isinstance(term, int)
        ports = [term] if diagonal and term in chosen else (
            [v for v in term if v in chosen] if isinstance(term, tuple) else [])
        if not ports:
            continue
        a = var(-cap-cap//2, cap) if diagonal else var(-cap, cap)
        rp, rm = var(0, 1), var(0, 1)
        row(((j, 1), (a, -2), (rp, 1), (rm, -1)), 0, 0)  # q=2a-r
        row(((rp, 1), (rm, 1)), b=1)
        if diagonal:
            h = lambdas[term]
            row(((a, 1), (h, 1)), -cap, cap)
            row(((a, 1), (rp, -1), (rm, 1), (h, 1)), -cap, cap)
        else:
            row(((a, 1), (rp, -1), (rm, 1)), -cap, cap)
        for i in ports:
            if diagonal:
                positive[i] += [(rp, 1), (rm, -1)]
                negative[i] += [(rp, -1), (rm, 1)]
            else:
                positive[i].append((rp, 1)); negative[i].append((rm, 1))
    for i, L in lambdas.items():
        row((*positive[i], (L, -2)), b=-1)
        row((*negative[i], (L, -2)), b=-1)
    A = coo_matrix((values, (x, y)), shape=(len(extra), len(lo))).tocsr()
    low, high = np.asarray(extra, dtype=float).T if extra else (np.empty(0), np.empty(0))
    return A, low, high, np.asarray(lo, dtype=np.int64), np.asarray(hi, dtype=np.int64)


def solve_routed_master(F, rhs, eq, lo, hi, n, axes, cap, seconds, *, backend="highs", hint=None):
    A, lower, upper, lbox, rbox = guard_rows(n, axes, cap, lo, hi)
    extras = len(lbox)-len(lo)
    def extend(rows):
        return hstack((csr_matrix(rows), csr_matrix((len(rows), extras))), format="csr")
    C = vstack((extend(F), extend(eq), A), format="csr")
    lower = np.r_[rhs, np.zeros(len(eq)), lower]
    upper = np.r_[np.full(len(rhs), np.inf), np.zeros(len(eq)), upper]
    if backend == "highs":
        result = milp(np.zeros(len(lbox)), integrality=np.ones(len(lbox)), bounds=Bounds(lbox, rbox),
                      constraints=LinearConstraint(C, lower, upper),
                      options={"threads": 1, "time_limit": seconds, "node_limit": 12000})
        return SimpleNamespace(x=result.x[:len(lo)] if result.x is not None else None, status=int(result.status))
    if backend != "scip":
        raise ValueError("unknown integer route backend")
    from pyscipopt import Model, quicksum
    model = Model("integer_two_view_guard_fit")
    try:
        model.hideOutput()
        model.setRealParam("limits/time", seconds)
        model.setRealParam("limits/memory", 384.)
        model.setIntParam("parallel/maxnthreads", 1)
        model.setLongintParam("limits/nodes", 20000)
        model.setIntParam("limits/solutions", 1)
        variables = [model.addVar(vtype="I", lb=int(a), ub=int(b)) for a,b in zip(lbox, rbox)]
        for i, (a, b) in enumerate(zip(lower, upper)):
            st, en = C.indptr[i:i+2]
            expr = quicksum(float(C.data[k])*variables[int(C.indices[k])] for k in range(st, en))
            if a == b:
                model.addCons(expr == a)
            else:
                if np.isfinite(a):
                    model.addCons(expr >= a)
                if np.isfinite(b):
                    model.addCons(expr <= b)
        if hint is not None:
            v = np.clip(np.rint(hint), lo, hi)
            order = np.argsort(np.abs(v-hint))[:20]
            if hasattr(model, "createPartialSol"):
                sol = model.createPartialSol()
                for i in order:
                    model.setSolVal(sol, variables[int(i)], float(v[i]))
                model.addSol(sol)
        model.optimize()
        solution = None
        if model.getNSols():
            solution = np.asarray([model.getVal(v) for v in variables[:len(lo)]])
        return SimpleNamespace(x=solution, status=str(model.getStatus()))
    finally:
        model.freeProb()
