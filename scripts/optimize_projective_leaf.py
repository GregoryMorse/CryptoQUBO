"""Warm-start the integral complement-half coefficient fit of a catalog leaf."""

import argparse
from pathlib import Path
import sys
import time

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from compiler.projective_qubo import lift_matrix, project_word
from sat_qubo.shared_inverse_leaf import (SHARED_CATALOG, complement_shared_leaf, compile_shared_inverse_leaf,
    inverse_leaf_fingerprint, metrics, shared_leaf_rank, verify_shared_leaf)
from scripts.compress_catalog_affine_ports import digest
from scripts.gray_half_cube_oracle import GrayHalfCubeOracle
from scripts.polish_streaming_fixed_leaf import atomic_json, features
from scripts.probe_routed_leaf_separator import FIELDS, semantic_minimum


def half_rows(chart, root, words):
    n = chart["variables"]
    mask = (1<<n)-1
    canonical = np.array(sorted({int(w)^mask if int(w)>>root&1 else int(w) for w in words}), dtype=np.uint64)
    sliced = [project_word(w,n,root) for w in canonical]
    F = features(sliced,n-1)[1][:,:-1].astype(np.int64)
    return F, semantic_minimum(chart, canonical).astype(np.int64)


def solve_master(F, rhs, Z, L, incumbent, cap, seconds, epoch, *, kernel=None, radius=None,
                 pair_only_width=None, witness_menus=(), warm_enabled=True, partial_hint=None):
    from pyscipopt import Model, quicksum
    checked = L if pair_only_width is None else L[pair_only_width:-1]
    if not warm_enabled and (kernel is not None or witness_menus):
        raise ValueError("cold coefficient fits require a fixed witness set and native coordinates")
    if kernel is None:
        T, origin = np.eye(len(incumbent),dtype=np.int64), np.zeros_like(incumbent)
        seed = incumbent
        bound = cap if pair_only_width is None else cap*(pair_only_width//2)
    else:
        if radius is None or np.any(Z@kernel.T):
            raise ValueError("local integer-coordinate mode needs an exact zero kernel")
        T, origin = kernel.T, incumbent
        seed, bound = np.zeros(len(kernel),dtype=np.int64), radius
    M, requirements = F@T, rhs-F@origin
    native_rows, native_offset = checked@T, checked@origin
    model = Model("integer_complement_half_separator")
    try:
        model.hideOutput()
        model.setRealParam("limits/time", seconds)
        model.setRealParam("limits/memory", 384.)
        model.setIntParam("parallel/maxnthreads", 1)
        model.setIntParam("randomization/randomseedshift", epoch)
        model.setLongintParam("limits/nodes", 24000)
        if not warm_enabled:
            model.setIntParam("limits/solutions", 1)
        variables = [model.addVar(vtype="I", lb=-bound, ub=bound) for _ in seed]
        peak = model.addVar(vtype="I", lb=1, ub=cap)

        def expr(row):
            return quicksum(int(row[i])*variables[int(i)] for i in np.flatnonzero(row))
        for row, value in zip(M,requirements):
            if np.any(row):
                model.addCons(expr(row) >= int(value))
            elif value > 0:
                raise ValueError("supplied incumbent misses a constant energy row")
        if kernel is None:
            for row in Z:
                if np.any(row):
                    model.addCons(expr(row) == 0)
        for row, offset in zip(native_rows,native_offset):
            if np.any(row):
                native = expr(row)+int(offset)
                model.addCons(native <= peak)
                model.addCons(-native <= peak)
            elif offset:
                model.addCons(peak >= abs(int(offset)))
        choices = []
        for menu in witness_menus:
            witness = [model.addVar(vtype="B") for _ in menu]
            model.addCons(quicksum(witness) == 1)
            levels = menu@incumbent
            if not len(levels) or levels.min()!=0:
                raise ValueError("a warm incumbent must cover every flexible fiber")
            for row, offset, chosen, level in zip(menu@T,menu@origin,witness,levels):
                if np.any(row):
                    indicator = model.addConsIndicator(expr(row) <= -int(offset),binvar=chosen)
                    choices.append((model.getSlackVarIndicator(indicator),max(0,int(level))))
                elif offset > 0:
                    model.addCons(chosen == 0)
            choices.extend(zip(witness,[int(i==levels.argmin()) for i in range(len(levels))]))
        model.setObjective(peak)
        if warm_enabled:
            warm = model.createSol()
            for v, q in zip(variables,seed):
                model.setSolVal(warm,v,int(q))
            for v, value in choices:
                model.setSolVal(warm,v,value)
            model.setSolVal(warm,peak,int(np.max(np.abs(checked@incumbent))))
            if not model.addSol(warm):
                raise ValueError("verified warm point was not accepted into the coefficient model")
        elif partial_hint is not None:
            hint = np.clip(np.rint(partial_hint),-bound,bound)
            order = np.argsort(np.abs(partial_hint-hint))[:24]
            partial = model.createPartialSol()
            for i in order:
                model.setSolVal(partial,variables[int(i)],int(hint[i]))
            model.addSol(partial)
        model.optimize()
        proposed = []
        for sol in model.getSols()[:12]:
            raw = np.array([model.getSolVal(sol,v) for v in variables])
            y = np.rint(raw).astype(np.int64)
            x = origin+T@y
            if (np.max(np.abs(raw-y), initial=0)>1e-6 or np.any(F@x<rhs) or np.any(Z@x) or
                    np.max(np.abs(checked@x)) > cap or any((menu@x).min()!=0 for menu in witness_menus)):
                raise ValueError("integer optimizer returned a point that violates the exact master")
            proposed.append(x)
        proposed.sort(key=lambda r:int(np.max(np.abs(checked@r))))
        lower = float(model.getDualbound())
        return str(model.getStatus()), proposed, lower if np.isfinite(lower) else None
    finally:
        model.freeProb()


def run(source, root, gauge, seconds, slice_seconds, output, source_sha, kernel_radius=None, pair_only=False):
    n,m = source["variables"],source["modulus"]
    zero = source["verification"]["all_zero_words"]
    mask = (1<<n)-1
    if (n>18 or any((2*source[s+"_offset"]+sum(source[s+"_weights"]))%m for s in ("left","right"))
            or {w^mask for w in zero}!=set(zero)):
        raise ValueError("bounded complement-certified affine chart required")
    if gauge is None:
        gauge = min(zero,key=lambda w:(metrics(complement_shared_leaf(source,w))["maxQ"],w))
    if gauge not in zero:
        raise ValueError("gauge origin must be a pinned zero")
    chart = complement_shared_leaf(source, gauge)
    known = {w^gauge for w in zero}
    L, subset = lift_matrix(n,root)
    q0 = np.asarray(chart["coefficients"],dtype=np.int64)
    incumbent = q0[subset]
    if np.any(L@incumbent != q0):
        raise ValueError("seed does not belong to the exact native zero-field image")
    Z, rhs0 = half_rows(chart,root,known)
    if np.any(rhs0):
        raise ValueError("a pinned witness lost residue coverage under the gauge")
    oracle = GrayHalfCubeOracle(dict(chart,width=n))
    near,_ = oracle.scan(q0.astype(float)/4,batch=800)
    active = set(near)|{w^(1<<i) for w in known for i in range(n)}
    active -= known
    deadline = time.monotonic()+seconds
    kernel = None
    if kernel_radius is not None:
        from scripts.probe_routed_leaf_separator import lattice_basis
        kernel = lattice_basis(Z)
    result = dict(status="running", modulus=m, copies=0, source_shared_sha256=source_sha,
                  parent_fingerprint=inverse_leaf_fingerprint(source), root=root,
                  integer_native_dimension=len(q0)-1, half_coefficient_dimension=len(incumbent),
                  before_rank=shared_leaf_rank(source), trials=[], profiles=[dict(axes=[],gauge=gauge)], candidate=None,
                  kernel_radius=kernel_radius,kernel_dimension=len(kernel) if kernel is not None else None,
                  pair_only_objective=pair_only,best_pair_cap=None)
    current = chart
    def score(e):
        return max(map(abs,e["coefficients"][n:-1])) if pair_only else metrics(e)["maxQ"]
    def order(e):
        return score(e), shared_leaf_rank(e)
    for epoch in range(10):
        left = deadline-time.monotonic()
        if left<.7 or len(active)>7500:
            break
        F, rhs = half_rows(chart,root,active)
        cap = score(current)
        status, proposals, lower = solve_master(F,rhs,Z,L,incumbent,cap,min(left,slice_seconds),epoch,
                                                 kernel=kernel,radius=kernel_radius,
                                                 pair_only_width=n if pair_only else None)
        step = dict(epoch=epoch, active_half_rows=len(F), status=status, previous_peak=cap,
                    proposals=len(proposals), numerical_relaxation_bound=lower, checked=[])
        result["trials"].append(step)
        fresh = set()
        for y in proposals:
            q = L@y
            trial = {**{k:chart[k] for k in FIELDS},"coefficients":q.tolist()}
            if order(trial) >= order(current):
                continue
            bad, audit = oracle.scan(q, exact=True, batch=512, deadline=deadline)
            step["checked"].append(dict(maxQ=metrics(trial)["maxQ"], status=audit["status"]))
            if bad is None:
                break
            if bad:
                fresh.update(bad)
                continue
            if not known <= set(audit["all_zero_words"]):
                raise ValueError("zero-lattice equality did not replay")
            trial.update(construction_type="integer_projective_half_cube_refit",source_variables=n,
                         uniform_linear_recurrence_proved=False,global_minimality_proved=False)
            trial["metrics"] = metrics(trial)
            trial["verification"] = verify_shared_leaf(trial)
            current, incumbent = trial, y
            if pair_only:
                result["best_pair_cap"] = score(trial)
                result["pair_certificate"] = trial
                rank, word = min((shared_leaf_rank(complement_shared_leaf(trial,w)),w) for w in known)
                visible = complement_shared_leaf(trial,word)
                visible["verification"] = verify_shared_leaf(visible)
            else:
                visible, word = trial, 0
            if shared_leaf_rank(visible)<shared_leaf_rank(result["candidate"] or source):
                result["candidate"] = visible
                result["profiles"] = [dict(axes=[],gauge=gauge^word)]
                result["cap"] = metrics(visible)["maxQ"]
                print("VERIFIED",m,n,result["cap"],flush=True)
            break
        active.update(fresh)
        print("HALF",m,root,epoch,status,cap,len(step["checked"]),len(fresh),flush=True)
        atomic_json(output,result)
        if status=="optimal" and not fresh and score(current)==cap:
            break
    result["status"] = "verified" if result["candidate"] is not None else "bounded_no_verified_improvement"
    atomic_json(output,result)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("output",type=Path)
    p.add_argument("--modulus",type=int,choices=(41,43,53,59,61,67),default=61)
    p.add_argument("--root",type=int)
    p.add_argument("--gauge",type=int)
    p.add_argument("--seconds",type=int,choices=range(1,121),default=75)
    p.add_argument("--slice-seconds",type=int,choices=range(1,41),default=15)
    p.add_argument("--kernel-radius",type=int,choices=range(1,33))
    p.add_argument("--pair-only",action="store_true",help="optimize pair coefficients before trying all pinned-zero gauges")
    a = p.parse_args()
    if a.output.exists():
        p.error("fresh output required")
    stamp = digest(SHARED_CATALOG)
    source = compile_shared_inverse_leaf(a.modulus)
    root = source["variables"]-1 if a.root is None else a.root
    run(source,root,a.gauge,a.seconds,a.slice_seconds,a.output,stamp,a.kernel_radius,a.pair_only)
    if digest(SHARED_CATALOG)!=stamp:
        raise ValueError("source catalog changed during optimization")


if __name__=="__main__":
    main()
