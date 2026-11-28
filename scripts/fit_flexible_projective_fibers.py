"""Bounded complement-half fit with actual choices of inverse representatives."""

import argparse
from collections import Counter, defaultdict
from fractions import Fraction
import json
import math
from pathlib import Path
import sys
import time
import warnings

import numpy as np
from scipy.optimize import OptimizeWarning, linprog

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from compiler.projective_qubo import lift_matrix
from sat_qubo.shared_inverse_leaf import (SHARED_CATALOG, complement_shared_leaf, compile_shared_inverse_leaf,
    inverse_leaf_fingerprint, metrics, shared_leaf_rank, verify_shared_leaf)
from scripts.audit_gauge_free_leaf_caps import verify_bound
from scripts.compress_catalog_affine_ports import digest
from scripts.gray_half_cube_oracle import GrayHalfCubeOracle
from scripts.optimize_projective_leaf import half_rows, solve_master
from scripts.polish_streaming_fixed_leaf import atomic_json
from scripts.probe_routed_leaf_separator import FIELDS
from scripts.sweep_native_leaf_gauges import gauge_sweep


def inverse_fibers(chart):
    """All valid root-zero words, grouped by residue up to simultaneous negation."""
    n,m = chart["variables"],chart["modulus"]
    if m%2!=1 or n>20 or any((2*chart[s+"_offset"]+sum(chart[s+"_weights"]))%m for s in ("left","right")):
        raise ValueError("small, odd and complement-centered inverse chart required")
    out = defaultdict(list)
    axes = np.arange(n,dtype=np.int64)
    for i in range(0,1<<(n-1),8192):
        words = np.arange(i,min(i+8192,1<<(n-1)),dtype=np.int64)
        B = (words[:,None]>>axes)&1
        left,right = [(chart[s+"_offset"]+B@np.asarray(chart[s+"_weights"],dtype=np.int64))%m
                      for s in ("left","right")]
        ok = left*right%m==1
        for w,x in zip(words[ok],left[ok]):
            out[int(min(x,m-x))].append(int(w))
    return dict(out)


def menu_candidates(words, old, y, F, slots):
    """Retain the old warm-start words and add low-energy relaxed candidates."""
    levels = F@y
    novel = sorted((float(e),min((int(w)^i).bit_count() for i in old),int(w))
                   for w,e in zip(words,levels) if w not in old)
    return sorted(set(old)|{w for e,d,w in novel[:slots]})


def relaxed_fit(chart, root, oracle, active, Z, L, cap, deadline):
    n = chart["variables"]
    pairs = L[n:-1]
    c = pairs.shape[1]
    positive = np.c_[pairs,-np.ones(len(pairs))]
    negative = np.c_[-pairs,-np.ones(len(pairs))]
    trace = []
    y = None
    for _ in range(11):
        if deadline-time.monotonic()<.15:
            break
        F,rhs = half_rows(chart,root,active)
        with warnings.catch_warnings():
            warnings.simplefilter("ignore",OptimizeWarning)
            lp = linprog(np.r_[np.zeros(c),1.], A_ub=np.vstack((np.c_[-F,np.zeros(len(F))],positive,negative)),
                         b_ub=np.r_[-rhs,np.zeros(2*len(pairs))], A_eq=np.c_[Z,np.zeros(len(Z))], b_eq=np.zeros(len(Z)),
                         bounds=[(-cap*(n//2),cap*(n//2))]*c+[(0,cap)], method="highs",
                         options={"threads":1,"time_limit":max(.1,min(4,deadline-time.monotonic()))})
        if lp.status!=0:
            break
        y = lp.x[:-1]
        bad,audit = oracle.scan(L@y,deadline=deadline,batch=256)
        trace.append(dict(active=len(F),pair_cap=float(lp.x[-1]),scan=audit["status"]))
        fresh = set(bad or ())-active
        if not fresh:
            break
        active.update(fresh)
    return y,trace


def exact_real_projection(chart, root, oracle, y, L, chosen, all_valid, deadline):
    """Rational replay of a completed real fit, not an integer-catalog claim."""
    from scripts.probe_collective_rechart_teacher import exact_zero_parameterization
    F,_ = half_rows(chart,root,all_valid)
    tight = {w for w,e in zip(sorted(all_valid),F@y) if abs(e)<1e-7}
    Z,_ = half_rows(chart,root,chosen|tight)
    _,_,proof = exact_zero_parameterization(Z)
    free, pivots, D = proof["free_columns"],proof["pivot_columns"],proof["denominator"]
    n = chart['variables']
    best = None
    for scale in (64,1024,16384,262144,4194304):
        v = [0]*len(y)
        terms = [int(round(y[i]*scale)) for i in free]
        for i,a in zip(free,terms):
            v[i] = D*a
        for i,row in zip(pivots,proof["integer_reduced_rows"]):
            v[i] = -sum(int(row[j])*a for j,a in zip(free,terms))
        factor = math.gcd(*v)
        if not factor:
            continue
        v = [x//factor for x in v]
        if sum(map(abs,v)) >= 1<<46:
            continue
        exact = np.asarray(v,dtype=np.int64)
        q = L@exact
        if np.any(Z@exact):
            raise AssertionError("exact zero projection failed")
        bad,audit = oracle.scan(q,exact=True,deadline=deadline,batch=256)
        if bad is None:
            break
        if bad or audit["status"]!="verified" or not chosen<=set(audit["all_zero_words"]):
            continue
        gap = int(audit["minimum_invalid_energy"])
        rank = Fraction(int(np.max(np.abs(q[n:-1]))),gap), scale
        if best is None or rank<best[0]:
            best = rank,q,gap,audit
    if best is None:
        return None
    (pair_cap,scale),q,gap,audit = best
    trial = {**{k:chart[k] for k in FIELDS},"coefficients":q.tolist()}
    trial["verification"] = verify_shared_leaf(trial)
    gscan,child = gauge_sweep(trial)
    return dict(gap_denominator=gap, full_replay=audit, numerator_leaf=child, gauge_sweep=gscan,
                rational_rounding_scale=scale, normalized_maxQ=str(Fraction(metrics(child)["maxQ"],gap)),
                normalized_pair_cap=str(pair_cap))


def greedy_completion(chart,root,oracle,active,fixed,L,cap,saved,all_valid,stop):
    z = set(fixed)
    traces = []
    y = None
    for box in saved:
        branch = dict(fiber=box["fiber"],trials=[])
        traces.append(branch)
        best = None
        for w in box["menu"]:
            if stop-time.monotonic()<2.:
                break
            local = set(active)
            Z,_ = half_rows(chart,root,z|{w})
            v,path = relaxed_fit(chart,root,oracle,local,Z,L,cap,min(stop-.5,time.monotonic()+3))
            if not path:
                continue
            rec = dict(word=w,old_word=w in box["old_words"],**path[-1])
            branch["trials"].append(rec)
            active.update(local)
            if rec["scan"]=="verified":
                rank = (rec["pair_cap"],int(rec["old_word"]),w)
                if best is None or rank<best[0]:
                    best = rank,v
        if best is None:
            return traces,None,None
        rank,y = best
        z.add(rank[-1]); branch.update(chosen_word=rank[-1],chosen_pair_cap=rank[0])
        print("GREEDY",branch["fiber"],rank[0],rank[-1],flush=True)
    if y is None:
        return traces,None,None
    return traces,exact_real_projection(chart,root,oracle,y,L,z,all_valid,stop),z


def run(source, bound_receipt, release_count, slots, seconds, output, *, offset=0, greedy=False):
    n,m = source["variables"],source["modulus"]
    bound = verify_bound(source,bound_receipt)
    gauge = bound_receipt["gauge_for_audit"]
    chart = complement_shared_leaf(source,gauge)
    root,mask = n-1,(1<<n)-1
    pairs = lambda w:min(w,w^mask)
    fib = inverse_fibers(chart)
    by_word = {w:k for k,ws in fib.items() for w in ws}
    known = {pairs(w^gauge) for w in source["verification"]["all_zero_words"]}
    old = defaultdict(list)
    for w in sorted(known):
        old[by_word[w]].append(w)
    if set(old)!=set(fib) or len(old)!=(m-1)//2 or 0 not in known:
        raise ValueError("trusted chart lacks the complete complement fiber cover")
    beta = Counter()
    for w,v in bound_receipt["certificate"]["zero_multipliers"]:
        beta[by_word[pairs(w)]] += v
    priority = sorted((v,k) for k,v in beta.items() if v<0 and 0 not in old[k])
    released = [k for v,k in priority[offset:offset+release_count]]
    if len(released)!=release_count:
        raise ValueError("not enough eligible high-leverage fibers")
    chosen = set(released)
    fixed = {w for k,ws in old.items() if k not in chosen for w in ws}
    L, subset = lift_matrix(n,root)
    q = np.asarray(chart["coefficients"],dtype=np.int64)
    incumbent = q[subset]
    if np.any(L@incumbent!=q):
        raise ValueError("the verified warm seed is not a complement-half lift")
    prior_peak = max(map(abs,q[n:-1]))
    oracle = GrayHalfCubeOracle(dict(chart,width=n))
    Z,rhs0 = half_rows(chart,root,fixed)
    if np.any(rhs0):
        raise ValueError("pinned words lost validity")
    near,_ = oracle.scan(q.astype(float)/4,batch=950)
    active = set(near) | {w^(1<<i) for w in known for i in range(n)} | set(by_word)
    active = {pairs(w) for w in active}-fixed
    stop = time.monotonic()+seconds
    y, relaxation = relaxed_fit(chart,root,oracle,active,Z,L,prior_peak,min(stop,time.monotonic()+seconds*.30))
    if y is None:
        y = incumbent.astype(float)
    menus, saved = [],[]
    for k in released:
        F,rhs = half_rows(chart,root,fib[k])
        if np.any(rhs):
            raise ValueError("a flexible menu contains an invalid row")
        ws = menu_candidates(fib[k],old[k],y,F,slots)
        menus.append(half_rows(chart,root,ws)[0])
        saved.append(dict(fiber=k,dual_zero_weight=beta[k],available=len(fib[k]),old_words=old[k],menu=ws,
                          minimum_relaxed_energy=float((F@y).min())))
    stamp = digest(SHARED_CATALOG)
    report = dict(status="running",modulus=m,copies=0,source_shared_sha256=stamp,
                  parent_fingerprint=inverse_leaf_fingerprint(source),before_rank=shared_leaf_rank(source),
                  prior_fixed_witness_pair_bound=str(bound),relaxation=relaxation,profiles=[dict(axes=[],gauge=gauge)],
                  released=saved,held_words=sorted(fixed),candidate=None,trials=[],best_pair_cap=int(prior_peak))
    if relaxation:
        print("RELAX",m,release_count,offset,relaxation[-1],flush=True)
    if greedy:
        path,proof,z = greedy_completion(chart,root,oracle,active,fixed,L,prior_peak,saved,by_word,stop)
        report.update(greedy_path=path,rational_certificate=proof,
                      status="verified_rational" if proof else "bounded_no_exact_completion")
        if proof:
            report["changed_fibers_in_candidate"] = [k for k in released if not z.intersection(old[k])]
            print("RATIONAL",m,proof["normalized_maxQ"],proof["normalized_pair_cap"],
                  report["changed_fibers_in_candidate"],flush=True)
        atomic_json(output,report)
        return
    for ix in range(10):
        rem = stop-time.monotonic()
        if rem<.7 or len(active)>7600:
            break
        F,rhs = half_rows(chart,root,active)
        old_peak = report["best_pair_cap"]
        status, fits, lower = solve_master(F,rhs,Z,L,incumbent,old_peak,min(13,rem),ix,
                                          pair_only_width=n,witness_menus=menus)
        rec = dict(status=status,active=len(F),pair_cap=old_peak,lower=lower,scanned=[])
        report["trials"].append(rec)
        added = set()
        for v in fits:
            now = L@v
            peak = int(np.max(np.abs(now[n:-1])))
            if peak>=report["best_pair_cap"] and np.array_equal(v,incumbent):
                continue
            bad,audit = oracle.scan(now,exact=True,deadline=stop,batch=450)
            rec["scanned"].append(dict(pair_cap=peak,status=audit["status"]))
            if bad is None:
                break
            if bad:
                added.update(pairs(w) for w in bad)
                continue
            zeros = set(audit["all_zero_words"])
            if not fixed<=zeros or any(not zeros.intersection(z["menu"]) for z in saved):
                raise AssertionError("held or selected representative was not preserved")
            trial = {**{k:chart[k] for k in FIELDS},"coefficients":now.tolist()}
            trial["verification"] = verify_shared_leaf(trial)
            trial["metrics"] = metrics(trial)
            incumbent = v
            report["best_pair_cap"] = peak
            report["half_chart_certificate"] = trial
            new_zeros = {pairs(w) for w in zeros}
            rec["changed_fibers"] = [k for k in released if not new_zeros.intersection(old[k])]
            gscan, child = gauge_sweep(trial)
            child.update(construction_type="integer_projective_flexible_inverse_fibers",source_variables=n,
                         global_minimality_proved=False,uniform_linear_recurrence_proved=False)
            rec["gauge_sweep"] = gscan
            if shared_leaf_rank(child)<shared_leaf_rank(report["candidate"] or source):
                report["candidate"] = child
                report["cap"] = metrics(child)["maxQ"]
                report["profiles"] = [dict(axes=[],gauge=gauge^gscan["winning_gauge"])]
                report["changed_fibers_in_candidate"] = rec["changed_fibers"]
                print("VERIFIED",m,n,report["cap"],rec["changed_fibers"],flush=True)
            break
        fresh = added-active
        active.update(fresh)
        print("REPS",release_count,offset,ix,status,len(fresh),len(rec["scanned"]),flush=True)
        atomic_json(output,report)
        if status=="optimal" and not fresh and old_peak==report["best_pair_cap"]:
            break
    report["status"] = "verified" if report["candidate"] is not None else "bounded_no_verified_improvement"
    atomic_json(output,report)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("output",type=Path)
    p.add_argument("--modulus",type=int,choices=(59,67),default=67)
    p.add_argument("--release",type=int,choices=range(1,15),default=4)
    p.add_argument("--offset",type=int,choices=range(13),default=0)
    p.add_argument("--alternatives",type=int,choices=range(1,20),default=8)
    p.add_argument("--seconds",type=int,choices=range(1,101),default=68)
    p.add_argument("--greedy-real",action="store_true")
    a = p.parse_args()
    if a.output.exists():
        p.error("fresh bounded receipt required")
    dual = json.loads((ROOT/"research_results/compact_campaign_20261001/round2804/gauge_invariant_caps.json").read_bytes())
    witness = next(r for r in dual["records"] if r["modulus"]==a.modulus)
    stamp = digest(SHARED_CATALOG)
    run(compile_shared_inverse_leaf(a.modulus),witness,a.release,a.alternatives,a.seconds,a.output,
        offset=a.offset,greedy=a.greedy_real)
    if digest(SHARED_CATALOG)!=stamp:
        raise ValueError("catalog changed during the fit")


if __name__ == "__main__":
    main()
