"""Alternate whole-cube LP separation and least-energy inverse representatives."""

from fractions import Fraction
from itertools import combinations
import argparse
import json
from pathlib import Path
import sys
import time
import warnings

import numpy as np
from scipy.optimize import OptimizeWarning, linprog

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0,str(ROOT))

from compiler.projective_qubo import lift_matrix
from sat_qubo.modular_cache import DEFAULT_MODULAR_CACHE,load_modular_cache
from sat_qubo.shared_inverse_leaf import (SHARED_CATALOG,complement_shared_leaf,inverse_leaf_fingerprint,
    metrics,quotient_candidate,verify_shared_leaf)
from scripts.compress_catalog_affine_ports import digest
from scripts.fit_flexible_projective_fibers import exact_real_projection,inverse_fibers,relaxed_fit
from scripts.gray_half_cube_oracle import GrayHalfCubeOracle
from scripts.optimize_projective_leaf import half_rows
from scripts.polish_streaming_fixed_leaf import atomic_json


def legacy(modulus):
    src = quotient_candidate(modulus,load_modular_cache()[modulus,1,False])
    # The legacy quotient chooses coordinate signs from source word order.
    # Undo that gauge before comparing actual (unsigned) radix weights.
    g = sum((1<<i) for i,(x,y) in enumerate(zip(src['left_weights'],src['right_weights']))
            if max(x,y)>modulus//2)
    src = complement_shared_leaf(src,g)
    src['verification'] = verify_shared_leaf(src)
    return src


def chart_menu(source, maximum_transfer):
    yield 'legacy',source
    # Move one unit between nonunit digits, keeping the same
    # complete radix, width, symmetry of the two sides and exact sum p.
    n,m = source['variables'],source['modulus']
    h = n//2
    W = source['left_weights'][:h]
    if n!=2*h or W!=source['right_weights'][h:] or sum(W)!=m:
        return
    seen = {tuple(sorted(W))}
    profiles = []
    for a,b in combinations(range(h),2):
        if min(W[a],W[b])<=1:
            continue
        for step in (-1,1):
            V = list(W)
            V[a] += step; V[b] -= step
            key = tuple(sorted(V))
            if key in seen:
                continue
            high = 0
            for w in key:
                if w>high+1:
                    break
                high += w
            if high<m-1:
                continue
            seen.add(key)
            profiles.append((abs(b-a),-min(W[a],W[b]),a,b,step,V))
    if maximum_transfer and m==71:
        W67 = legacy(67)['left_weights'][:h]
        weights = [*W67[:-1],W67[-1]+4]
        profiles.append((-1,0,8,8,4,weights))
    for _,_,a,b,step,V in sorted(profiles)[:maximum_transfer]:
        yield f'transfer_{a}_{b}_{step}',dict(source,left_offset=0,right_offset=0,
                                     left_weights=tuple(V)+tuple([0]*h),right_weights=tuple([0]*h)+tuple(V))


def weighted_section_energy(chart, root, oracle, active, chosen, L, cap, deadline, weights=None):
    """Optimize a fixed section's energy with a separated nonnegative cube."""
    n,d = chart['variables'],L.shape[1]
    pair = L[n:-1]
    words = sorted(chosen)
    cared,_ = half_rows(chart,root,words)
    active.update(chosen)
    cost = cared.sum(axis=0) if weights is None else np.asarray([weights[w] for w in words])@cared
    log = []
    for _ in range(12):
        left = deadline-time.monotonic()
        if left<.05:
            break
        F,rhs = half_rows(chart,root,active)
        with warnings.catch_warnings():
            warnings.simplefilter('ignore',OptimizeWarning)
            model = linprog(cost,A_ub=np.vstack((-F,pair,-pair)),b_ub=np.r_[-rhs,np.full(2*len(pair),cap)],
                            bounds=[(-cap*(n//2),cap*(n//2))]*d,method='highs',
                            options={'threads':1,'time_limit':min(left,3.)})
        row = dict(active=len(F),status=int(model.status),section_energy=None)
        log.append(row)
        if model.status!=0:
            break
        bad,audit = oracle.scan(L@model.x,batch=288,deadline=deadline)
        row.update(section_energy=float(model.fun),cube=audit['status'])
        if bad==[]:
            if audit['status']!='verified':
                raise ValueError('complete separation expected')
            return model.x,log
        fresh = set(bad or ())-active
        if not fresh:
            break
        active.update(fresh)
    return None,log


def run_chart(source, raw, name, cap, seconds, teacher_style, *, reweights=0):
    n,m = raw['variables'],raw['modulus']; root = n-1
    mask = (1<<n)-1
    canon = lambda w:min(w,w^mask)
    initial_fibers = inverse_fibers(raw)
    if set(initial_fibers)!=set(range(1,(m+1)//2)):
        raise ValueError('candidate lost inverse-pair coverage')
    # The old polynomial ranks proposed words but is never used as a
    # certificate on a changed arithmetic chart.
    L,subset = lift_matrix(n,root)
    source_zero = set(source['verification']['all_zero_words'])
    old_anchor = min(source_zero)
    Q0 = np.asarray(complement_shared_leaf(source,old_anchor)['coefficients'],dtype=np.int64)
    if np.any(L@Q0[subset]!=Q0):
        raise ValueError('teacher outside complement-half image')
    teacher_chart = complement_shared_leaf(raw,old_anchor)
    tf = inverse_fibers(teacher_chart)
    seed = Q0[subset].astype(float)
    rng = np.random.default_rng(m+teacher_style)
    if teacher_style:
        seed += rng.normal(0,12*teacher_style,len(seed))
    anchors = tf[1]
    F,_ = half_rows(teacher_chart,root,anchors)
    anchor = anchors[int(np.argmin(F@seed))]^old_anchor
    chart = complement_shared_leaf(raw,anchor)
    fib = inverse_fibers(chart)
    all_valid = {w for words in fib.values() for w in words}
    original = {canon(w^anchor) for w in source_zero}
    # Materialize only semantic-valid rows (around two thousand at p=71).
    groups = {k:(words,half_rows(chart,root,words)[0]) for k,words in fib.items()}
    oracle = GrayHalfCubeOracle(dict(chart,width=n))
    existing = complement_shared_leaf(source,anchor)
    old = np.asarray(existing['coefficients'],dtype=np.int64)
    native_seed = old[subset].astype(float)
    if teacher_style:
        native_seed += rng.normal(0,12*teacher_style,len(seed))
    active = {canon(w^(1<<i)) for w in original for i in range(n)}|{0}
    active |= set(map(int,rng.choice(1<<root,size=min(256,1<<root),replace=False)))
    def select(v,prefer):
        ranks = {}
        section = []
        for k,(words,G) in groups.items():
            values = G@v
            if 0 in words:
                ix = words.index(0)
            else:
                old_word = prefer.get(k)
                ix = min(range(len(words)),key=lambda i:(round(float(values[i]),7), words[i]!=old_word,words[i]))
            ranks[k]=words[ix];section.append(float(values[ix]))
        return ranks,dict(zip(groups,section))
    chosen,_ = select(native_seed,{})
    deadline = time.monotonic()+seconds
    result = dict(status='bounded_no_exact_section',chart=name,modulus=m,variables=n,cap=cap,
                  source_parent_fingerprint=inverse_leaf_fingerprint(source),gauge=anchor,teacher_style=teacher_style,
                  valid_words=len(all_valid),fiber_sizes=sorted(map(len,fib.values())),epochs=[],rational_certificate=None)
    best_loss = None
    weights = {k:1. for k in groups}
    stages = 0
    for i in range(12):
        left = deadline-time.monotonic()
        if left<1.2:
            break
        y,trace = weighted_section_energy(chart,root,oracle,active,set(chosen.values()),L,cap,
                                            min(deadline-.5,time.monotonic()+min(left,8)),
                                            {w:weights[k] for k,w in chosen.items()} if stages else None)
        row = dict(epoch=i,section=sorted(chosen.values()),changed_from_legacy=len(set(chosen.values())-original),lp=trace)
        result['epochs'].append(row)
        if y is None:
            continue
        new, energies = select(y,chosen)
        missing = [k for k,e in energies.items() if e>1e-7]
        loss, misses = sum(energies.values()),len(missing)
        row.update(selected_loss=loss,uncovered=misses,uncovered_fibers=sorted(missing),
                   stages=stages,changed=sum(chosen[k]!=new[k] for k in new))
        if best_loss is None or (misses,loss)<best_loss:
            best_loss=misses,loss
            result.update(best_relaxed_loss=loss,best_uncovered=misses,best_partial_section=new)
        if misses==0 and min(energies.values())>=-1e-7:
            Z,_ = half_rows(chart,root,set(new.values()))
            fine,_ = relaxed_fit(chart,root,oracle,active,Z,L,cap,min(deadline-.2,time.monotonic()+4))
            cert = exact_real_projection(chart,root,oracle,fine if fine is not None else y,L,
                                         set(new.values()),all_valid,deadline)
            if cert:
                result.update(status='verified_rational',rational_certificate=cert,
                              changed_from_legacy=len(set(new.values())-original))
                break
        if chosen==new:
            if not missing or stages==reweights:
                break
            stages += 1
            for k in missing:
                weights[k] += 2.**stages
        chosen = new
    result['active_words'] = sorted(active)
    return result


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('output',type=Path)
    p.add_argument('--modulus',type=int,choices=(67,71,73,79),default=71)
    p.add_argument('--cap',type=int,choices=range(32,801),default=192)
    p.add_argument('--seconds-per-chart',type=int,choices=range(3,81),default=21)
    p.add_argument('--transfer',type=int,choices=range(7),default=3)
    p.add_argument('--teacher-style',type=int,choices=range(4),default=0)
    p.add_argument('--reweights',type=int,choices=range(5),default=0)
    a = p.parse_args()
    if a.output.exists():
        p.error('fresh output required')
    stamp,source_stamp = map(digest,(SHARED_CATALOG,DEFAULT_MODULAR_CACHE))
    source = legacy(a.modulus)
    receipt = dict(status='running',source_shared_sha256=stamp,legacy_source_sha256=source_stamp,charts=[])
    for name,c in chart_menu(source,a.transfer):
        row = run_chart(source,c,name,a.cap,a.seconds_per_chart,a.teacher_style,reweights=a.reweights)
        receipt['charts'].append(row)
        print(name,row['status'],row.get('best_relaxed_loss'),row.get('best_uncovered'),
              (row['rational_certificate'] or {}).get('normalized_maxQ'),flush=True)
        atomic_json(a.output,receipt)
    if (stamp,source_stamp)!=tuple(map(digest,(SHARED_CATALOG,DEFAULT_MODULAR_CACHE))):
        raise ValueError('live catalogs changed during the bounded probe')
    receipt['status']='finished_bounded_section_transfer'
    atomic_json(a.output,receipt)


if __name__=='__main__':
    main()
