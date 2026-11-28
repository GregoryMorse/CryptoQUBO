"""Find a fixed-section separator on count states and lift it exactly."""

import argparse
from fractions import Fraction
from pathlib import Path
import sys
import time
import warnings

import numpy as np
from scipy.optimize import OptimizeWarning, linprog

ROOT=Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0,str(ROOT))

from compiler.repeated_radix_chamber import canonical,chamber_words,decoder_blocks,lift_ordered_penalty,mirrored_quadratic_dimension
from sat_qubo.shared_inverse_leaf import metrics,restrict_coefficients,verify_shared_leaf
from scripts.polish_streaming_fixed_leaf import atomic_json,features
from scripts.probe_collective_rechart_teacher import exact_zero_parameterization
from scripts.probe_routed_leaf_separator import semantic_minimum
from scripts.search_adaptive_inverse_section import legacy


def separate(source,words,point,deadline):
    # Work on a bounded chunk of count states, not a feature matrix for the cube.
    bad = []
    low_invalid = None
    exact = np.issubdtype(point.dtype,np.integer)
    for start in range(0,len(words),4096):
        if time.monotonic()>=deadline:
            return None,None
        chunk = words[start:start+4096]
        rows = features(chunk,source['variables'])[1].astype(point.dtype)
        rhs = semantic_minimum(source,chunk)
        energy = rows@point
        at = np.flatnonzero(energy<rhs-(0 if exact else 1e-7))
        bad.extend((energy[i]-rhs[i],int(chunk[i])) for i in at)
        if bad:
            bad = sorted(bad)[:256]
        if np.any(rhs):
            q = energy[rhs!=0].min().item()
            low_invalid = q if low_invalid is None else min(q,low_invalid)
    return [w for _,w in bad],low_invalid


def probe(source,cap,seconds):
    n,m = source['variables'],source['modulus']
    blocks = decoder_blocks(source)
    words = np.asarray(sorted(chamber_words(blocks)),dtype=np.uint64)
    care = {canonical(w,blocks) for _,_,w in source['verification']['witnesses']}
    if len(care)!=m-1 or np.any(semantic_minimum(source,sorted(care))):
        raise ValueError('ordering the blocks must preserve every selected inverse pair')
    Z = features(sorted(care),n)[1].astype(np.int64)
    d = Z.shape[1]
    report = dict(status='bounded_no_chamber_candidate',modulus=m,variables=n,
                  chamber_states=len(words),cube_states=1<<n,blocks=blocks,witness_count=len(care),trials=[])
    active = set(care)|{canonical(w^(1<<i),blocks) for w in care for i in range(n)}
    deadline = time.monotonic()+seconds
    fit = None
    for _ in range(14):
        left = deadline-time.monotonic()
        if left<.5:
            break
        a = sorted(active)
        F = features(a,n)[1].astype(float)
        rhs = semantic_minimum(source,a)
        # Maximize a chamber-only gap under a raw coefficient box; then
        # measure the exact price of extending the model outside the chamber.
        with warnings.catch_warnings():
            warnings.simplefilter('ignore',OptimizeWarning)
            lp = linprog(np.r_[np.zeros(d),-1.],A_ub=np.c_[-F,rhs],b_ub=np.zeros(len(F)),
                         A_eq=np.c_[Z,np.zeros(len(Z))],b_eq=np.zeros(len(Z)),
                         bounds=[(-cap,cap)]*d+[(0,2*cap)],method='highs',
                         options={'threads':1,'time_limit':min(3.5,left)})
        row = dict(active=len(F),lp_status=int(lp.status),unscaled_gap=None)
        report['trials'].append(row)
        if lp.status!=0 or lp.x[-1]<1e-8:
            break
        row['unscaled_gap'] = float(lp.x[-1])
        point = lp.x[:-1]/lp.x[-1]
        bad,_ = separate(source,words,point,deadline)
        if bad==[]:
            fit = point
            break
        if not bad or not set(bad)-active:
            break
        active.update(bad)
    if fit is None:
        return report
    return exact_lift(source,words,Z,fit,deadline,report)


def exact_lift(source,words,Z,fit,deadline,report):
    d = Z.shape[1]
    _,_,z = exact_zero_parameterization(Z)
    # Reconstruction annihilates every chosen zero exactly before any full
    # cube claim. Only the sorted words need to be checked before lifting.
    D = z['denominator']
    best = None
    for scale in (64,1024,16384,262144):
        q = [0]*d
        t = [round(float(fit[i])*scale) for i in z['free_columns']]
        for i,v in zip(z['free_columns'],t):
            q[i]=D*v
        for i,row in zip(z['pivot_columns'],z['integer_reduced_rows']):
            q[i]=-sum(a*b for a,b in zip(row,t))
        if sum(map(abs,q))>=1<<49:
            continue
        q = np.asarray(q,dtype=np.int64)
        if np.any(Z@q):
            raise AssertionError('exact chamber witness reconstruction failed')
        bad,gap = separate(source,words,q,deadline)
        if bad!=[] or not gap:
            continue
        cand,guards = lift_ordered_penalty(dict(source,coefficients=q.tolist()),gap=int(gap))
        rank = Fraction(metrics(cand)['maxQ'],gap)
        if best is None or rank<best[0]:
            best = rank,cand,guards,int(gap),Fraction(int(np.max(np.abs(q))),gap)
    if best:
        rank,cand,guards,gap,raw = best
        audit = verify_shared_leaf(cand)
        assert audit['invalid_semantic_gap']>=gap
        report.update(status='verified_chamber_lift_rational',candidate=cand,verification=audit,guards=guards,
                      normalized_block_only_cap=str(raw),normalized_compiled_cap=str(rank),exact_gap=gap)
    return report


def mirror_invariance(n,blocks):
    # Complement and reverse each same-weight block. Both residues negate
    # on a centered decoder, but sorted count representatives remain sorted.
    aliases = [None]*n
    for group in blocks:
        for i,j in zip(group,reversed(group)):
            aliases[i] = j,1,-1
    d = n*(n+1)//2+1
    eye = np.eye(d,dtype=np.int64)
    transformed = np.asarray([restrict_coefficients(row.tolist(),aliases,n) for row in eye],dtype=np.int64).T
    sym = eye-transformed
    return sym[np.any(sym,axis=1)]


def adaptive_probe(source,cap,seconds):
    n,m=source['variables'],source['modulus']
    if any((2*source[s+'_offset']+sum(source[s+'_weights']))%m for s in ('left','right')):
        raise ValueError('mirror chart needs a centered decoder')
    blocks=decoder_blocks(source)
    words=np.asarray(sorted(chamber_words(blocks)),dtype=np.uint64)
    sym=mirror_invariance(n,blocks)
    groups={k:[] for k in range(1,(m+1)//2)}
    for lo in range(0,len(words),4096):
        w=words[lo:lo+4096]
        B=features(w,n)[0]
        u,v=[(source[s+'_offset']+B@np.asarray(source[s+'_weights']))%m for s in ('left','right')]
        for word,l,r in zip(w,u,v):
            if 0<l<(m+1)//2 and l*r%m==1:
                groups[int(l)].append(int(word))
    if not all(groups.values()):
        raise ValueError('count chart lost complete inverse coverage')
    sections={k:canonical(w,blocks) for k,_,w in source['verification']['witnesses'] if k in groups}
    assert set(sections)==set(groups) and all(w in groups[k] for k,w in sections.items())
    matrices={k:features(w,n)[1].astype(float) for k,w in groups.items()}
    cared=set(sections.values())
    active=cared|{canonical(w^(1<<i),blocks) for w in cared for i in range(n)}
    active.update(map(int,np.random.default_rng(m).choice(words,size=min(128,len(words)),replace=False)))
    report=dict(status='bounded_no_chamber_candidate',modulus=m,variables=n,mode='adaptive_mirror',cap=cap,
                chamber_states=len(words),cube_states=1<<n,blocks=blocks,paired_fibers=len(groups),trials=[],
                mirror_quadratic_dimension=mirrored_quadratic_dimension(blocks))
    deadline=time.monotonic()+seconds
    weights={k:1. for k in groups}
    d=sym.shape[1]
    reweight=0
    for step in range(12):
        use=sorted(sections.values())
        F=features(use,n)[1]
        weight={w:weights[k] for k,w in sections.items()}
        cost=np.asarray([weight[w] for w in use])@F
        rec=dict(epoch=step,witnesses=use,reweight=reweight,separation=[])
        report['trials'].append(rec)
        active.update(use)
        full=None
        for _ in range(10):
            left=deadline-time.monotonic()
            if left<1.:
                return report
            a=sorted(active)
            A=features(a,n)[1].astype(float)
            b=semantic_minimum(source,a)
            with warnings.catch_warnings():
                warnings.simplefilter('ignore',OptimizeWarning)
                lp=linprog(cost,A_ub=-A,b_ub=-b,A_eq=sym,b_eq=np.zeros(len(sym)),
                           bounds=[(-cap,cap)]*d,method='highs',options={'threads':1,'time_limit':min(4,left)})
            rec['separation'].append(dict(active=len(a),lp_status=int(lp.status),objective=None if lp.x is None else lp.fun))
            if lp.status!=0:
                return report
            bad,_=separate(source,words,lp.x,deadline)
            if bad==[]:
                full=lp.x
                break
            if not bad or not set(bad)-active:
                return report
            active.update(bad)
        if full is None:
            return report
        new,misses={},[]
        for k,words_k in groups.items():
            rates=matrices[k]@full
            i=min(range(len(words_k)),key=lambda j:(round(float(rates[j]),7),words_k[j]!=sections[k],words_k[j]))
            new[k]=words_k[i]
            if rates[i]>1e-7:
                misses.append(k)
        rec.update(uncovered=misses,switches=sum(new[k]!=sections[k] for k in groups))
        report['best_uncovered']=min(len(misses),report.get('best_uncovered',len(groups)))
        if not misses:
            Z=np.vstack((features(sorted(new.values()),n)[1].astype(np.int64),sym))
            return exact_lift(source,words,Z,full,deadline,report)
        if new==sections:
            reweight+=1
            if reweight>3:
                return report
            for k in misses:
                weights[k]+=2.**reweight
        sections=new
    return report


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('output',type=Path)
    p.add_argument('--modulus',type=int,choices=(71,73,79),required=True)
    p.add_argument('--seconds',type=int,choices=range(1,81),default=25)
    p.add_argument('--cap',type=int,choices=range(32,801),default=128)
    p.add_argument('--flexible',action='store_true')
    a=p.parse_args()
    if a.output.exists():
        p.error('fresh diagnostic receipt required')
    r=(adaptive_probe if a.flexible else probe)(legacy(a.modulus),a.cap,a.seconds)
    print(a.modulus,r['status'],r['chamber_states'],r.get('normalized_compiled_cap'),flush=True)
    atomic_json(a.output,r)
