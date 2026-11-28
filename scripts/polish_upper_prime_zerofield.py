"""Zero-field, complement-symmetric coefficient polish at unchanged native width."""

import argparse
import json
from itertools import combinations
from pathlib import Path
import sys,time

import numpy as np

ROOT=Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:sys.path.insert(0,str(ROOT))

# Resolve this campaign's local compiler before importing reusable research
# helpers, some of which are symlinks rooted in an older source snapshot.
from compiler.active_margin_lattice_rounding import candidates as lattice_candidates
from sat_qubo.modular_cache import DEFAULT_MODULAR_CACHE,load_modular_cache
from sat_qubo.shared_inverse_leaf import inverse_leaf_fingerprint,metrics,verify_shared_leaf
from scripts.admit_real_coordinate_gains import audit
from scripts.gray_half_cube_oracle import GrayHalfCubeOracle
from scripts.polish_streaming_fixed_leaf import (atomic_json,common_denominator_candidates,
    constant_bound_multiplier,features,physical_score,side_residues,thresholds)
from scripts.publish_signed_trit_circuit_gain import sha


def centered_rows(n):
    F=np.zeros((n,n*(n+1)//2+1),dtype=np.int8)
    for i in range(n):F[i,i]=2
    for j,(a,b) in enumerate(combinations(range(n),2),n):F[a,j]=F[b,j]=1
    return F


def legacy_seed(m,entry):
    L,R=tuple(entry[2]),tuple(entry[3]);q=tuple(map(int,entry[6]));n=len(L)+len(R)
    if entry[7] or sum(L)%m or sum(R)%m or np.any(centered_rows(n)@np.asarray(q,dtype=np.int64)):
        raise ValueError('reviewed complement-centered zero-field legacy leaf required')
    return dict(modulus=m,target=1,variables=n,auxiliary_bits=0,left_offset=0,right_offset=0,
                left_weights=(*L,*([0]*len(R))),right_weights=(*([0]*len(L)),*R),coefficients=q,
                interface='two_overlapping_linear_residue_decoders',legacy_disjoint_radix_entry=False)


def centered_witnesses(source):
    n,m=source['variables'],source['modulus'];full=(1<<n)-1
    Z=[];pairs=set()
    for a,b,w in sorted(verify_shared_leaf(source)['witnesses'],key=lambda r:(min(r[2].bit_count(),n-r[2].bit_count()),r[2])):
        if a in pairs:continue
        pairs.update((a,-a%m));Z.append(min(w,w^full))
    if len(pairs)!=m-1:raise ValueError('half-chart does not cover all negation pairs')
    return Z


def recover_lattice(inc,values,zero,field,active,left,right,width,m,oracle,deadline):
    from scripts.recover_dyadic_zero_lattice import full_smooth_kernel,reduce_basis
    Z=np.vstack((zero,field)).astype(np.int64)
    full=True;fallback=None
    try:
        try:B,proof=full_smooth_kernel(Z)
        except ValueError as e:
            from scripts.recondition_leaf_integer_lattice import primitive_rational_kernel_basis
            fallback=str(e);full=False
            rows=primitive_rational_kernel_basis(Z).tolist()
            if not rows or max(abs(v) for row in rows for v in row)>1000000:
                raise ValueError('primitive zero sublattice exceeded the coefficient guard')
            B=np.asarray(rows,dtype=np.int64)
        B,reduced=reduce_basis(B)
    except (ValueError,ImportError) as e:
        return inc,dict(status='lattice_unavailable',detail=str(e)),None
    report=dict(status='bounded_rounding_scan',dimension=len(B),full_kernel=full,
                fallback_reason=fallback,reduction=reduced,proposals=0,small_margin_passes=0)
    _,row=features(active,width);row=row.astype(np.int64)
    bound=thresholds(active,left,right,(len(left)-1).bit_length(),m,1).astype(np.int64)
    if len(row)>12000:
        take=np.argsort(np.minimum(row@values-bound,row@np.asarray(inc,np.int64)-bound),kind='stable')[:12000]
        row=row[take];bound=bound[take]
    best=inc;hint=None;hint_rank=None
    for v in lattice_candidates(B,inc,values,row,bound):
        if time.monotonic()>deadline:break
        report['proposals']+=1
        if physical_score(v)>=physical_score(best):continue
        arr=np.asarray(v,dtype=np.int64)
        if np.any(Z@arr):raise ValueError('integer zero-field and witness lattice lost')
        loss=np.maximum(bound-row@arr,0);penalty=(int(loss.sum()),int(loss.max(initial=0)),physical_score(v))
        if hint_rank is None or penalty<hint_rank:hint_rank=penalty;hint=v
        if np.any(loss):continue
        report['small_margin_passes']+=1
        bad,audit=oracle.scan(v,exact=True,deadline=deadline,early_violations=True)
        if not bad and audit['status']=='verified':best=v
    report['best_rounded_score']=physical_score(best)
    if hint_rank is not None:report['smallest_hint_active_row_violation']=hint_rank[:2]
    return best,report,hint


def run(m,output,seconds,lattice_recovery=False):
    import gurobipy as gp
    if m not in (67,71,73,79) or output.exists() or not 12<=seconds<=90:
        raise ValueError('fresh bounded upper-prime target required')
    source_sha=sha(DEFAULT_MODULAR_CACHE);entry=load_modular_cache()[m,1,False]
    source=legacy_seed(m,entry);n=source['variables'];half=(1<<n)-1
    inc=tuple(source['coefficients']);bound=physical_score(inc)[0]
    left,right=side_residues(entry[2],m),side_residues(entry[3],m)
    Z=centered_witnesses(source)
    _,zero=features(Z,n);field=centered_rows(n)
    oracle=GrayHalfCubeOracle(dict(source,width=n));R=int(constant_bound_multiplier(Z))
    report=dict(status='running',modulus=m,legacy_catalog_sha256=source_sha,
        source_fingerprint=inverse_leaf_fingerprint(source),before_score=physical_score(inc),
        zero_pairs_by_complement=len(Z),numerical_iterations=[],improved=False,proves_global_optimality=False)
    atomic_json(output,report);start=time.monotonic();end=start+seconds;hint=None
    with gp.Env(params={'OutputFlag':0,'ThreadLimit':1})as env,gp.Model('complement_centered_maxQ_polish',env=env)as model:
        model.Params.Threads=1;model.Params.SoftMemLimit=.9;model.Params.Method=1
        model.Params.FeasibilityTol=1e-8;model.Params.IntFeasTol=1e-8
        cap=model.addVar(lb=0,ub=bound);lims=np.array([bound]*(len(inc)-1)+[bound*R],dtype=float)
        q=model.addMVar(len(inc),lb=-lims,ub=lims);model.addConstr(q[:-1]<=cap);model.addConstr(-q[:-1]<=cap)
        model.addMConstr(zero.astype(float),q,'=',np.zeros(len(Z)))
        model.addMConstr(field.astype(float),q,'=',np.zeros(n));model.setObjective(cap)
        active=set()
        def add(words):
            keep=sorted({min(int(w),int(w)^half) for w in words}-active)
            if not keep:return 0
            _,F=features(keep,n);rhs=thresholds(keep,left,right,len(entry[2]),m,1)
            model.addMConstr(F.astype(float),q,'>',rhs.astype(float));active.update(keep);return len(keep)
        add(np.linspace(0,(1<<n)//2-1,768,dtype=np.uint64))
        for integer in (False,True):
            stop=end if integer else min(end,start+seconds*.44)
            if integer:
                q.VType=gp.GRB.INTEGER;cap.VType=gp.GRB.INTEGER;model.Params.MIPFocus=1;model.update()
                if hint is not None:q.VarHintVal=np.asarray(hint,float)
            for attempt in range(80):
                remain=stop-time.monotonic()-1.8
                if remain<.2:break
                model.Params.TimeLimit=remain if not integer else min(remain,5.0)
                if integer:
                    q.Start=np.asarray(inc,float);cap.Start=physical_score(inc)[0]
                model.optimize()
                row=dict(integer=integer,solver_status=int(model.Status),active_rows=len(active));report['numerical_iterations'].append(row)
                if not model.SolCount:break
                values=q.X;row['candidate_maximum']=float(cap.X)
                bad,check=oracle.scan(values,batch=320,deadline=stop,early_violations=True)
                row['scan_status']=check['status']
                if bad is None:break
                if bad:
                    if not add(bad):break
                    continue
                candidates=(tuple(int(round(x)) for x in values),) if integer else common_denominator_candidates(
                    values,zero,maximum=max(bound*max(1,R),1))
                for v in candidates:
                    if physical_score(v)>=physical_score(inc) or np.any(field@np.asarray(v,dtype=np.int64)):continue
                    bad2,verified=oracle.scan(v,exact=True,deadline=stop)
                    if bad2 or verified['status']!='verified' or not set(Z)<=set(verified['all_zero_words']):continue
                    inc=tuple(v);row['retained_integer_score']=physical_score(inc)
                    if integer:cap.UB=physical_score(inc)[0]-1
                    break
                if not integer and lattice_recovery:
                    report['verified_real_relaxation_coefficients']=values.tolist()
                    report['verified_real_relaxation_active_words']=sorted(active)
                    inc,report['conditioned_lattice_rounding'],hint=recover_lattice(
                        inc,values,zero,field,sorted(active),left,right,n,m,oracle,
                        min(end-3,time.monotonic()+11.0))
                    atomic_json(output,report)
                if not integer or 'retained_integer_score' not in row:break
    report.update(status='bounded_centered_polish_complete',after_score=physical_score(inc),
                  improved=physical_score(inc)<report['before_score'],seconds=time.monotonic()-start)
    if report['improved']:
        point=dict(source,coefficients=inc,construction_type='complement_centered_legacy_coefficient_polish')
        point['verification'],point['independent_scalar_audit']=audit(point)
        report['verified_candidate']=point
    if sha(DEFAULT_MODULAR_CACHE)!=source_sha:raise ValueError('source changed while polishing')
    atomic_json(output,report);print('UPPER_PRIME_POLISH',m,report['before_score'],report['after_score'],
                                    len(report['numerical_iterations']),flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--modulus',required=True,type=int)
    p.add_argument('--output',required=True,type=Path);p.add_argument('--seconds',default=32,type=float)
    p.add_argument('--lattice-recovery',action='store_true')
    a=p.parse_args();run(a.modulus,a.output,a.seconds,a.lattice_recovery)
