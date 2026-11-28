"""Conditional Hensel lift with decoded ANY-witness semantics.

Reuse a fully audited shared parent, add two high digits, and constrain only
its complete zero domain. Every child unit pair needs ONE zero representative,
not all redundant minterms. Outside that domain an exact parent penalty
restores soundness. This is a finite experiment, not a uniform compiler.
"""
from __future__ import annotations
import argparse
import json
import math
from pathlib import Path
import sys
import time
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:sys.path.insert(0,str(ROOT))
from sat_qubo.shared_inverse_leaf import verify_shared_leaf,metrics,compile_shared_inverse_leaf
from sat_qubo.modular_cache import _zero_auxiliary_terms,_zero_auxiliary_vector
from scripts.polish_streaming_fixed_leaf import features,common_denominator_candidates,atomic_json


def binary_control():
    return dict(modulus=2,target=1,variables=2,auxiliary_bits=0,
        left_offset=0,left_weights=(1,0),right_offset=0,right_weights=(0,1),
        coefficients=(-1,-1,0,2))


def conditional_geometry(parent,prime=3,chart='canonical',shears=0,domain='parent_zeros',center_child=False,shared_high_orbit=False):
    """Prove arithmetic coverage before asking for any quadratic separator."""
    if prime not in (2,3) or chart not in ('canonical','balanced') or type(shears) is not int or not 0<=shears<=2:
        raise ValueError('bounded binary/ternary experiment only')
    if domain not in ('parent_zeros','full_cube','semantic_parent'):raise ValueError('unknown semantic domain')
    m=parent['modulus'];power=m
    while power%prime==0:power//=prime
    if power!=1 or m<prime:raise ValueError('parent must be a positive prime power')
    audit=verify_shared_leaf(parent);old=parent['variables'];digits=prime-1;n=old+2*digits+shears
    if n>20:raise ValueError('finite lift limited to20 physical variables')
    modulus=prime*m;child=dict(modulus=modulus,target=1,variables=n,auxiliary_bits=0,
        interface='two_overlapping_linear_residue_decoders',legacy_disjoint_radix_entry=False,
        uniform_linear_recurrence_proved=False,global_minimality_proved=False,
        parent_modulus=m,parent_physical_variables=old,high_digit_bits=2*digits,
        inverse_shear_bits=shears,
        conditional_interface='complete parent zero domain; one witness per decoded child pair',
        parent_decoder_lift_chart=chart)
    child['search_domain']=domain
    if domain!='parent_zeros':
        if domain=='full_cube' and n>18:raise ValueError('dense full-cube diagnostic limited to18 variables')
        child['conditional_interface']='complete child cube; ANY decoded inverse representation; no old parent zero restriction'
    for side in ('left','right'):
        def lift(w):return (w-m if chart=='balanced' and w>m//2 else w)%modulus
        child[side+'_offset']=lift(parent[side+'_offset'])
        high=([m]*digits+[0]*digits) if side=='left' else ([0]*digits+[m]*digits)
        if shared_high_orbit:
            if prime!=3:raise ValueError('this shared high-trit experiment is ternary only')
            if side=='right':high[:digits]=[modulus-m]*digits
        # On every parent zero, X==Y mod prime for prime2/3. Thus
        # (X+m*t)(Y-m*t)==XY mod prime*m: m*(Y-X) and m*m vanish.
        # Orbit bits give nonlinear state freedom without zero decoder weights.
        high+=([m] if side=='left' else [modulus-m])*shears
        child[side+'_weights']=tuple(lift(w) for w in parent[side+'_weights'])+tuple(high)
        if center_child:
            if prime!=3:
                raise ValueError('unique odd-prime high-offset centering is a ternary option')
            centered=[delta for delta in range(prime)if(2*(child[side+'_offset']+m*delta)+sum(child[side+'_weights']))%modulus==0]
            if len(centered)!=1:
                raise ValueError('parent affine decoder must be centered modulo its modulus')
            child[side+'_offset']=(child[side+'_offset']+m*centered[0])%modulus
    if center_child:
        child['high_offset_centering_applied']=True
    child['shared_high_inverse_orbit']=bool(shared_high_orbit)
    child['auxiliary_bits']=sum(not a and not b for a,b in zip(child['left_weights'],child['right_weights']))
    if child['auxiliary_bits']:raise ValueError('this campaign bans hidden auxiliary ports')
    parent_words=np.arange(1<<old,dtype=np.uint64)
    parent_bits=((parent_words[:,None]>>np.arange(old,dtype=np.uint64))&1).astype(np.int8)
    px=(parent['left_offset']+parent_bits.astype(np.int64)@np.asarray(parent['left_weights']))%m
    py=(parent['right_offset']+parent_bits.astype(np.int64)@np.asarray(parent['right_weights']))%m
    semantically_valid=px*py%m==1
    zero_words=(parent_words[semantically_valid] if domain=='semantic_parent' else
        np.asarray(audit['all_zero_words'],dtype=np.uint64))
    words=(np.arange(1<<n,dtype=np.uint64) if domain=='full_cube' else
        (zero_words[:,None]+(np.arange(1<<(2*digits+shears),dtype=np.uint64)[None,:]<<old)).reshape(-1))
    if domain!='full_cube' and len(words)>(65536 if domain=='semantic_parent' else 16384):raise ValueError('conditional rows exceed declared cap')
    bits,matrix=features(words,n)
    if matrix.nbytes>(64 if domain=='full_cube' else 16)*2**20:raise ValueError('finite raw feature matrix exceeds declared cap')
    x=(child['left_offset']+bits.astype(np.int64)@np.asarray(child['left_weights']))%modulus
    y=(child['right_offset']+bits.astype(np.int64)@np.asarray(child['right_weights']))%modulus
    invalid=(x*y%modulus!=1).astype(np.int8)
    groups={int(a):np.flatnonzero((x==a)&(invalid==0)) for a in sorted(set(map(int,x[invalid==0])))}
    expected={a for a in range(modulus) if math.gcd(a,modulus)==1}
    if set(groups)!=expected:raise AssertionError('arithmetic high-digit lift misses child unit groups')
    for a,rows in groups.items():
        if not len(rows) or np.any(y[rows]!=pow(a,-1,modulus)):
            raise AssertionError('incorrect conditional inverse group')
    return dict(parent=parent,parent_audit=audit,leaf=child,words=words,matrix=matrix,
        invalid=invalid,groups=groups,left=x,right=y,domain=domain,
        complete_parent_semantically_valid_words=int((px*py%m==1).sum()))


def parent_penalty_vector(parent,n):
    c,linear,pairs=_zero_auxiliary_terms(parent['coefficients'],parent['variables'])
    return tuple(_zero_auxiliary_vector(c,list(linear)+[0]*(n-parent['variables']),pairs))


def restore_full_cube(g,conditional_coefficients):
    """Integer repair without assuming constraints outside the parent zeros."""
    leaf=dict(g['leaf']);n=leaf['variables'];q=tuple(conditional_coefficients)
    if len(q)!=1+n+n*(n-1)//2 or any(type(v) is not int for v in q):
        raise ValueError('complete integer quadratic vector required')
    if sum(map(abs,q))>=2**50:raise ValueError('unsafe coefficient sum')
    energy=g['matrix']@np.asarray(q,dtype=np.int64)
    if np.any(energy<g['invalid']):raise ValueError('unsound conditional polynomial')
    if any(not np.any(energy[rows]==0) for rows in g['groups'].values()):
        raise ValueError('a child group has no zero witness')
    p=parent_penalty_vector(g['parent'],n);repair=0
    for start in ([] if g['domain']!='parent_zeros' else range(0,1<<n,2048)):
        _bits,matrix=features(np.arange(start,min(start+2048,1<<n),dtype=np.uint64),n)
        pe=matrix.astype(np.int64)@np.asarray(p,dtype=np.int64)
        qe=matrix.astype(np.int64)@np.asarray(q,dtype=np.int64)
        if np.any(pe<0):raise AssertionError('parent nonnegativity lost in extension')
        outside=pe>0
        if np.any(outside):
            # Exact ceil((1-Q)/P) works for negative numerators too.
            bound=(1-qe[outside]+pe[outside]-1)//pe[outside]
            repair=max(repair,int(bound.max()))
    leaf['coefficients']=tuple(int(a+repair*b) for a,b in zip(q,p))
    leaf.update(parent_penalty_multiplier=repair,conditional_coefficients=q,
        parent_coefficients=g['parent']['coefficients'],any_valid_representation_per_unit_group=True)
    leaf['verification']=verify_shared_leaf(leaf);leaf['metrics']=metrics(leaf)
    return leaf


def separate_complete_cube(leaf,coefficients,maximum=256,deadline=None,exact=False):
    """Bounded-memory global energy oracle, O(1024*n^2) temporary features."""
    n=leaf['variables'];modulus=leaf['modulus'];coefficients=np.asarray(coefficients,dtype=np.int64 if exact else float)
    worst=[];violations=0
    for start in range(0,1<<n,1024):
        if deadline is not None and time.monotonic()>=deadline:raise TimeoutError('separation deadline')
        words=np.arange(start,min(start+1024,1<<n),dtype=np.uint64);bits,matrix=features(words,n)
        x=(leaf['left_offset']+bits.astype(np.int64)@np.asarray(leaf['left_weights']))%modulus
        y=(leaf['right_offset']+bits.astype(np.int64)@np.asarray(leaf['right_weights']))%modulus
        required=(x*y%modulus!=1).astype(np.int8);deficit=required-matrix@coefficients
        bad=np.flatnonzero(deficit>(0 if exact else 1e-7));violations+=len(bad)
        if len(bad)>maximum:bad=bad[np.argpartition(deficit[bad],-maximum)[-maximum:]]
        worst.extend((float(deficit[i]),int(words[i]),int(required[i])) for i in bad)
        worst=sorted(worst,reverse=True)[:maximum]
    return worst,int(violations)


def run(parent,output,prime=3,chart='canonical',seconds=75,cap=32,joint_only=False,shears=0,domain='parent_zeros',center_child=False,shared_high_orbit=False):
    import gurobipy as gp
    if not 1<=seconds<=100 or not 0<=cap<=64:raise ValueError('bounded tiny experiment required')
    started=time.monotonic();deadline=started+seconds;g=conditional_geometry(parent,prime,chart,shears,domain,center_child,shared_high_orbit)
    matrix=g['matrix'].astype(float);valid=np.flatnonzero(g['invalid']==0)
    report=dict(format='cryptoqubo.shared-prime-power-conditional-lift.v1',status='unresolved',
        parent_modulus=parent['modulus'],modulus=g['leaf']['modulus'],variables=g['leaf']['variables'],
        auxiliary_bits=0,chart=chart,conditional_rows=len(matrix),coefficient_variables=matrix.shape[1],
        complete_unit_groups=len(g['groups']),valid_representatives=len(valid),
        conditional_feature_matrix_bytes=g['matrix'].nbytes,stages=[],
        scope='fixed lifted parent decoder; ANY unit witness; unrestricted full-cube repair',
        coefficient_envelope=None if cap==0 else cap,joint_only=joint_only,
        inverse_shear_bits=shears,
        high_offset_centering_applied=bool(center_child),
        shared_high_inverse_orbit=bool(shared_high_orbit),
        search_domain=domain,parent_original_zero_words=len(g['parent_audit']['all_zero_words']),
        parent_all_decoded_valid_words=g['complete_parent_semantically_valid_words'],
        public_catalog_mutated=False,global_infeasibility_proved=False,uniform_recurrence_proved=False)
    if domain!='parent_zeros':report['scope']='fixed lifted decoders; complete child cube and ANY inverse representative; no old parent-zero restriction or penalty'
    best=None
    def optimize(model,q,limit,stage):
        stop=min(deadline,time.monotonic()+limit);seen=set();rounds=[]
        for _ in range(24):
            remaining=stop-time.monotonic()
            if remaining<=.05:break
            model.Params.TimeLimit=remaining;model.optimize()
            if domain!='semantic_parent' or not model.SolCount:break
            try:violations,count=separate_complete_cube(g['leaf'],q.X,deadline=stop)
            except TimeoutError:
                stage['separation_timeout']=True;break
            record=dict(numeric_status=int(model.Status),full_cube_violations=count,new_cuts=0)
            fresh=[(word,rhs) for _deficit,word,rhs in violations if word not in seen]
            if not count:
                stage['numeric_complete_cube_separated']=True;rounds.append(record);break
            if not fresh:record['repeated_numeric_violations']=True;rounds.append(record);break
            words=np.asarray([word for word,rhs in fresh],dtype=np.uint64);_bits,cut_matrix=features(words,g['leaf']['variables'])
            model.addMConstr(cut_matrix.astype(float),q,gp.GRB.GREATER_EQUAL,np.asarray([rhs for word,rhs in fresh],dtype=float))
            seen.update(map(int,words));record['new_cuts']=len(fresh);rounds.append(record)
        if rounds:stage['complete_cube_separation_rounds']=rounds
        return domain!='semantic_parent' or stage.get('numeric_complete_cube_separated',False)
    def accept(values,selected):
        nonlocal best
        for candidate in common_denominator_candidates(values,g['matrix'][selected],maximum=100000,denominator_limit=512):
            energy=g['matrix']@np.asarray(candidate,dtype=np.int64)
            if np.any(energy<g['invalid']) or any(not np.any(energy[rows]==0) for rows in g['groups'].values()):continue
            try:leaf=restore_full_cube(g,candidate)
            except ValueError:continue  # A numerical point is never an integer certificate.
            score=(leaf['metrics']['maxQ'],leaf['metrics']['nnz'],leaf['metrics']['L1'])
            if best is None or score<(best['metrics']['maxQ'],best['metrics']['nnz'],best['metrics']['L1']):best=leaf
            return True
        return False
    with gp.Env(empty=True) as env:
        env.setParam('OutputFlag',0);env.setParam('ThreadLimit',1);env.start()
        selections=[('all_valid_zeros',valid)]
        for ordering in ('first','last','minimum_popcount','maximum_popcount'):
            selected=[]
            for rows in g['groups'].values():
                if ordering=='first':i=rows[0]
                elif ordering=='last':i=rows[-1]
                else:
                    populations=[int(g['words'][i]).bit_count() for i in rows]
                    i=rows[int(np.argmin(populations) if ordering.startswith('minimum') else np.argmax(populations))]
                selected.append(int(i))
            selections.append((ordering,np.asarray(selected,dtype=np.int64)))
        for name,selected in ([] if joint_only else selections):
            if time.monotonic()>=deadline or best is not None:break
            with gp.Model('conditional_unbounded_LP_'+name,env=env) as model:
                model.Params.Threads=1;model.Params.Method=1;model.Params.SoftMemLimit=2
                model.Params.TimeLimit=min(5,deadline-time.monotonic());model.Params.FeasibilityTol=1e-9
                q=model.addMVar(matrix.shape[1],lb=-gp.GRB.INFINITY)
                model.addMConstr(matrix,q,gp.GRB.GREATER_EQUAL,g['invalid'].astype(float))
                model.addMConstr(matrix[selected],q,gp.GRB.EQUAL,np.zeros(len(selected)))
                model.setObjective(0);stage=dict(name=name,restriction='fixed zero face, not all ANY selections')
                separated=optimize(model,q,min(5,deadline-time.monotonic()),stage)
                stage.update(numeric_status=int(model.Status),solutions=int(model.SolCount),seconds=float(model.Runtime))
                if model.SolCount and separated:stage['integer_full_cube_certificate_recovered']=accept(q.X,selected)
                report['stages'].append(stage)
        if best is None and deadline-time.monotonic()>1:
            # A finite envelope permits explicit sound big-M rows. cap=0 instead
            # uses native unbounded-coefficient indicator constraints; no made-up
            # finite big-M, and no fixed internal W/prefix truth table.
            with gp.Model('conditional_ANY_zero_joint_feasibility',env=env) as model:
                model.Params.Threads=1;model.Params.SoftMemLimit=2;model.Params.TimeLimit=deadline-time.monotonic()
                model.Params.FeasibilityTol=1e-9;model.Params.IntFeasTol=1e-9
                q=model.addMVar(matrix.shape[1],lb=-cap if cap else -gp.GRB.INFINITY,
                    ub=cap if cap else gp.GRB.INFINITY)
                chosen=model.addMVar(len(valid),vtype=gp.GRB.BINARY)
                model.addMConstr(matrix,q,gp.GRB.GREATER_EQUAL,g['invalid'].astype(float))
                if cap:
                    maximum=cap*matrix[valid].sum(axis=1)
                    model.addConstr(matrix[valid]@q<=maximum*(1-chosen))
                else:
                    model.Params.PreSOS1BigM=0
                    scalar_q=q.tolist()
                    for k,row in enumerate(valid):
                        expression=gp.LinExpr(matrix[row].tolist(),scalar_q)
                        model.addGenConstrIndicator(chosen[k].item(),True,expression,gp.GRB.EQUAL,0)
                locations={int(row):i for i,row in enumerate(valid)}
                for rows in g['groups'].values():model.addConstr(chosen[[locations[int(i)] for i in rows]].sum()>=1)
                model.setObjective(0);stage=dict(name='ANY_zero_joint_feasibility',
                    conditional_continuous_coefficient_envelope=cap if cap else None,
                    restriction='fixed parent decoder; bounded coefficients' if cap else 'fixed parent decoder; unrestricted coefficients; solver-reported, not an exact global UNSAT certificate')
                separated=optimize(model,q,deadline-time.monotonic(),stage)
                stage.update(numeric_status=int(model.Status),solutions=int(model.SolCount),seconds=float(model.Runtime))
                if model.SolCount and separated:
                    selected=valid[np.flatnonzero(chosen.X>.5)]
                    stage['integer_full_cube_certificate_recovered']=accept(q.X,selected)
                report['stages'].append(stage)
    if best is not None:report.update(status='verified_finite_lift',best_certificate=best)
    report['seconds']=time.monotonic()-started
    atomic_json(output,report)
    print(dict(status=report['status'],modulus=report['modulus'],variables=report['variables'],
        unit_groups=report['complete_unit_groups'],metrics=best['metrics'] if best else None,seconds=report['seconds']),flush=True)
    return report


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--modulus',type=int,default=243)
    p.add_argument('--chart',choices=('canonical','balanced'),default='canonical')
    p.add_argument('--seconds',type=float,default=75);p.add_argument('--cap',type=int,default=32)
    p.add_argument('--joint-only',action='store_true',help='Control native indicator path directly')
    p.add_argument('--shears',type=int,choices=(0,1,2),default=0,help='Additional exact inverse-orbit digit bits')
    p.add_argument('--domain',choices=('parent_zeros','full_cube','semantic_parent'),default='parent_zeros')
    p.add_argument('--center-child',action='store_true',help='Center both ternary affine decoders by their unique high offsets')
    p.add_argument('--shared-high-orbit',action='store_true',help='Reuse the new high input trit with OPPOSITE weights in the other decoder; no extra bits')
    p.add_argument('--prime',type=int,choices=(2,3),default=3)
    p.add_argument('--control',action='store_true');p.add_argument('--output',type=Path,required=True)
    a=p.parse_args();run(binary_control() if a.control else compile_shared_inverse_leaf(a.modulus),a.output,
        prime=2 if a.control else a.prime,chart=a.chart,seconds=a.seconds,cap=a.cap,
        joint_only=a.joint_only,shears=a.shears,domain=a.domain,center_child=a.center_child,shared_high_orbit=a.shared_high_orbit)
