#!/usr/bin/env python3
"""Lazy ANY-fiber LP descent with ALL old majority parent meanings released.

The exact target is the decoded unit inverse relation, not a fixed circuit,
Sidon section, or prescribed auxiliary truth table. Split-cube energies use
O(2^n) small arrays rather than the O(n^2*2^n) feature matrix. Every accepted
integer point must cover every raw prefix and separate the complete cube.
Only then embed/audit the full shared inverse and activate a genuine carrier.
Timeouts and local minima are UNKNOWN, never general UNSAT.
"""
from __future__ import annotations
import argparse
import itertools
import json
from pathlib import Path
import sys
import time
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:sys.path.insert(0,str(ROOT))
from scripts.polish_streaming_fixed_leaf import features,common_denominator_candidates,atomic_json
from scripts.search_functional_two_state_parity import finite_case
from sat_qubo.dyadic_terminal_fold_qubo import folded_bits,LEFT,RIGHT,CELL_FILE
from sat_qubo.dyadic_unit_shear import activate_low_prefix_carriers
from sat_qubo.modular_cache import _zero_auxiliary_terms,_zero_auxiliary_vector
from sat_qubo.shared_inverse_leaf import verify_shared_leaf,metrics


def split_geometry(raw_width,state_width,valid,initial):
    n=raw_width+state_width
    if n>20:raise ValueError('finite split oracle limited to20 bits')
    raw=((np.arange(1<<raw_width)[:,None]>>np.arange(raw_width))&1).astype(np.int64)
    states=((np.arange(1<<state_width)[:,None]>>np.arange(state_width))&1).astype(np.int64)
    valid=np.asarray(valid,dtype=bool)
    if valid.shape!=(len(raw),len(states)) or not np.all(valid.any(axis=1)):
        raise ValueError('every raw semantic fiber must be nonempty')
    initial=np.asarray(initial,dtype=np.int64)
    if initial.shape!=(len(raw),) or np.any(initial<0) or np.any(initial>=len(states)) or not np.all(valid[np.arange(len(raw)),initial]):
        raise ValueError('initial codes must be valid, one per raw prefix')
    return dict(n=n,p=raw_width,s=state_width,raw_bits=raw,state_bits=states,
        valid=valid,threshold=(~valid).astype(np.int8),initial=initial,
        coefficient_count=n+n*(n-1)//2+1)


def counter_control():
    raw=((np.arange(8)[:,None]>>np.arange(3))&1);counts=raw.sum(axis=1)
    states=np.arange(4);decoded=(states&1)+2*(states>>1)
    return split_geometry(3,2,counts[:,None]==decoded[None,:],counts%2+2*(counts//2))


def dyadic_case(replacement='carry'):
    if replacement not in ('none','parity','carry','original'):raise ValueError('known replacement architecture required')
    fixed=finite_case('first_bit');raw=fixed['parents'][:,:8]
    removed={'none':2,'parity':1,'carry':0,'original':-1}[replacement]
    if replacement=='original':fixed=dict(fixed,left=LEFT,right=(*RIGHT,*([0]*12)))
    elif removed:
        fixed=dict(fixed,left=fixed['left'][:-removed],right=fixed['right'][:-removed])
    state_width=11-removed
    states=((np.arange(1<<state_width)[:,None]>>np.arange(state_width))&1).astype(np.int64)
    left=(1+(raw@np.asarray(fixed['left'][:8]))[:,None]+
        (states@np.asarray(fixed['left'][11:]))[None,:])%4096
    right=1+raw@np.asarray(fixed['right'][:8])
    old=np.asarray([folded_bits(tuple(row)) for row in raw])
    carry=(old[:,[17,18,19]].sum(axis=1)>=2).astype(np.int64)
    parity=old[:,[17,18,19]].sum(axis=1)%2
    original=(old[:,8:]@np.asarray([1<<i for i in range(12)]) if replacement=='original' else
        fixed['parents'][:,8:]@np.asarray([1<<i for i in range(9)])+512*parity+1024*carry)
    valid=left*right[:,None]%4096==1
    if not np.all(valid.any(axis=1)):raise ValueError('decoder architecture misses unit prefixes')
    # Preserve the old chart only where possible; otherwise choose a valid
    # nearby representation, NOT an invalid deleted-coordinate projection.
    initial=original%len(states);bad=~valid[np.arange(256),initial]
    if np.any(bad):
        old=((original[:,None]>>np.arange(state_width))&1)
        distance=np.sum(np.abs(old[:,None,:]-states[None,:,:]),axis=2)
        best=np.where(valid,distance,np.inf).argmin(axis=1);initial[bad]=best[bad]
    case=split_geometry(8,state_width,valid,initial)
    case['embedding']=fixed
    case['replacement']=replacement
    if replacement=='original':
        case['known_coefficients']=tuple(json.loads(CELL_FILE.read_text(encoding='utf-8'))['entries'][0]['coefficients'])
        exact_audit(case,case['known_coefficients'])
    return case


def embed_released(case,q,audit):
    """Generic18/19/17-bit finite semantic core plus three free high lifts."""
    fixed=case['embedding'];n=case['n']+3;nodes=(*range(8),*range(11,n))
    constant,local_linear,local_pairs=_zero_auxiliary_terms(q,case['n'])
    linear=[0]*n;pairs={}
    for i,value in enumerate(local_linear):linear[nodes[i]]=value
    for (i,j),value in local_pairs.items():pairs[nodes[i],nodes[j]]=value
    leaf=dict(modulus=4096,target=1,variables=n,
        auxiliary_bits=sum(not a and not b for a,b in zip(fixed['left'],fixed['right'])),
        left_offset=1,right_offset=1,left_weights=fixed['left'],right_weights=fixed['right'],
        coefficients=tuple(_zero_auxiliary_vector(constant,linear,pairs)),
        cell_coefficients=q,cell_audit=audit,interface='two_overlapping_linear_residue_decoders',
        legacy_disjoint_radix_entry=False,uniform_linear_recurrence_proved=False)
    leaf['verification']=verify_shared_leaf(leaf);leaf['metrics']=metrics(leaf)
    return leaf


def selected_words(case,codes):
    return (np.arange(len(codes),dtype=np.uint64)+
        (np.asarray(codes,dtype=np.uint64)<<case['p']))


def energy_grid(case,coefficients):
    """Exact int64 arithmetic for integer Q; tiny BLAS split for real Q."""
    q=np.asarray(coefficients);n=case['n'];p=case['p'];s=case['s']
    if q.shape!=(case['coefficient_count'],):raise ValueError('coefficient width mismatch')
    integer=np.issubdtype(q.dtype,np.integer)
    if integer and sum(map(abs,map(int,q)))>=2**50:raise ValueError('unsafe integer norm')
    dtype=np.int64 if integer else np.float64
    raw=case['raw_bits'].astype(dtype,copy=False);states=case['state_bits'].astype(dtype,copy=False)
    a=raw@q[:p]+q[-1];b=states@q[p:n];cross=np.zeros((p,s),dtype=dtype)
    at=n
    for i in range(n):
        for j in range(i+1,n):
            value=q[at];at+=1
            if i<p and j<p:a=a+value*raw[:,i]*raw[:,j]
            elif i>=p:b=b+value*states[:,i-p]*states[:,j-p]
            else:cross[i,j-p]=value
    return a[:,None]+b[None,:]+(raw@cross)@states.T


def force_only_semantically_implied_majorities(case):
    """Factor out ONLY states proved fixed on every valid semantic code.

    This is an equivalent quadratic feasibility reduction: the nonnegative
    domain penalty vanishes on ALL allowed semantic words; any negative
    off-domain values are repaired without variables by an integer weight.
    No choice of representatives or original parent circuit is imposed.
    """
    n=case['n'];p=case['p'];gates=[];domain=np.zeros(case['coefficient_count'],dtype=np.int64)
    for bit in range(case['s']):
        one=np.any(case['valid']&(case['state_bits'][:,bit]!=0)[None,:],axis=1)
        zero=np.any(case['valid']&(case['state_bits'][:,bit]==0)[None,:],axis=1)
        if not np.all(one^zero):continue
        for inputs in itertools.combinations(range(p),3):
            majority=case['raw_bits'][:,inputs].sum(axis=1)>=2
            if not np.array_equal(one,majority):continue
            output=p+bit;linear=[0]*n;linear[output]=3;pairs={}
            for i,j in itertools.combinations(inputs,2):pairs[i,j]=1
            for i in inputs:pairs[i,output]=-2
            domain+=np.asarray(_zero_auxiliary_vector(0,linear,pairs),dtype=np.int64)
            gates.append(dict(state_bit=bit,raw_inputs=inputs,forced_values=tuple(map(int,one))))
            break
    values=energy_grid(case,domain)
    if np.any(values<0) or np.any(values[case['valid']]):raise AssertionError('domain restriction excludes allowed semantics')
    case.update(domain_coefficients=tuple(map(int,domain)),domain_energy=values,
        active_domain=values==0,semantic_forced_majorities=gates)
    return case


def repair_semantic_domain(case,bare):
    energy=energy_grid(case,np.asarray(bare,dtype=np.int64))
    active=case.get('active_domain',np.ones(case['valid'].shape,dtype=bool))
    if np.any((energy<case['threshold'])&active):raise ValueError('integer point violates active semantic cone')
    if 'domain_energy' not in case:return tuple(map(int,bare)),0
    domain=case['domain_energy'];outside=domain>0;weight=0
    if np.any(outside):weight=max(0,int(np.max((domain[outside]-energy[outside])//domain[outside])))
    q=tuple(int(a)+weight*b for a,b in zip(bare,case['domain_coefficients']))
    return q,weight


def exact_audit(case,q):
    if any(not isinstance(v,(int,np.integer)) for v in q):raise ValueError('integer certificate required')
    energy=energy_grid(case,np.asarray(q,dtype=np.int64));zero=energy==0
    if np.any(energy<case['threshold']):raise ValueError('complete semantic separation failed')
    if not np.all(zero.any(axis=1)):raise ValueError('missing raw semantic fiber')
    rows,states=np.nonzero(zero);words=rows+(states<<case['p'])
    invalid=energy[~case['valid']]
    return dict(assignments=1<<case['n'],covered_parent_rows=len(case['raw_bits']),
        zero_words=tuple(map(int,words)),invalid_gap=int(invalid.min()) if len(invalid) else None,
        integer_arithmetic=True,all_old_parent_meanings_released=True,
        target='ANY complete decoded inverse fiber, not old majority truth tables')


def cheaper_codes(case,energy,selection,tolerance=1e-8):
    valid=np.where(case['valid'],energy,np.inf);best=valid.argmin(axis=1)
    rows=np.arange(len(best));updated=np.asarray(selection,dtype=np.int64).copy()
    change=valid[rows,best]<valid[rows,updated]-tolerance;updated[change]=best[change]
    return updated,valid


class LazyCone:
    def __init__(self,case,env,report):
        import gurobipy as gp
        self.gp=gp;self.case=case;self.report=report
        self.model=gp.Model('free_parent_ANY_semantic_cone',env=env)
        self.model.Params.Threads=1;self.model.Params.Method=1
        self.model.Params.SoftMemLimit=case.get('soft_memory_gib',1);self.model.Params.FeasibilityTol=1e-9
        self.q=self.model.addMVar(case['coefficient_count'],lb=-gp.GRB.INFINITY)
        self.seen=np.zeros(1<<case['n'],dtype=bool)

    def add(self,words):
        words=np.unique(np.asarray(words,dtype=np.uint64))
        words=words[~self.seen[words]]
        if not len(words):return 0
        raw=(words&((1<<self.case['p'])-1)).astype(np.int64);state=(words>>self.case['p']).astype(np.int64)
        active=self.case.get('active_domain')
        if active is not None:
            keep=active[raw,state];words=words[keep];raw=raw[keep];state=state[keep]
            if not len(words):return 0
        _,matrix=features(words,self.case['n'])
        self.model.addMConstr(matrix.astype(float),self.q,self.gp.GRB.GREATER_EQUAL,
            self.case['threshold'][raw,state].astype(float))
        self.seen[words]=True;self.report['separated_rows']=int(self.seen.sum())
        return len(words)

    def optimize_closed(self,deadline):
        while time.monotonic()<deadline:
            self.model.Params.TimeLimit=max(.01,min(self.case.get('lp_time_slice',2),deadline-time.monotonic()))
            self.model.optimize();self.report['LPs']+=1
            status=int(self.model.Status);histogram=self.report.setdefault('solver_status_histogram',{})
            histogram[str(status)]=histogram.get(str(status),0)+1
            self.report['last_solver_status']=status
            for attribute in ('MemUsed','MaxMemUsed'):
                try:self.report[attribute]=float(self.model.getAttr(attribute))
                except (AttributeError,self.gp.GurobiError):pass
            if status==getattr(self.gp.GRB,'MEM_LIMIT',17):
                self.report['resource_stop']='Gurobi SoftMemLimit; no feasibility verdict';return None
            if not self.model.SolCount:return None
            values=self.q.X;energy=energy_grid(self.case,values);self.report['full_cube_oracles']+=1
            deficit=self.case['threshold']-energy
            bad=np.flatnonzero(((deficit>1e-7)&self.case.get('active_domain',True)).ravel())
            if not len(bad):return values,energy
            if len(bad)>256:bad=bad[np.argpartition(deficit.ravel()[bad],-256)[-256:]]
            state_width=len(self.case['state_bits']);words=bad//state_width+((bad%state_width)<<self.case['p'])
            if not self.add(words):
                self.report['numeric_stall']=True;return None
        return None


def starting_codes(case,seed):
    rng=np.random.default_rng(seed)
    if seed==0:yield 'old_chart_natural_carry',case['initial'].copy()
    for index in range(80):
        weights=rng.integers(-7,8,size=case['s'])
        costs=case['state_bits']@weights
        # Small distinct tie perturbations choose different initial parents.
        costs=costs+rng.random(len(costs))*.1
        choice=np.where(case['valid'],costs[None,:],np.inf).argmin(axis=1)
        yield f'state_field_{seed}_{index}',choice
    if seed:yield 'old_chart_natural_carry',case['initial'].copy()


def recover(case,cone,selection,values,deadline):
    gp=cone.gp;_,zeros=features(selected_words(case,selection),case['n'])
    cone.model.addMConstr(zeros.astype(float),cone.q,gp.GRB.EQUAL,np.zeros(len(zeros)))
    radius=cone.model.addVar(lb=0);cone.model.addConstr(cone.q<=radius);cone.model.addConstr(cone.q>=-radius)
    cone.model.setObjective(radius)
    # Feasibility is already established. Polish actual FULL-cube Q, not
    # only the domain-restricted coefficients before a possibly large repair.
    saved_domain=case.get('active_domain')
    if saved_domain is not None:case['active_domain']=np.ones(case['valid'].shape,dtype=bool)
    cone.model.Params.Method=1;cone.report['post_feasibility_polish_full_cube']=True
    try:normalized=cone.optimize_closed(deadline)
    finally:
        if saved_domain is not None:case['active_domain']=saved_domain
    if normalized is not None:values=normalized[0]
    accepted=[]
    for candidate in common_denominator_candidates(values,zeros,maximum=10**6,denominator_limit=256):
        try:
            candidate,weight=repair_semantic_domain(case,candidate);audit=exact_audit(case,candidate)
            audit.update(semantic_domain_penalty_weight=weight,
                semantic_forced_majorities=case.get('semantic_forced_majorities',[]))
            accepted.append((candidate,audit))
            if time.monotonic()>=deadline:break
        except ValueError:pass
    if case.get('known_coefficients') is not None:
        q=case['known_coefficients'];accepted.append((q,exact_audit(case,q)))
    return min(accepted,key=lambda point:(max(map(abs,point[0])),sum(v!=0 for v in point[0]),sum(map(abs,point[0])))) if accepted else None


def descend(case,env,seconds,seed,checkpoint,one_shot=False):
    started=time.monotonic();deadline=started+seconds;search_end=deadline-min(15,seconds/4)
    report=dict(status='unknown',LPs=0,full_cube_oracles=0,separated_rows=0,
        maximum_covered_raw_fibers=0,minimum_fiber_deficit=None,trace=[],
        full_cube_assignments=1<<case['n'],minimum_valid_codes=int(case['valid'].sum(axis=1).min()),
        maximum_valid_codes=int(case['valid'].sum(axis=1).max()),
        active_semantic_domain_assignments=int(case.get('active_domain',np.ones(case['valid'].shape,dtype=bool)).sum()),
        semantic_forced_majorities=case.get('semantic_forced_majorities',[]),
        all_parent_meanings_released=True,continuous_coefficients_unbounded=True,
        global_infeasibility_proved=False)
    report.update(soft_memory_gib=case.get('soft_memory_gib',1),lp_time_slice=case.get('lp_time_slice',2))
    if checkpoint:checkpoint(report)
    cone=LazyCone(case,env,report);rng=np.random.default_rng(seed+7919);seen=set()
    report['constraint_strategy']='complete_active_cone_in_chunks' if one_shot else 'lazy_violated_rows'
    if one_shot:
        begin=time.monotonic();rows,states=np.nonzero(case.get('active_domain',np.ones(case['valid'].shape,dtype=bool)))
        words=rows+(states<<case['p'])
        report['max_feature_chunk_bytes']=min(8192,len(words))*case['coefficient_count']*9
        if report['max_feature_chunk_bytes']>16*(1<<20):raise ValueError('feature-chunk RAM budget exceeded')
        for start in range(0,len(words),8192):
            if time.monotonic()>=search_end:break
            cone.add(words[start:start+8192])
            if checkpoint and start%65536==0:checkpoint(report)
        report['full_constraint_build_seconds']=time.monotonic()-begin
        report['all_active_constraints_installed']=bool(cone.seen.sum()==len(words))
        cone.model.Params.Method=0
    else:
        cone.add(selected_words(case,case['initial']))
        cone.add(rng.choice(1<<case['n'],size=min(4096,1<<case['n']),replace=False))
    try:
        if case.get('known_coefficients') is not None:
            # The positive control has a proved feasible point. Do NOT spend
            # the whole budget rediscovering it before coefficient polish.
            known=case['known_coefficients'];values=np.asarray(known,dtype=float)
            report.update(known_feasible_integer_source_verified=True,
                maximum_covered_raw_fibers=len(case['raw_bits']),minimum_fiber_deficit=0.0)
            exact=recover(case,cone,case['initial'],values,deadline)
            q,audit=exact if exact is not None else (known,exact_audit(case,known))
            report.update(status='integer_semantic_sat',coefficients=q,cell_audit=audit,
                known_source_polynomial_unchanged=tuple(q)==tuple(known))
            return report
        for name,initial in starting_codes(case,seed):
            if time.monotonic()>=search_end or report.get('resource_stop'):break
            selection=initial.copy();escapes=0
            for iteration in range(40):
                if time.monotonic()>=search_end:break
                signature=selection.tobytes()
                if signature in seen:break
                seen.add(signature);words=selected_words(case,selection);cone.add(words)
                _,matrix=features(words,case['n'])
                cone.model.setObjective(matrix.astype(np.int64).sum(axis=0).astype(float)@cone.q)
                closed=cone.optimize_closed(search_end)
                if closed is None:break
                values,energy=closed;updated,valid=cheaper_codes(case,energy,selection)
                minima=valid.min(axis=1);deficit=float(minima.sum());covered=int(np.sum(minima<1e-7))
                report['maximum_covered_raw_fibers']=max(covered,report['maximum_covered_raw_fibers'])
                improved=report['minimum_fiber_deficit'] is None or deficit<report['minimum_fiber_deficit']-1e-7
                if improved:
                    report.update(minimum_fiber_deficit=deficit,best_selection_codes=tuple(map(int,updated)),
                        best_continuous_coefficients=tuple(map(float,values)),best_point_numeric_active_cone_closed=True)
                report['trace'].append(dict(start=name,iteration=iteration,fiber_deficit=deficit,
                    covered_raw_fibers=covered,changed_parent_codes=int(np.sum((updated&511)!=(case['initial']&511)))))
                if len(report['trace'])>100:report['trace']=report['trace'][-100:]
                if deficit<1e-7:
                    exact=recover(case,cone,updated,values,deadline)
                    if exact:
                        q,audit=exact;report.update(status='integer_semantic_sat',coefficients=q,cell_audit=audit)
                    return report
                if np.array_equal(updated,selection):
                    if escapes>=3:break
                    alternatives=valid.copy();alternatives[np.arange(len(selection)),selection]=np.inf
                    other=alternatives.argmin(axis=1);gap=alternatives.min(axis=1)-minima
                    rows=np.argsort(gap)[:(1,4,16)[escapes]];updated[rows]=other[rows];escapes+=1
                selection=updated
                if checkpoint:checkpoint(report)
    finally:
        report['seconds']=time.monotonic()-started
        if not one_shot:report['separated_row_words']=tuple(map(int,np.flatnonzero(cone.seen)))
        cone.model.dispose()
    return report


def search(output,seconds=60,seed=0,control=False,replacement='carry',semantic_domain=False,one_shot=False,
           soft_memory_gib=1,lp_time_slice=2):
    import gurobipy as gp
    if not .1<=soft_memory_gib<=2 or not .1<=lp_time_slice<=20:raise ValueError('bounded solver limits required')
    case=counter_control() if control else dyadic_case(replacement)
    case.update(soft_memory_gib=soft_memory_gib,lp_time_slice=lp_time_slice)
    if semantic_domain:force_only_semantically_implied_majorities(case)
    envelope=dict(format='cryptoqubo.free-parent-semantic-cell.v1',control=control,seed=seed,
        physical_variables=5 if control else case['n']+3,replacement=replacement,
        semantic_domain_factored=semantic_domain,public_catalog_mutated=False,
        uniform_linear_leaf_family_proved=False)
    def checkpoint(result):envelope['result']=result;atomic_json(output,envelope)
    with gp.Env(empty=True) as env:
        env.setParam('OutputFlag',0);env.setParam('ThreadLimit',1);env.start()
        result=descend(case,env,seconds,seed,checkpoint,one_shot)
    envelope['status']='unknown'
    if result['status']=='integer_semantic_sat':
        if not control:
            source=embed_released(case,result['coefficients'],result['cell_audit'])
            leaf=activate_low_prefix_carriers(source,(source['variables']-1,)) if source['auxiliary_bits'] else source
            if leaf['auxiliary_bits']:raise AssertionError('hidden carrier auxiliary')
            envelope['best_certificate']=leaf
        envelope['status']='verified_control' if control else 'verified_sat'
    checkpoint(result)
    print({'status':envelope['status'],'LPs':result['LPs'],'oracles':result['full_cube_oracles'],
        'covered':result['maximum_covered_raw_fibers'],'deficit':result['minimum_fiber_deficit'],
        'rows':result['separated_rows'],'metrics':envelope.get('best_certificate',{}).get('metrics')},flush=True)
    return envelope


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--output',type=Path,required=True)
    p.add_argument('--seconds',type=float,default=60);p.add_argument('--seed',type=int,default=0)
    p.add_argument('--replacement',choices=['none','parity','carry','original'],default='carry')
    p.add_argument('--semantic-domain',action='store_true')
    p.add_argument('--one-shot',action='store_true')
    p.add_argument('--soft-memory-gib',type=float,default=1);p.add_argument('--lp-slice',type=float,default=2)
    p.add_argument('--control',action='store_true');a=p.parse_args();search(a.output,a.seconds,a.seed,a.control,a.replacement,a.semantic_domain,a.one_shot,a.soft_memory_gib,a.lp_slice)
