"""Two-state carry chart motivated by the exact scalar monotonicity failure.

Write the next carry as f(x,u)=f0(x) XOR u*d(x),after an affine phase.
Expose a=d*(1-f0), b=(1-d)*f0+d*(1-u). Then a XOR b=f and only b
changes with u,always downwards. This is a Boolean identity,NOT a claimed
quadratic separator. Test its fixed zero codes LP-first: a45-variable output
field feasibility filter,then the complete conditional quadratic care-graph
LP,then integer audit and exact parent-domain/COPY/offset construction.
The chosen canonical codes are a restricted family;failure is not general
two-state infeasibility. All coefficients are unbounded during feasibility.
"""
from itertools import combinations
from pathlib import Path
import argparse
import json
import sys
import time
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:sys.path.insert(0,str(ROOT))
from scripts.probe_promoted_orbit_parent_band import audited_active_core
from scripts.probe_promoted_orbit_carry_cells import promoted_geometry
from scripts.polish_streaming_fixed_leaf import features,common_denominator_candidates,atomic_json
from scripts.synthesize_promoted_carry_relation_cell import audit_sparse_conditional_cell
from scripts.compile_conditional_promoted_carry import compile_record


def canonical_code(first,derivative,u,nonflip_context=0):
    if any(type(v) is not int or v not in (0,1) for v in (first,derivative,u,nonflip_context)):
        raise ValueError('three Boolean chart arguments required')
    a=derivative*(1-first)+(1-derivative)*nonflip_context
    b=a^first^(u*derivative)
    return a+2*b


def field_matrix(X,codes):
    A=np.column_stack((X,np.ones(len(X),dtype=np.int8)));a=codes&1;b=codes>>1
    parts=[];rhs=[]
    for output in range(4):
        v=output&1;w=output>>1
        parts.append(np.column_stack(((v-a)[:,None]*A,(w-b)[:,None]*A,v*w-a*b)))
        rhs.append(((v^w)^(a^b)).astype(np.int8))
    return np.vstack(parts),np.concatenate(rhs)


def field_feasible(env,X,codes,seconds=1):
    import gurobipy as gp
    F,b=field_matrix(X,codes)
    with gp.Model('necessary_two_output_ground_state_fields',env=env) as model:
        model.Params.Threads=1;model.Params.SoftMemLimit=.5;model.Params.Method=1;model.Params.TimeLimit=seconds
        model.Params.FeasibilityTol=1e-9
        q=model.addMVar(F.shape[1],lb=-gp.GRB.INFINITY);model.addConstr(F.astype(float)@q>=b.astype(float))
        model.optimize()
        if model.SolCount and np.min(F@q.X-b)>=-1e-7:return True,int(model.Status)
        return False,int(model.Status)


def fixed_pair_cell(env,X,codes,seconds=3):
    import gurobipy as gp
    inputs=X.shape[1];words=np.asarray([sum(int(v)<<i for i,v in enumerate(row)) for row in X],dtype=np.uint64)
    parity=((codes&1)^(codes>>1)).astype(np.int8)
    allwords=np.concatenate([words+(out<<inputs) for out in range(4)]);_,F=features(allwords,inputs+2)
    b=np.concatenate([((out.bit_count()&1)!=parity).astype(np.int8) for out in range(4)])
    selected=words+(codes.astype(np.uint64)<<inputs);_,Z=features(selected,inputs+2)
    with gp.Model('canonical_pair_complete_conditional_zero_codes',env=env) as model:
        model.Params.Threads=1;model.Params.SoftMemLimit=.7;model.Params.Method=1;model.Params.TimeLimit=seconds
        model.Params.FeasibilityTol=1e-9
        q=model.addMVar(F.shape[1],lb=-gp.GRB.INFINITY)
        model.addConstr(F.astype(float)@q>=b.astype(float));model.addConstr(Z.astype(float)@q==0);model.optimize()
        if not model.SolCount:return None,int(model.Status)
        care=tuple((int(p),int(t)) for p,t in zip(words,parity))
        for candidate in common_denominator_candidates(q.X,Z,maximum=1000000,denominator_limit=1024):
            cell=audit_sparse_conditional_cell(inputs,2,candidate,care)
            if cell:return dict(integer_cell=cell,parity_by_live_pattern=care),int(model.Status)
        return dict(numeric_coefficients=tuple(map(float,q.X)),parity_by_live_pattern=care,
            status='numeric_only_NOT_integer_certificate'),int(model.Status)


def run(sources,parent,output,*,seconds=90,phase_order=2,nonflip_contexts=False):
    import gurobipy as gp
    if parent not in (128,256,512,1024,2048,4096) or not 1<=seconds<=150 or not 0<=phase_order<=3:
        raise ValueError('finite canonical pair experiment required')
    start=time.monotonic();bundle=json.loads(sources.read_text());source=next(s for s in bundle['sources'] if s['modulus']==parent)
    base=audited_active_core(source);g=promoted_geometry(base);n=base['width'];N=len(base['selected'])
    X=np.asarray([[w>>i&1 for i in range(n+1)] for w in g['words']],dtype=np.int8)
    old=np.asarray([[w>>i&1 for i in range(n)] for w in base['selected']],dtype=np.int8)
    phase_features=np.column_stack((np.ones(N,dtype=np.int8),old))
    first=np.asarray([g['carry']>>(2*j)&1 for j in range(N)],dtype=np.int8)
    derivative=np.asarray([(g['carry']>>(2*j)&1)^(g['carry']>>(2*j+1)&1) for j in range(N)],dtype=np.int8)
    phases=[p for size in range(phase_order+1) for p in combinations(range(n+1),size)]
    contexts=([dict(kind='constant',value=1)]+[dict(kind='retained',axis=i,complement=p) for i in range(n) for p in (0,1)]
              if nonflip_contexts else [dict(kind='constant',value=0)])
    deadline=time.monotonic()+seconds;tested=0;field_reject=0;field_unknown=0;full=0;numeric=[]
    report=dict(format='cryptoqubo.canonical-monotone-pair-carry-lift.v1',source=source,parent_modulus=parent,
        modulus=2*parent,phase_order=phase_order,phase_count_per_promoted_phase=len(phases),
        status='running',public_catalog_mutated=False,uniform_linear_compiler_proved=False,
        general_two_state_infeasibility_NOT_claimed=True,numeric_points=numeric)
    report['nonflip_context_choices']=contexts
    def save():
        report.update(tested_phase_charts=tested,field_numeric_rejections=field_reject,
            field_unknown=field_unknown,full_quadratic_LPs=full,seconds=time.monotonic()-start)
        atomic_json(output,report)
    with gp.Env(empty=True) as env:
        env.setParam('OutputFlag',0);env.setParam('ThreadLimit',1);env.start()
        for u_phase in (0,1):
            D=derivative^u_phase
            for phase in phases:
                remaining=deadline-time.monotonic()
                if remaining<.1:report['status']='deadline_partial_canonical_grammar';save();return report
                f=first.copy()
                for p in phase:f^=phase_features[:,p]
                for context in contexts:
                    remaining=deadline-time.monotonic()
                    if remaining<.1:report['status']='deadline_partial_canonical_grammar';save();return report
                    H=(np.full(N,context['value'],dtype=np.int8) if context['kind']=='constant' else old[:,context['axis']]^context['complement'])
                    a=D*(1-f)+(1-D)*H
                    codes=np.column_stack((a+2*(a^f),a+2*(a^f^D))).reshape(-1).astype(np.int8)
                    tested+=1;ok,status=field_feasible(env,X,codes,seconds=min(1,remaining))
                    if not ok:
                        if status==gp.GRB.INFEASIBLE:field_reject+=1
                        else:field_unknown+=1
                        continue
                    full+=1;point,status=fixed_pair_cell(env,X,codes,seconds=min(4,max(.01,deadline-time.monotonic())))
                    if point and point.get('integer_cell'):
                        record=dict(point,source=source,input_axes=tuple(range(n+1)),outputs=2)
                        compiled=compile_record(record)
                        report.update(status='verified_constructed_canonical_pair_lift',cell=record,
                            promoted_input_phase=u_phase,old_affine_phase=phase,nonflip_context=context,compiled=compiled)
                        save();print({k:compiled['disjoint_leaf'][k] for k in ('existing_variables','max_abs_coefficient','nonzero_coefficients','coefficient_l1')},flush=True)
                        return report
                    if point:numeric.append(dict(promoted_input_phase=u_phase,old_affine_phase=phase,nonflip_context=context,point=point))
                    if tested%20==0:save()
    report['status']='complete_finite_canonical_pair_grammar';save()
    print({k:report[k] for k in ('modulus','status','tested_phase_charts','field_numeric_rejections','full_quadratic_LPs','seconds')},flush=True)
    return report


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--sources',type=Path,required=True)
    p.add_argument('--parent',type=int,required=True);p.add_argument('--output',type=Path,required=True)
    p.add_argument('--seconds',type=float,default=90);p.add_argument('--phase-order',type=int,default=2)
    p.add_argument('--nonflip-contexts',action='store_true')
    a=p.parse_args();run(a.sources,a.parent,a.output,seconds=a.seconds,phase_order=a.phase_order,nonflip_contexts=a.nonflip_contexts)
