"""Keep semantic prefix coverage, not every redundant parent zero code.

The parent polynomial still protects its COMPLETE zero domain: all care rows
must be nonnegative and all wrong-parity rows positive. Only the zero
equalities select one old representative per residue-prefix group. Try four
cheap deterministic selections. Exact monotonicity/GF(2) reduces each selected
chart's affine phases before small unbounded zero/gap LPs. Every actual zero
is composed and all unit pairs independently checked before a child is used.
"""
from pathlib import Path
import argparse
import json
import sys
import time
from itertools import product
from math import prod
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:sys.path.insert(0,str(ROOT))
from scripts.compile_conditional_promoted_carry import compile_record
from scripts.probe_promoted_orbit_parent_band import audited_active_core
from scripts.probe_promoted_orbit_carry_cells import promoted_geometry
from scripts.certify_promoted_scalar_monotonicity import profile
from scripts.polish_streaming_fixed_leaf import features,common_denominator_candidates,atomic_json
from scripts.synthesize_promoted_carry_relation_cell import audit_sparse_conditional_cell


def semantic_selections(base):
    groups={};m=base['modulus'];H=m//8
    for word in base['selected']:
        y=(base['right_offset']+sum(v*(word>>i&1) for i,v in enumerate(base['right_weights'])))%H
        groups.setdefault(y,[]).append(word)
    if set(groups)!=set(range(1,H,2)):raise ValueError('source lacks a low odd residue prefix')
    functions=(('minword',lambda w:(w,)),('maxword',lambda w:(-w,)),
        ('minpopcount',lambda w:(w.bit_count(),w)),('maxpopcount',lambda w:(-w.bit_count(),w)))
    seen=set();result=[]
    for name,key in functions:
        selected=tuple(sorted(min(values,key=key) for values in groups.values()))
        if selected in seen:continue
        seen.add(selected);result.append((name,selected))
    # Exhaust genuinely small witness trees instead of judging the family
    # from min/max representatives. Never enumerate a large product.
    if prod(len(v) for v in groups.values())<=4096:
        for index,choice in enumerate(product(*(groups[k] for k in sorted(groups)))):
            selected=tuple(sorted(choice))
            if selected in seen:continue
            seen.add(selected);result.append((f'exhaustive_{index}',selected))
    return result,len(groups)


def selected_scalar_cell(env,g,truth,required,seconds=3):
    import gurobipy as gp
    inputs=len(g['columns']);words=np.asarray(g['words'],dtype=np.uint64)
    _,F=features(np.concatenate((words,words+(1<<inputs))),inputs+1)
    b=np.concatenate((truth,1-truth)).astype(np.int8)
    selected=[int(w)+(int(t)<<inputs) for w,t in zip(words,truth) if int(w) in required]
    _,Z=features(selected,inputs+1)
    with gp.Model('semantic_group_selected_parent_zero_scalar',env=env) as model:
        model.Params.Threads=1;model.Params.SoftMemLimit=.6;model.Params.Method=1;model.Params.TimeLimit=seconds
        model.Params.FeasibilityTol=1e-9
        q=model.addMVar(F.shape[1],lb=-gp.GRB.INFINITY)
        model.addConstr(F.astype(float)@q>=b.astype(float));model.addConstr(Z.astype(float)@q==0)
        model.optimize()
        if not model.SolCount:return None,int(model.Status)
        care=tuple((int(w),int(t)) for w,t in zip(words,truth))
        for candidate in common_denominator_candidates(q.X,Z,maximum=1000000,denominator_limit=1024):
            cell=audit_sparse_conditional_cell(inputs,1,candidate,care,required_zero_patterns=required)
            if cell:return dict(integer_cell=cell,parity_by_live_pattern=care,required_zero_patterns=tuple(sorted(required))),int(model.Status)
        return dict(status='numeric_only_NOT_integer_certificate',numeric_coefficients=tuple(map(float,q.X)),
            parity_by_live_pattern=care,required_zero_patterns=tuple(sorted(required))),int(model.Status)


def next_lift(source,output,env,deadline):
    base=audited_active_core(source);g=promoted_geometry(base);n=base['width']
    selections,groups=semantic_selections(base);fullwords=tuple(g['words'])
    carry=np.asarray([g['carry']>>i&1 for i in range(len(fullwords))],dtype=np.int8)
    report=dict(parent_modulus=base['modulus'],modulus=2*base['modulus'],full_parent_zero_codes=len(base['selected']),
        semantic_prefix_groups=groups,selection_diagnostics=[],LPs=0,numeric_points=[],status='no_constructed_scalar_lift')
    seen=set()
    for name,old_selected in selections:
        selected_base=dict(base,selected=old_selected);necessary=profile(selected_base)
        required={w|(u<<n) for w in old_selected for u in (0,1)}
        diag=dict(rule=name,required_old_zero_codes=len(old_selected),necessary_phase_cases=necessary['cases'],LPs=0)
        report['selection_diagnostics'].append(diag)
        for case in necessary['cases']:
            if case['status']!='necessary_affine_phase_family':continue
            dimension=case['dimension'];kernel=case['kernel'];u_phase=case['promoted_input_phase']
            for choice in range(min(1<<dimension,4096)):
                if deadline-time.monotonic()<.1:report['status']='deadline';atomic_json(output,report);return report
                vector=case['particular']
                for i,v in enumerate(kernel):
                    if choice>>i&1:vector^=v
                old_phase=vector>>1
                key=(tuple(sorted(required)),u_phase,old_phase)
                if key in seen:continue
                seen.add(key)
                truth=carry^np.asarray([((w&((1<<n)-1)&old_phase).bit_count()&1)^((w>>n&1)*u_phase) for w in fullwords],dtype=np.int8)
                report['LPs']+=1;diag['LPs']+=1
                point,status=selected_scalar_cell(env,g,truth,required,seconds=min(3,deadline-time.monotonic()))
                if point and point.get('integer_cell'):
                    record=dict(point,source=source,input_axes=tuple(range(n+1)),outputs=1)
                    built=compile_record(record,exact_local_minimum=True)
                    report.update(status='verified_semantic_group_scalar_lift',cell=record,compiled=built,
                        selected_rule=name,selected_old_affine_phase=old_phase,promoted_input_phase=u_phase)
                    atomic_json(output,report);return report
                if point:report['numeric_points'].append(dict(rule=name,u_phase=u_phase,old_phase=old_phase,point=point))
    atomic_json(output,report);return report


def run(seed,output,*,seconds=120):
    import gurobipy as gp
    if not 1<=seconds<=180:raise ValueError('finite semantic witness chain required')
    start=time.monotonic();data=json.loads(seed.read_text())
    root=compile_record(data['cell'],exact_local_minimum=True);source=root['shared_leaf']
    report=dict(format='cryptoqubo.semantic-group-witness-scalar-chain.v1',seed=str(seed),
        root_exact_recompiled=root,steps=[],status='running',public_catalog_mutated=False,
        uniform_linear_compiler_proved=False,solver_free_claimed=False)
    deadline=time.monotonic()+seconds
    with gp.Env(empty=True) as env:
        env.setParam('OutputFlag',0);env.setParam('ThreadLimit',1);env.start()
        while source['modulus']<8192:
            try:step=next_lift(source,output.parent/f'lift_{2*source["modulus"]}.json',env,deadline)
            except (ValueError,TimeoutError) as error:
                step=dict(parent_modulus=source['modulus'],status='safe_constructor_guard',error=str(error))
            report['steps'].append(step)
            if not step.get('compiled'):report['status']='no_constructed_next_lift';break
            source=step['compiled']['shared_leaf'];actual=step['compiled']['disjoint_leaf']
            report['seconds']=time.monotonic()-start;atomic_json(output,report)
            print({k:actual[k] for k in ('modulus','existing_variables','max_abs_coefficient','nonzero_coefficients')},flush=True)
        else:report['status']='all_requested_finite_lifts_verified'
    report['seconds']=time.monotonic()-start;atomic_json(output,report);return report


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--seed',type=Path,required=True)
    p.add_argument('--output',type=Path,required=True);p.add_argument('--seconds',type=float,default=120)
    a=p.parse_args();run(a.seed,a.output,seconds=a.seconds)
