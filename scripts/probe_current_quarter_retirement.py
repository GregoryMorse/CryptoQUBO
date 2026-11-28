"""Retire old AND new quarter states collectively in the current8192 leaf.

The seven left-only2048-multiple states have Z/4 weights(3,3,3,2,2,2,2).
Replace them by2/3/4 exposed quarter digits, keeping the remaining18 physical
core coordinates. Enumerate complete uniform residue codes up to identical
digit permutations. Exact native-cube obstructions precede field LPs; only
survivors get unbounded global coefficient LPs and streamed semantic checks.
No uniform/ANY/global-minimum claim follows from these restricted charts.
"""
from itertools import product,permutations
from pathlib import Path
import argparse
import json
import sys
import time
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:sys.path.insert(0,str(ROOT))
from scripts.probe_promoted_orbit_parent_band import audited_active_core
from scripts.search_counted_half_state_merges import find_parity_cube_obstruction,replay_farkas
from scripts.search_routed_copy_inverse_leaf import HalfCubeOracle,rows
from scripts.polish_projected_six_star_core import export_audited_core
from scripts.polish_streaming_fixed_leaf import features,common_denominator_candidates,atomic_json
from sat_qubo.shared_inverse_leaf import metrics


def uniform_codes(digits,phase):
    digits=tuple(digits);k=len(digits)
    if not 2<=k<=4 or tuple(sorted(digits))!=digits or any(v not in (1,2) for v in digits) or phase not in range(4):
        raise ValueError('bounded normalized quarter digits/phase required')
    allowed=tuple(tuple(w for w in range(1<<k) if (phase+sum(v*(w>>j&1) for j,v in enumerate(digits)))%4==r) for r in range(4))
    if not all(allowed):return
    sym=tuple(p for p in permutations(range(k)) if all(digits[j]==digits[p[j]] for j in range(k)))
    def permute(w,p):return sum((w>>j&1)<<p[j] for j in range(k))
    for code in product(*allowed):
        if code==min(tuple(permute(w,p) for w in code) for p in sym):yield code


def contextual_codes(digits,phase):
    """All codes depending on the residue AND one retained Boolean context.

    The context may be a parity of already retained physical coordinates.
    It is only an encoder rule, not a free state or a hidden QUBO input.
    Equal-weight output permutations act on the WHOLE table at once.
    """
    digits=tuple(digits);k=len(digits)
    if k!=3 or tuple(sorted(digits))!=digits or any(v not in (1,2) for v in digits) or phase not in range(4):
        raise ValueError('three normalized quarter digits and phase required')
    allowed=tuple(tuple(w for w in range(1<<k) if (phase+sum(v*(w>>j&1) for j,v in enumerate(digits)))%4==r) for r in range(4))
    if not all(allowed):return
    sym=tuple(p for p in permutations(range(k)) if all(digits[j]==digits[p[j]] for j in range(k)))
    def permute(w,p):return sum((w>>j&1)<<p[j] for j in range(k))
    for code in product(*(allowed[r] for r in range(4) for _ in range(2))):
        if code==min(tuple(permute(w,p) for w in code) for p in sym):yield code


def quarter_geometry(base):
    m=base['modulus'];unit=m//4
    all_axes=tuple(i for i,(l,r) in enumerate(zip(base['left_weights'],base['right_weights'])) if l and not r and l%unit==0)
    anchors=tuple(base.get('protected_quarter_axes',()))
    if (len(set(anchors))!=len(anchors) or any(type(i) is not int or i not in all_axes for i in anchors)):
        raise ValueError('protected quarter anchors must be distinct physical quarter-state coordinates')
    axes=tuple(i for i in all_axes if i not in anchors)
    if len(axes)<4:raise ValueError('a collective quarter-state window is required')
    kept=tuple(i for i in range(base['width']) if i not in axes)
    weights=tuple(base['left_weights'][i]//unit for i in axes)
    return axes,kept,weights,unit


def quarter_case(base,digits,phase,code):
    axes,kept,weights,unit=quarter_geometry(base);m=base['modulus'];selected=[]
    for w in base['selected']:
        residue=sum(v*(w>>i&1) for i,v in zip(axes,weights))%4
        selected.append(sum((w>>i&1)<<j for j,i in enumerate(kept))|(code[residue]<<len(kept)))
    if len(set(selected))!=len(selected):raise ValueError('quarter replacement loses a source unit-prefix witness')
    case=dict(modulus=m,width=len(kept)+len(digits),left_offset=(base['left_offset']+unit*phase)%m,
        right_offset=base['right_offset'],left_weights=tuple(base['left_weights'][i] for i in kept)+tuple(unit*v for v in digits),
        right_weights=tuple(base['right_weights'][i] for i in kept)+(0,)*len(digits),selected=tuple(sorted(selected)),
        merged_axes=axes,kept_axes=kept,old_quarter_weights=weights,new_quarter_digits=digits,quarter_phase=phase,quarter_code=code)
    case['protected_quarter_axes']=tuple(base.get('protected_quarter_axes',()))
    if np.any(rows(case,case['selected'])[2]):raise ValueError('quarter teacher is not arithmetic-valid')
    return case


def contextual_case(base,digits,phase,code,context):
    context=tuple(context)
    axes,kept,weights,unit=quarter_geometry(base)
    if (len(code)!=8 or not context or len(set(context))!=len(context)
            or any(type(i) is not int or i not in kept for i in context)):
        raise ValueError('a nonempty distinct retained-coordinate context is required')
    for r in range(4):
        for bit in range(2):
            w=code[2*r+bit]
            if type(w) is not int or not 0<=w<1<<len(digits) or (phase+sum(v*(w>>j&1) for j,v in enumerate(digits)))%4!=r:
                raise ValueError('context code fails the exact residue decoder')
    case=quarter_case(base,digits,phase,code[::2]);selected=[]
    for w in base['selected']:
        residue=sum(v*(w>>i&1) for i,v in zip(axes,weights))%4
        bit=sum(w>>i&1 for i in context)%2
        selected.append(sum((w>>i&1)<<j for j,i in enumerate(kept))|(code[2*residue+bit]<<len(kept)))
    if len(set(selected))!=len(selected):raise ValueError('context replacement loses a source witness')
    case.update(selected=tuple(sorted(selected)),quarter_code=code,quarter_context_source_axes=context,
                quarter_context_child_axes=tuple(kept.index(i) for i in context))
    if np.any(rows(case,case['selected'])[2]):raise ValueError('context replacement is arithmetic-invalid')
    return case


def field_design(case):
    k=len(case['new_quarter_digits']);inputs=case['width']-k;words=case['selected'];N=len(words)
    X=np.asarray([[w>>j&1 for j in range(inputs)] for w in words],dtype=np.int8);A=np.column_stack((X,np.ones(N,dtype=np.int8)))
    chosen=np.asarray([[w>>(inputs+j)&1 for j in range(k)] for w in words],dtype=np.int8)
    digits=np.asarray(case['new_quarter_digits']);residue=chosen@digits%4;parts=[];rhs=[]
    for out in range(1<<k):
        b=np.asarray([out>>j&1 for j in range(k)],dtype=np.int8)
        columns=[(b[j]-chosen[:,j])[:,None]*A for j in range(k)]
        columns.extend((b[i]*b[j]-chosen[:,i]*chosen[:,j])[:,None] for i in range(k) for j in range(i+1,k))
        parts.append(np.column_stack(columns));rhs.append((int(b@digits)%4!=residue).astype(np.int8))
    return np.vstack(parts),np.concatenate(rhs)


def integer_field_obstruction(case,G,h,ray):
    """Lift a field Farkas proposal to independently replayable word moments."""
    from collections import defaultdict
    from scripts.search_relation_code_field_benders import recover_farkas
    proof=recover_farkas(G,h,np.empty((0,G.shape[1]),dtype=np.int64),ray,np.empty(0))
    if proof is None:return None
    count=len(case['selected']);inputs=case['width']-len(case['new_quarter_digits'])
    mask=(1<<inputs)-1;inequalities=defaultdict(int);zeros=defaultdict(int)
    for index,weight in proof['inequality_weights']:
        out,row=divmod(index,count);chosen=case['selected'][row]
        inequalities[(chosen&mask)|(out<<inputs)]+=weight
        zeros[chosen]-=weight
    result=dict(inequality_word_weights=sorted(inequalities.items()),zero_word_weights=sorted(zeros.items()),
        positive_rhs=proof['strict_integer_gap'],zero_weighted_moments=True,
        recovery_method='field_ray_then_exact_full_native_word_moments')
    result['independent_replay']=replay_farkas(case,result)
    return result


def field_filter(env,case,*,seconds=.5,exact=False):
    import gurobipy as gp
    G,h=field_design(case)
    with gp.Model('quarter_output_field_only',env=env) as model:
        model.Params.OutputFlag=0;model.Params.Threads=1;model.Params.SoftMemLimit=.6;model.Params.Method=1;model.Params.TimeLimit=seconds
        model.Params.FeasibilityTol=1e-9
        if exact:model.Params.InfUnbdInfo=1;model.Params.DualReductions=0
        q=model.addMVar(G.shape[1],lb=-gp.GRB.INFINITY);constraints=model.addConstr(G.astype(float)@q>=h.astype(float));model.optimize()
        result=dict(status=('field_feasible' if model.SolCount and np.min(G@q.X-h)>=-1e-7 else 'numeric_field_infeasible' if model.Status==gp.GRB.INFEASIBLE else 'field_unresolved'),numeric_status=int(model.Status))
        if exact and model.Status==gp.GRB.INFEASIBLE:
            proof=integer_field_obstruction(case,G,h,constraints.FarkasDual)
            if proof is not None:result.update(status='exact_field_obstruction',proof=proof)
        return result


def full_case(env,case,deadline,checkpoint=None):
    import gurobipy as gp
    width=case['width'];checker=HalfCubeOracle(case);_,Z=features(case['selected'],width);Z=Z.astype(np.int64)
    master={w^(1<<j) for w in case['selected'] for j in range(width)};master.update(case['selected'])
    result=dict(status='unresolved',trace=[],integer_candidates=[])
    with gp.Model('unbounded_quarter_retirement_feasibility',env=env) as model:
        model.Params.OutputFlag=0;model.Params.Threads=1;model.Params.SoftMemLimit=.8;model.Params.Method=1;model.Params.FeasibilityTol=1e-9
        q=model.addMVar(Z.shape[1],lb=-gp.GRB.INFINITY);model.addConstr(Z.astype(float)@q==0);active=set();radius=None
        def add(words):
            fresh=sorted(set(map(int,words))-active)
            if not fresh:return 0
            active.update(fresh);_,F,h=rows(case,fresh);model.addConstr(F.astype(float)@q>=h.astype(float));return len(fresh)
        add(master)
        for iteration in range(30):
            if time.monotonic()+.1>=deadline:break
            model.Params.TimeLimit=min(2,deadline-time.monotonic());model.optimize()
            step=dict(iteration=iteration,numeric_status=int(model.Status),solutions=int(model.SolCount));result['trace'].append(step)
            if not model.SolCount:
                result['status']='numeric_unbounded_master_infeasible' if model.Status==gp.GRB.INFEASIBLE else 'unresolved';break
            if radius is None:
                radius=model.addVar(lb=0);model.addConstr(q<=radius);model.addConstr(q>=-radius);model.setObjective(radius);continue
            values=q.X.copy();bad,audit=checker.scan(values,deadline=deadline);step['numeric_audit']=audit
            if bad is None:break
            if bad:
                step['new_cuts']=add(bad)
                if not step['new_cuts']:break
                continue
            result.update(status='numeric_complete_cube_NOT_integer_certificate',numeric_coefficients=tuple(map(float,values)))
            for candidate in common_denominator_candidates(values,Z,maximum=65536,denominator_limit=128):
                if time.monotonic()+.1>=deadline:break
                point=dict(coefficients=candidate,status='pending_exact_integer_audit');result['integer_candidates'].append(point)
                if checkpoint:checkpoint(result)
                bad,exact=checker.scan(candidate,exact=True,deadline=deadline)
                point.update(status=exact['status'],audit=exact)
                if checkpoint:checkpoint(result)
                if bad is None:break
                if not bad:
                    shared,physical=export_audited_core(case,candidate,exact)
                    result.update(status='verified_integer_quarter_retirement',core_coefficients=candidate,exact_core_audit=exact,shared_leaf=shared,disjoint_leaf=physical);return result
            break
    return result


def run(source,output,*,outputs=3,seconds=60,context=(),anchors=(),exact_fields=False):
    import gurobipy as gp
    if outputs not in (2,3,4) or not 1<=seconds<=120:raise ValueError('bounded collective quarter retirement required')
    start=time.monotonic();deadline=start+seconds;base=audited_active_core(source,deadline=deadline)
    base['protected_quarter_axes']=tuple(anchors);axes,kept,weights,unit=quarter_geometry(base)
    if len(kept)+outputs>22:raise ValueError('retirement exceeds the independently tested22-bit cube-filter guard')
    if context and outputs!=3:raise ValueError('bounded contextual grammar currently supports three outputs')
    codes=contextual_codes if context else uniform_codes
    grammar=[(digits,phase,code) for ones in range(outputs,0,-1) for digits in [(1,)*ones+(2,)*(outputs-ones)] for phase in range(4) for code in codes(digits,phase)]
    records=[];report=dict(format='cryptoqubo.current-quarter-retirement.v1',source=source,old_axes=axes,old_weights=weights,
        outputs=outputs,kept_variables=len(kept),grammar_size=len(grammar),records=records,status='running',
        public_catalog_mutated=False,uniform_linear_compiler_proved=False,other_code_representatives_or_parent_charts_NOT_excluded=True)
    report['retained_context_axes']=tuple(context)
    report.update(protected_quarter_axes=tuple(anchors),exact_field_ray_recovery=bool(exact_fields))
    def save():
        report.update(cases_tested=len(records),seconds=time.monotonic()-start);atomic_json(output,report)
    with gp.Env(empty=True) as env:
        env.setParam('OutputFlag',0);env.setParam('ThreadLimit',1);env.start()
        for digits,phase,code in grammar:
            if time.monotonic()+.1>=deadline:report['status']='deadline_partial_uniform_grammar';save();return report
            case=(contextual_case(base,digits,phase,code,context) if context else quarter_case(base,digits,phase,code))
            row=dict(digits=digits,phase=phase,code=code);records.append(row)
            obstruction=find_parity_cube_obstruction(case)
            if obstruction is not None:row['exact_cube_obstruction']=obstruction
            else:
                row['field']=field_filter(env,case,seconds=min(.5,max(.01,deadline-time.monotonic())),exact=exact_fields)
                if row['field']['status']=='field_feasible':
                    def checkpoint_trial(trial):row['coefficient_search']=trial;save()
                    trial=full_case(env,case,min(deadline,time.monotonic()+6),checkpoint=checkpoint_trial);row['coefficient_search']=trial
                    if trial['status']=='verified_integer_quarter_retirement':
                        report.update(status='verified_smaller_quarter_leaf',case=case,certificate=trial);save()
                        print(dict(status=report['status'],variables=trial['disjoint_leaf']['existing_variables'],maxQ=trial['disjoint_leaf']['max_abs_coefficient']),flush=True);return report
            if len(records)%5==0:save()
    report['status']='complete_contextual_quarter_grammar' if context else 'complete_uniform_quarter_grammar';save()
    print(dict(status=report['status'],outputs=outputs,tested=len(records),exact_cubes=sum('exact_cube_obstruction' in r for r in records)),flush=True);return report


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--source',type=Path,required=True)
    p.add_argument('--output',type=Path,required=True);p.add_argument('--outputs',type=int,default=3);p.add_argument('--seconds',type=float,default=60)
    p.add_argument('--context',default='',help='comma-separated retained native axes; their parity is the Boolean context')
    p.add_argument('--anchor',default='',help='comma-separated physical quarter states to KEEP, not replace')
    p.add_argument('--exact-fields',action='store_true',help='recover and independently replay integer field-LP infeasibility certificates')
    a=p.parse_args();data=json.loads(a.source.read_text());source=data.get('shared_leaf',data.get('source',data))
    context=tuple(int(i) for i in a.context.split(',')) if a.context else ()
    anchors=tuple(int(i) for i in a.anchor.split(',')) if a.anchor else ()
    run(source,a.output,outputs=a.outputs,seconds=a.seconds,context=context,anchors=anchors,exact_fields=a.exact_fields)
