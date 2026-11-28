"""Replace a residual radix jointly, rather than delete fixed source digits.

Finite, small controller cubes from independently verified1024/2048 sources.
Use exact arithmetic groups and one-of-fibre choices. Unbounded fixed-teacher
LPs are diagnostic only: their failure NEVER prunes other representatives.
The subsequent integer cap32 is a practical search restriction, not a theorem.
Shared, disjoint, affine-port and high-orbit costs remain separately counted.
"""
from pathlib import Path
import argparse
import sys
import time
import numpy as np

ROOT=Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:sys.path.insert(0,str(ROOT))
from scripts.search_routed_copy_inverse_leaf import geometry,rows,HalfCubeOracle,wrap
from scripts.search_offset_fiber_any_inverse import any_integer_point
from scripts.polish_streaming_fixed_leaf import atomic_json,score,common_denominator_candidates
from sat_qubo.shared_inverse_leaf import restrict_coefficients,verify_shared_leaf,metrics


def residual_geometry(old,state_digits):
    m=old['modulus'];period=m//64
    digits=tuple(state_digits)
    if m not in (1024,2048) or len(digits)>6 or any(type(w) is not int or not 0<w<period for w in digits):
        raise ValueError('finite nonzero residual radix required')
    na=old['left_active'];k=old['width']-na
    controllers=tuple(old['active_source_axes'].index(i) for i in old['right_source_axes'])
    tail=tuple(i for i in range(na) if i not in controllers)
    if any(old['left_weights'][i]%64 for i in tail):
        raise ValueError('source remainder is not a64-divisible state')
    g=k+len(digits)
    if not 1<=k<=7 or g>13:raise ValueError('small controller/state cube guard')
    case=dict(modulus=m,width=g,left_offset=old['left_offset'],right_offset=old['right_offset'],
        left_weights=tuple(old['left_weights'][i] for i in controllers)+tuple(64*w for w in digits),
        right_weights=tuple(old['right_weights'][na:])+(0,)*len(digits))
    words=np.arange(1<<g,dtype=np.uint64);bits,F,bounds=rows(case,words)
    groups=tuple(tuple(int(w) for w in words[(bounds==0)&((words&((1<<k)-1))==u)]) for u in range(1<<k))
    if any(not group for group in groups):return None
    case.update(controller_variables=k,state_digits=digits,source_high_weights=old['free_right_weights'])
    return case,F,bounds,groups


def portfolio(period):
    # Complete dyadic tiling plus one redundant digit: size grows by one,
    # rather than retaining all previously synthesized majority outputs.
    binary=tuple(1<<j for j in range(period.bit_length()-1))
    extras=sorted({1,2,3,4,5,6,7,8,period//4,period//2})
    return tuple(dict.fromkeys(tuple(sorted((*binary,w))) for w in extras if w<period))


def shared_candidate(case,q):
    g=case['width'];m=case['modulus'];high=tuple(case['source_high_weights'])
    leaf=dict(modulus=m,target=1,variables=g+3,auxiliary_bits=0,
        left_offset=case['left_offset'],right_offset=case['right_offset'],
        left_weights=(*case['left_weights'],*((-w)%m for w in high)),
        right_weights=(*case['right_weights'],*high),
        coefficients=restrict_coefficients(q,tuple((i,0,1) for i in range(g)),g+3),
        interface='two_overlapping_linear_residue_decoders',
        legacy_disjoint_radix_entry=False,uniform_linear_recurrence_proved=False,
        residual_state_digits=case['state_digits'],residual_quantum=64)
    leaf['verification']=verify_shared_leaf(leaf)
    leaf['metrics']=metrics(leaf)
    return leaf


def exact_small_candidate(F,bounds,groups,point):
    if len(point)!=F.shape[1] or any(int(v)!=v for v in point) or sum(abs(int(v)) for v in point)>=2**60:
        raise ValueError('safe exact integer point required')
    energy=F.astype(np.int64)@np.asarray(point,dtype=np.int64)
    if np.any(energy<bounds) or any(not any(energy[w]==0 for w in group) for group in groups):return False
    return True


def run(modulus,output,seconds=100):
    import gurobipy as gp
    if modulus not in (1024,2048) or not 1<=seconds<=150:raise ValueError('finite residual replacement experiment')
    start=time.monotonic();deadline=start+seconds;old=geometry(modulus);records=[];positive=None
    with gp.Env(empty=True) as env:
        env.setParam('OutputFlag',0);env.setParam('ThreadLimit',1);env.start()
        for digits in portfolio(modulus//64):
            if time.monotonic()>=deadline:break
            data=residual_geometry(old,digits)
            if data is None:
                records.append(dict(state_digits=digits,status='incomplete_arithmetic_fibres'));continue
            case,F,bounds,groups=data;n=F.shape[1];selected=tuple(min(group,key=lambda w:(w.bit_count(),w)) for group in groups)
            stage=dict(state_digits=digits,shared_active_variables=case['width'],
                arithmetic_groups=len(groups),complete_representatives=sum(map(len,groups)),
                exact_UNSAT_proved=False)
            records.append(stage);point=None;hint=np.zeros(n)
            with gp.Model('residual_fixed_teacher_unbounded_LP',env=env) as model:
                model.Params.Threads=1;model.Params.SoftMemLimit=.5
                model.Params.TimeLimit=min(1.,max(.01,deadline-time.monotonic()))
                q=model.addMVar(n,lb=-gp.GRB.INFINITY)
                model.addMConstr(F.astype(float),q,gp.GRB.GREATER_EQUAL,bounds.astype(float))
                model.addMConstr(F[list(selected)].astype(float),q,gp.GRB.EQUAL,np.zeros(len(selected)))
                model.setObjective(0);model.optimize()
                stage['fixed_teacher_numeric_LP_status']=int(model.Status)
                if model.SolCount:
                    hint=q.X.copy()
                    for candidate in common_denominator_candidates(hint,F[list(selected)],maximum=32,denominator_limit=32):
                        if exact_small_candidate(F,bounds,groups,candidate):point=candidate;break
            if point is None and time.monotonic()<deadline:
                pool=tuple(w for group in groups for w in group);indices=[];cursor=0
                for group in groups:indices.append(tuple(range(cursor,cursor+len(group))));cursor+=len(group)
                point,meta=any_integer_point(F,bounds,F[list(pool)],indices,hint,
                    min(6.,max(.01,deadline-time.monotonic())),coefficient_cap=32)
                stage['complete_fibre_integer']=meta
            if point is None:
                stage['status']='no_incumbent_not_global_UNSAT';continue
            if not exact_small_candidate(F,bounds,groups,point):raise AssertionError('small integer cube replay failed')
            leaf=shared_candidate(case,tuple(map(int,point)))
            routed=geometry(modulus,leaf);oracle=HalfCubeOracle(routed)
            bad,audit=oracle.scan(routed['seed'],exact=True,deadline=deadline)
            if bad is None:
                stage['status']='disjoint_cube_audit_deadline';break
            if bad:raise AssertionError('nonnegative COPY composition failed')
            certificate=wrap(routed,routed['seed'],audit,offset_penalty='joint')
            stage.update(status='verified_integer_leaf',shared_metrics=leaf['metrics'],
                actual_disjoint_variables=certificate['existing_variables'],disjoint_score=score(certificate['coefficients']))
            positive=dict(format='cryptoqubo.routed-counted-COPY-inverse-leaf.v1',modulus=modulus,
                status='verified_compact_residual_reencoding',stop_reason='verified_integer_leaf',
                seed_source=leaf,seed_core_coefficients=routed['seed'],best_core_coefficients=routed['seed'],
                verified_zero_origin_gauge=routed['verified_zero_origin_gauge'],offset_penalty='joint',
                best_certificate=certificate,best_score=score(certificate['coefficients']),
                method='whole_residual_radix_replacement_complete_fibre_ANY',
                uniform_linear_recurrence_proved=False,global_minimality_proved=False,
                exact_UNSAT_proved=False,public_catalog_mutated=False)
            break
    report=positive or dict(format='cryptoqubo.reencoded-residual-radix-probe.v1',modulus=modulus,
        status='no_new_certificate',best_certificate=None,exact_UNSAT_proved=False,
        uniform_linear_recurrence_proved=False,public_catalog_mutated=False)
    report.update(stages=records,seconds=time.monotonic()-start,
        scope='One fixed affine controller kernel,dyadic tiling plus one redundant state digit. Finite practical cap32,not exhaustive radices or a uniform family.')
    atomic_json(output,report)
    print(dict(modulus=modulus,status=report['status'],attempted=len(records),best=report.get('best_score'),seconds=report['seconds']),flush=True)
    return report


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--modulus',type=int,choices=(1024,2048),required=True)
    p.add_argument('--output',type=Path,required=True);p.add_argument('--seconds',type=float,default=100)
    a=p.parse_args();run(a.modulus,a.output,a.seconds)
