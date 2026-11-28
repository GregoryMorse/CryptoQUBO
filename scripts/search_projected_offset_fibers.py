"""Finite compact children of a proven decoder: coverage FIRST, then LP/ILP.

Delete only existing left digits and absorb their fixed even contribution in
the already counted odd offset digit. Every low inverse fiber must survive.
No minimum-width or all-radix claim follows from failure of these children.
"""
from itertools import combinations
from pathlib import Path
import argparse
import sys
import time
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:sys.path.insert(0,str(ROOT))
from scripts.search_offset_routed_inverse_leaf import offset_geometry,wrap_offset
from scripts.search_offset_fiber_any_inverse import arithmetic_fibers,selected_zeros,any_integer_point
from scripts.search_routed_copy_inverse_leaf import rows,HalfCubeOracle
from scripts.polish_streaming_fixed_leaf import score,atomic_json,common_denominator_candidates
from sat_qubo.shared_inverse_leaf import restrict_coefficients


def projected_geometry(modulus,axes,context,source=None):
    base=offset_geometry(modulus,source);old=base['unpinned_case'];na=old['left_active']
    axes=tuple(axes)
    if (not 1<=len(axes)<=3 or len(set(axes))!=len(axes) or
        any(type(i) is not int or not 0<=i<na for i in axes) or
        type(context) is not int or context<0 or context & ~sum(1<<i for i in axes)):
        raise ValueError('one to three exact existing left digits and their fixed context required')
    axes=tuple(sorted(axes));kept=tuple(i for i in range(base['width']) if i not in axes)
    core_kept=tuple(i for i in kept if i<old['width'])
    def aliases(n,indices):
        return tuple((indices.index(i),0,1) if i in indices else (None,(context>>i)&1,0) for i in range(n))
    def pack(word):return sum(((word>>i)&1)<<j for j,i in enumerate(kept))
    removed_sum=sum(old['left_weights'][i] for i in axes if context>>i&1)
    lo=(old['left_offset']+removed_sum)%modulus;ro=old['right_offset']
    child_old=dict(old,width=old['width']-len(axes),left_active=na-len(axes),left_offset=lo,
        left_weights=tuple(old['left_weights'][i] for i in core_kept),
        right_weights=tuple(old['right_weights'][i] for i in core_kept))
    seed=restrict_coefficients(base['seed'],aliases(base['width'],kept),len(kept))
    teacher=tuple(pack(w) for w in base['selected'] if w & sum(1<<i for i in axes)==context)
    child=dict(base,width=len(kept),original_core_variables=child_old['width'],unpinned_case=child_old,
        left_weights=(*child_old['left_weights'],lo,0),right_weights=(*child_old['right_weights'],0,ro),
        seed=seed,selected=teacher,offset_one_ports=(len(kept)-2,len(kept)-1),
        removed_left_axes=axes,removed_left_context=context)
    if np.any(rows(child,teacher)[2]):raise AssertionError('surviving source zeros changed arithmetic truth')
    return child


def complete_child_contexts(base,count):
    if not 1<=count<=3:raise ValueError('finite1..3digit child census only')
    groups=arithmetic_fibers(base);na=base['unpinned_case']['left_active'];result=[]
    for axes in combinations(range(na),count):
        mask=sum(1<<i for i in axes);allowed={w&mask for w in groups[0]}
        for group in groups[1:]:
            allowed.intersection_update(w&mask for w in group)
            if not allowed:break
        result.extend((axes,context) for context in sorted(allowed))
    return tuple(result)


def fixed_teacher_LP(case,groups,master,oracle,deadline):
    """Unbounded real feasibility before bounded integer coefficient search."""
    import gurobipy as gp
    hint=np.asarray(case['seed'],dtype=float);chosen=[]
    for group in groups:
        _,F,_=rows(case,group);energy=F@hint
        chosen.append(min(zip(energy,group))[1])
    _,zeroF,_=rows(case,chosen);stages=[]
    with gp.Env(empty=True) as env:
        env.setParam('OutputFlag',0);env.setParam('ThreadLimit',1);env.start()
        with gp.Model('projected_decoder_feasibility_first',env=env) as model:
            model.Params.Threads=1;model.Params.SoftMemLimit=.5;model.Params.Method=1
            model.Params.FeasibilityTol=1e-9
            q=model.addMVar(len(hint),lb=-gp.GRB.INFINITY)
            _,F,bounds=rows(case,sorted(master))
            model.addMConstr(F.astype(float),q,gp.GRB.GREATER_EQUAL,bounds.astype(float))
            model.addMConstr(zeroF.astype(float),q,gp.GRB.EQUAL,np.zeros(len(zeroF)))
            model.setObjective(0);model.Params.TimeLimit=min(2.,max(.01,deadline-time.monotonic()));model.optimize()
            stages.append(dict(stage='unbounded_fixed_teacher_feasibility_first',numeric_status=int(model.Status),
                exact_UNSAT_proved=False,all_arithmetic_representatives_unique=sum(map(len,groups))==len(groups)))
            if not model.SolCount:return None,zeroF,stages
            radius=model.addVar(lb=0);model.addConstr(q<=radius);model.addConstr(q>=-radius)
            model.setObjective(radius,gp.GRB.MINIMIZE)
            for iteration in range(12):
                if time.monotonic()>=deadline:break
                model.Params.TimeLimit=min(2.,max(.01,deadline-time.monotonic()));model.optimize()
                if not model.SolCount:break
                hint=q.X.copy();bad,audit=oracle.scan(hint,deadline=deadline)
                if bad is None:break
                if not bad:
                    stages.append(dict(stage='numeric_complete_cube_relaxation_not_certificate',radius=float(radius.X),
                        master_rows=len(master),integer_certificate=False))
                    return hint,zeroF,stages
                novel=sorted(set(bad)-master)
                if not novel:break
                master.update(novel);_,F,bounds=rows(case,novel)
                model.addMConstr(F.astype(float),q,gp.GRB.GREATER_EQUAL,bounds.astype(float))
            stages.append(dict(stage='fixed_teacher_numeric_unresolved_or_negative',exact_UNSAT_proved=False))
    return None,zeroF,stages


def run(modulus,count,output,seconds=120):
    if not 1<=seconds<=150:raise ValueError('finite child-search deadline required')
    start=time.monotonic();deadline=start+seconds;base=offset_geometry(modulus)
    contexts=complete_child_contexts(base,count);seen=set();attempts=[];best=None;best_case=None;bestq=None
    best_selected=None;reason='finite_child_set_exhausted';cap=32
    # There are64 complete23-variable children for1024, not arbitrary radices.
    for axes,context in contexts:
        if time.monotonic()>=deadline:reason='deadline';break
        case=projected_geometry(modulus,axes,context,base['source']);old=case['unpinned_case']
        key=(tuple(sorted((old['left_offset'],*old['left_weights'][:old['left_active']],
                            *((-w)%modulus for w in old['free_right_weights'])))),
             tuple(sorted((old['right_offset'],*old['right_weights'][old['left_active']:],*old['free_right_weights']))))
        if key in seen:continue
        seen.add(key);groups=arithmetic_fibers(case);pool=tuple(w for g in groups for w in g)
        oracle=HalfCubeOracle(case);bad,source_audit=oracle.scan(case['seed'],exact=True,deadline=deadline)
        if bad is None:reason='seed_oracle_deadline';break
        if bad:raise AssertionError('projected source lost whole-cube nonnegativity/separation')
        master=set(pool)
        representatives=tuple(min(g) for g in groups)
        master.update(w^(1<<i) for w in representatives for i in range(case['width']))
        master.update(map(int,np.random.default_rng(400).choice(1<<case['width'],256,replace=False)))
        local_deadline=min(deadline,time.monotonic()+15)
        hint,zeroF,stages=fixed_teacher_LP(case,groups,master,oracle,local_deadline)
        attempt=dict(axes=axes,context=context,core_variables=case['width'],actual_variables=case['width']+6,
            groups=len(groups),pool=len(pool),stages=stages,verified=False)
        attempts.append(attempt)
        def consider(point):
            nonlocal best,best_case,bestq,best_selected
            if max(map(abs,point))>cap:return False
            try:chosen=selected_zeros(case,point,groups)
            except ValueError:return False
            bad,audit=oracle.scan(point,exact=True,deadline=local_deadline)
            if bad is None or bad:return False
            candidate=wrap_offset(dict(case,selected=chosen),point,audit)
            if best is None or score(candidate['coefficients'])<score(best['coefficients']):
                best,best_case,bestq,best_selected=candidate,case,tuple(map(int,point)),chosen
            attempt['verified']=True;attempt['score']=score(candidate['coefficients'])
            return True
        if hint is not None:
            for point in common_denominator_candidates(hint,zeroF,maximum=32,denominator_limit=8):
                if consider(point):break
                if time.monotonic()>=local_deadline:break
        # An LP rejection of the sole representative is a cheap practical
        # filter, NOT an exact certificate. Multi-representative fibers still
        # receive an ANY solve, which removes the provisional teacher choice.
        if not attempt['verified'] and (hint is not None or len(pool)>len(groups)):
            _,poolF,_=rows(case,pool);cursor=0;index_groups=[]
            for group in groups:
                index_groups.append(tuple(range(cursor,cursor+len(group))));cursor+=len(group)
            for iteration in range(3):
                if time.monotonic()>=local_deadline:break
                _,F,bounds=rows(case,sorted(master))
                point,stage=any_integer_point(F,bounds,poolF,index_groups,
                    hint if hint is not None else case['seed'],min(5.,max(.01,local_deadline-time.monotonic())),
                    coefficient_cap=cap)
                stages.append(dict(stage='bounded_integer_ANY',**stage))
                if point is None:break
                iq=np.asarray(point,dtype=np.int64)
                if np.any(F.astype(np.int64)@iq<bounds):raise AssertionError('integer child master replay failed')
                if consider(point):break
                bad,audit=oracle.scan(point,exact=True,deadline=local_deadline)
                if bad is None:break
                novel=set(bad)-master
                if not novel:break
                master.update(novel);hint=point
        print(dict(modulus=modulus,axes=axes,context=context,verified=attempt['verified'],
            attempted=len(attempts),best=score(best['coefficients']) if best else None),flush=True)
        if best is not None:reason='verified_smaller_child';break
    report=dict(format='cryptoqubo.offset-fiber-projected-inverse-leaf.v1',modulus=modulus,
        status='verified_integer_positive' if best else 'no_new_integer_certificate',stop_reason=reason,
        seed_source=base['source'],seed_core_coefficients=best_case['seed'] if best_case else None,
        removed_left_axes=best_case['removed_left_axes'] if best_case else None,
        removed_left_context=best_case['removed_left_context'] if best_case else None,
        best_core_coefficients=bestq,selected_core_zero_words=best_selected,best_certificate=best,
        best_score=score(best['coefficients']) if best else None,
        complete_child_contexts=len(contexts),distinct_children_attempted=len(attempts),attempts=attempts,
        coefficient_cap=cap,original_teacher_zeros_required=False,public_catalog_mutated=False,
        exact_UNSAT_proved=False,uniform_linear_recurrence_proved=False,global_minimality_proved=False,
        seconds=time.monotonic()-start)
    atomic_json(output,report);return report


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--modulus',type=int,choices=(1024,2048),required=True)
    p.add_argument('--delete-count',type=int,choices=(1,2,3),required=True);p.add_argument('--output',type=Path,required=True)
    p.add_argument('--seconds',type=float,default=120);a=p.parse_args();run(a.modulus,a.delete_count,a.output,a.seconds)
