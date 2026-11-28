"""Fast LP-first scalar carry search with two retained nonlinear contexts.

For one output, E(x,1)-E(x,0) is affine in the inputs. Correct deterministic
zero parity therefore needs a linear separator on the parent care domain.
Reject impossible classifiers using only12 continuous variables, then solve
the full quadratic zero/gap LP for the surviving fixed Boolean functions.
Only exact integer local audits and full conditional composition give results.
Failure covers a finite phase/window grammar, not all affine phases/radices.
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
from scripts.polish_streaming_fixed_leaf import atomic_json,features,common_denominator_candidates
from scripts.synthesize_promoted_carry_relation_cell import audit_cell
from scripts.compile_conditional_promoted_carry import compile_record


def set_classifier_truth(constraints,truth):
    truth=np.asarray(truth,dtype=np.int8)
    if np.any((truth!=0)&(truth!=1)):raise ValueError('binary classifier targets required')
    constraints.Sense=np.where(truth,'<','>');constraints.RHS=(1-2*truth).astype(float)


def fixed_conditional_cell(env,bits,truth,inputs,*,seconds=2):
    import gurobipy as gp
    words=np.asarray([sum(int(v)<<i for i,v in enumerate(row)) for row in bits],dtype=np.uint64)
    allwords=np.concatenate((words,words+(1<<inputs)))
    _,F=features(allwords,inputs+1);F=F.astype(float)
    required=np.concatenate((truth,1-truth)).astype(float)
    selected=words+(truth.astype(np.uint64)<<inputs);_,Z=features(selected,inputs+1)
    with gp.Model('fixed_conditional_scalar_zero_gap',env=env) as model:
        model.Params.Threads=1;model.Params.SoftMemLimit=.4;model.Params.Method=1;model.Params.TimeLimit=seconds
        model.Params.FeasibilityTol=1e-9
        q=model.addMVar(F.shape[1],lb=-gp.GRB.INFINITY)
        model.addConstr(F@q>=required);model.addConstr(Z.astype(float)@q==0);model.setObjective(0)
        model.optimize()
        if not model.SolCount:return None,int(model.Status)
        table=0;live=0
        for p,v in zip(words,truth):
            if live>>int(p)&1 and (table>>int(p)&1)!=int(v):return None,int(model.Status)
            table|=int(v)<<int(p);live|=1<<int(p)
        for proposal in common_denominator_candidates(q.X,Z,maximum=1000000,denominator_limit=256):
            cell=audit_cell(inputs,1,proposal,table,live,conditional=True)
            if cell:return dict(integer_cell=cell,parity_table=table,live_pattern_mask=live),int(model.Status)
    return None,int(model.Status)


def run(source,output,*,seconds=90,phase_order=2,minimum_phase_order=0,shard=0,shards=4):
    import gurobipy as gp
    if not 1<=seconds<=150 or not 0<=minimum_phase_order<=phase_order<=4 or not 1<=shards<=4 or not 0<=shard<shards:
        raise ValueError('finite sharded scalar LP grammar required')
    started=time.monotonic();saved=json.loads(source.read_text());base=audited_active_core(saved['source']);g=promoted_geometry(base)
    raw=tuple(i for i,w in enumerate(base['right_weights']) if w)+(base['width'],)
    contexts=tuple(i for i in range(base['width']) if i not in raw);pairs=list(combinations(contexts,2))
    column_truth=np.asarray([[c>>j&1 for j in range(len(g['words']))] for c in g['columns']],dtype=np.int8)
    phases=[p for size in range(minimum_phase_order,phase_order+1) for p in combinations(range(len(g['columns'])),size)]
    deadline=time.monotonic()+seconds;count=0;full=0;numeric_reject=0;unknown=0;completed=[];matches=[]
    result=dict(format='cryptoqubo.conditional-scalar-carry-LP-scan.v1',source=saved['source'],
        shard=shard,shards=shards,phase_order=phase_order,minimum_phase_order=minimum_phase_order,pair_grammar=pairs,
        phase_count=len(phases),status='running',completed_context_pairs=[],matches=[],
        public_catalog_mutated=False,global_infeasibility_NOT_claimed=True,uniform_linear_compiler_proved=False)
    def save():
        result.update(classifier_checks=count,classifier_numeric_rejections=numeric_reject,
            classifier_unknown=unknown,full_quadratic_LPs=full,completed_context_pairs=completed,
            matches=matches,seconds=time.monotonic()-started)
        atomic_json(output,result)
    with gp.Env(empty=True) as env:
        env.setParam('OutputFlag',0);env.setParam('ThreadLimit',1);env.start()
        for number,pair in enumerate(pairs):
            if number%shards!=shard:continue
            axes=(*raw,*pair);bits=np.asarray([[w>>i&1 for i in axes] for w in g['words']],dtype=np.int8)
            A=np.column_stack((bits,np.ones(len(bits),dtype=np.int8))).astype(float)
            carry=np.asarray([g['carry']>>j&1 for j in range(len(g['words']))],dtype=np.int8)
            with gp.Model('necessary_scalar_threshold_on_actual_parent_zeros',env=env) as model:
                model.Params.Threads=1;model.Params.SoftMemLimit=.4;model.Params.Method=1;model.Params.FeasibilityTol=1e-9
                v=model.addMVar(len(axes)+1,lb=-gp.GRB.INFINITY)
                constraints=model.addConstr(A@v>=np.ones(len(bits)));model.setObjective(0)
                for phase in phases:
                    remaining=deadline-time.monotonic()
                    if remaining<.1:break
                    truth=carry.copy()
                    for i in phase:truth^=column_truth[i]
                    set_classifier_truth(constraints,truth)
                    model.Params.TimeLimit=min(.3,remaining);model.optimize();count+=1
                    if model.Status==gp.GRB.INFEASIBLE:numeric_reject+=1;continue
                    if not model.SolCount:unknown+=1;continue
                    signs=1-2*truth
                    if np.min(signs*(A@v.X))<1-1e-7:unknown+=1;continue
                    full+=1
                    candidate,status=fixed_conditional_cell(env,bits,truth,len(axes),seconds=min(2,max(.01,deadline-time.monotonic())))
                    if candidate:
                        record=dict(candidate,source=saved['source'],input_axes=axes,outputs=1,
                            conditional_on_parent_zero_domain=True,phase_seed=phase)
                        built=compile_record(record)
                        matches.append(dict(cell=record,compiled=built))
                        result['status']='verified_constructed_scalar_lift';save();return result
                else:
                    completed.append(pair);save();continue
                break
    result['status']='complete_finite_scalar_phase_grammar' if len(completed)==sum(i%shards==shard for i in range(len(pairs))) else 'deadline_partial_finite_grammar'
    save();print({k:result[k] for k in ('status','classifier_checks','classifier_numeric_rejections','classifier_unknown','full_quadratic_LPs','seconds')},flush=True)
    return result


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--source',type=Path,required=True)
    p.add_argument('--output',type=Path,required=True);p.add_argument('--seconds',type=float,default=90)
    p.add_argument('--phase-order',type=int,default=2);p.add_argument('--shard',type=int,default=0);p.add_argument('--shards',type=int,default=4)
    p.add_argument('--minimum-phase-order',type=int,default=0)
    a=p.parse_args();run(a.source,a.output,seconds=a.seconds,phase_order=a.phase_order,
        minimum_phase_order=a.minimum_phase_order,shard=a.shard,shards=a.shards)
