"""One-shot conditional scalar QUBO with ANY zero per semantic group.

Do not require an old representative to survive at both promoted input
values. The master chooses affine top-bit phases AND one zero witness per
actual child residue-prefix group. Every old-parent care word still has
nonnegative energy and an invalid-output gap. Exact integer cell/domain,
all actual zeros,unit coverage,COPYs and offsets gate every result.
"""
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
from scripts.compile_conditional_promoted_carry import compile_record,promoted_port_accounting
from itertools import combinations


def read_parent_source(path,parent=None):
    """Explicit immutable snapshot selection, never an implicit catalog swap."""
    data=json.loads(path.read_text())
    if 'sources' in data:
        choices=[s for s in data['sources'] if s['modulus']==parent]
        if len(choices)!=1:raise ValueError('explicit unique --parent required for a source bundle')
        return choices[0]
    source=data.get('source',data)
    if parent is not None and source.get('modulus')!=parent:raise ValueError('explicit parent modulus does not match snapshot')
    return source


def solve(source,*,seconds=45,normalized=False,checkpoint=None,outputs=1,max_port_increment=None,retain_all_parent_zeros=False):
    import gurobipy as gp
    if not 1<=seconds<=90 or outputs not in (1,2,3,4):raise ValueError('finite grouped relation solve required')
    if max_port_increment is not None and (type(max_port_increment) is not int or max_port_increment<2+outputs):
        raise ValueError('port budget must cover the promoted input and all output states')
    start=time.monotonic();base=audited_active_core(source);g=promoted_geometry(base)
    n=base['width'];inputs=n+1;N=len(g['words']);words=np.asarray(g['words'],dtype=np.uint64)
    X=np.asarray([[w>>i&1 for i in range(inputs)] for w in g['words']],dtype=np.int8)
    A=np.column_stack((np.ones(N,dtype=np.int8),X)).astype(float)
    carry=np.asarray([g['carry']>>i&1 for i in range(N)],dtype=float)
    codes=range(1<<outputs);width=inputs+outputs
    _,F=features(np.concatenate([words+(code<<inputs) for code in codes]),width);F=F.astype(float)
    groups={};H=g['modulus']//8
    for i,w in enumerate(g['words']):
        old=w&((1<<n)-1);u=w>>n
        y=(base['right_offset']+sum(v*(old>>j&1) for j,v in enumerate(base['right_weights']))+g['unit']*u)%H
        groups.setdefault(y,[]).append(i)
    if set(groups)!=set(range(1,H,2)):raise ValueError('child residue-prefix group coverage incomplete')
    selection_groups=tuple((i,) for i in range(N)) if retain_all_parent_zeros else tuple(groups.values())
    result=dict(format='cryptoqubo.semantic-group-ANY-scalar-lift.v1' if outputs==1 else 'cryptoqubo.semantic-group-ANY-relation-lift.v1',source=source,
        parent_modulus=base['modulus'],modulus=g['modulus'],parent_care_rows=N,
        child_semantic_groups=len(groups),group_sizes=tuple(len(groups[y]) for y in sorted(groups)),
        normalized=normalized,status='unresolved',integer_cell=None,public_catalog_mutated=False,
        outputs=outputs,max_port_increment=max_port_increment,
        retain_all_parent_zeros=retain_all_parent_zeros,zero_selection_groups=len(selection_groups),
        uniform_linear_compiler_proved=False,invalid_parent_care_rows_NOT_dropped=True)
    def save():
        result['seconds']=time.monotonic()-start
        if checkpoint:checkpoint(result)
    with gp.Env(empty=True) as env:
        env.setParam('OutputFlag',0);env.setParam('ThreadLimit',1);env.start()
        with gp.Model('ANY_child_semantic_prefix_scalar_zero_graph',env=env) as model:
            model.Params.Threads=1;model.Params.SoftMemLimit=.8;model.Params.MIPFocus=1
            model.Params.PreSOS1BigM=0;model.Params.FeasibilityTol=1e-9;model.Params.IntFeasTol=1e-9
            q=model.addMVar(F.shape[1],lb=-1 if normalized else -gp.GRB.INFINITY,
                ub=1 if normalized else gp.GRB.INFINITY)
            phase=model.addMVar(inputs+1,vtype=gp.GRB.BINARY)
            if max_port_increment is not None:
                charged=[i+1 for i,v in enumerate(base['left_weights']) if not v]
                if charged:model.addConstr(phase[np.asarray(charged)].sum()<=max_port_increment-2-outputs)
            label=model.addMVar(N,vtype=gp.GRB.BINARY)
            wraps=model.addMVar(N,lb=0,ub=(inputs+2)//2,vtype=gp.GRB.INTEGER)
            model.addConstr(A@phase+carry==label+2*wraps)
            # Complementing the new output flips this coupler and the affine
            # offset phase,so <=0 is a lossless symmetry with constant phase free.
            pairs=list(combinations(range(width),2))
            for j in range(outputs):model.addConstr(q[width+pairs.index((inputs-1,inputs+j))]<=0)
            model.addConstr(F@q>=0)
            if normalized:
                margin=model.addMVar(1,lb=0,ub=1);mixed=model.addMVar(N,lb=0,ub=1)
                model.addConstr(mixed<=label);model.addConstr(mixed<=margin[0])
                model.addConstr(mixed>=margin[0]-(1-label))
                for code in codes:model.addConstr(F[code*N:(code+1)*N]@q>=(margin[0]-mixed if code.bit_count()%2 else mixed))
                model.setObjective(margin[0],gp.GRB.MAXIMIZE);model.Params.BestObjStop=1e-4
            else:
                for code in codes:model.addConstr(F[code*N:(code+1)*N]@q>=(1-label if code.bit_count()%2 else label))
                model.setObjective(0);model.Params.SolutionLimit=1
            choose=model.addMVar((1<<outputs)*N,vtype=gp.GRB.BINARY)
            for code in codes:model.addConstr(choose[code*N:(code+1)*N]<=(label if code.bit_count()%2 else 1-label))
            qvars=q.tolist()
            for i,row in enumerate(F):
                indices=np.flatnonzero(row);expression=gp.LinExpr(row[indices].tolist(),[qvars[int(j)] for j in indices])
                if normalized:model.addConstr(expression<=float(row.sum())*(1-choose[i]))
                else:model.addGenConstrIndicator(choose[i],True,expression,gp.GRB.EQUAL,0)
            for rows in selection_groups:
                model.addConstr(choose[np.asarray([i+code*N for code in codes for i in rows])].sum()==1)
            model.Params.TimeLimit=max(.01,seconds-(time.monotonic()-start));save();model.optimize()
            result.update(numeric_status=int(model.Status),solutions=int(model.SolCount),runtime=float(model.Runtime))
            if model.SolCount:
                scale=float(margin.X[0]) if normalized else 1.
                if scale<=1e-8:
                    result['status']='zero_margin_only_NOT_infeasibility';save();return result
                p=np.rint(phase.X).astype(np.int64);truth=np.rint(label.X).astype(np.int64)
                if np.any((A.astype(np.int64)@p+carry.astype(np.int64))%2!=truth):
                    raise ValueError('integer affine phase failed exact replay')
                selected=np.flatnonzero(choose.X>.5);required=tuple(sorted({int(words[int(i)%N]) for i in selected}))
                selected_words=[int(words[int(i)%N])+((int(i)//N)<<inputs) for i in selected]
                accounting=promoted_port_accounting(base,tuple(map(int,p)),outputs)
                if max_port_increment is not None and accounting['increment']>max_port_increment:
                    raise ValueError('selected affine phase violates exact port budget')
                result['numeric_port_accounting']=accounting
                _,Z=features(selected_words,width);values=q.X.copy()/scale
                care=tuple((int(w),int(t)) for w,t in zip(words,truth))
                result.update(numeric_phase=tuple(map(int,p)),numeric_coefficients=tuple(map(float,values)),
                    parity_by_live_pattern=care,required_zero_patterns=required,selected_care_words=selected_words)
                for candidate in common_denominator_candidates(values,Z,maximum=1000000,denominator_limit=1024):
                    cell=audit_sparse_conditional_cell(inputs,outputs,candidate,care,required_zero_patterns=required)
                    if cell:
                        record=dict(source=source,input_axes=tuple(range(inputs)),outputs=outputs,affine_phase=tuple(map(int,p)),
                            integer_cell=cell,parity_by_live_pattern=care,required_zero_patterns=required)
                        built=compile_record(record,exact_local_minimum=True)
                        if max_port_increment is not None and built['port_accounting']['increment']>max_port_increment:
                            raise ValueError('recovered arithmetic phase exceeds exact port budget')
                        result.update(status='verified_semantic_group_scalar_lift' if outputs==1 else 'verified_semantic_group_relation_lift',cell=record,compiled=built,integer_cell=cell);break
            elif model.Status==gp.GRB.INFEASIBLE:result['status']='numeric_grouped_model_infeasible_NOT_global_encoding_bound'
    save();return result


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);source_group=p.add_mutually_exclusive_group(required=True)
    source_group.add_argument('--seed',type=Path);source_group.add_argument('--source',type=Path)
    p.add_argument('--output',type=Path,required=True);p.add_argument('--seconds',type=float,default=45)
    p.add_argument('--outputs',type=int,choices=(1,2,3,4),default=1);p.add_argument('--parent',type=int)
    p.add_argument('--max-port-increment',type=int);p.add_argument('--normalized',action='store_true')
    p.add_argument('--retain-all-parent-zeros',action='store_true');a=p.parse_args()
    if a.seed:
        seed=json.loads(a.seed.read_text());source=compile_record(seed['cell'],exact_local_minimum=True)['shared_leaf']
    else:
        source=read_parent_source(a.source,a.parent)
    result=solve(source,seconds=a.seconds,normalized=a.normalized,outputs=a.outputs,max_port_increment=a.max_port_increment,
        retain_all_parent_zeros=a.retain_all_parent_zeros,
        checkpoint=lambda d:atomic_json(a.output,d))
    print({k:result.get(k) for k in ('status','numeric_status','solutions','parent_care_rows','child_semantic_groups','seconds')})
