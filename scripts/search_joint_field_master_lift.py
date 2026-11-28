"""Field-geometry MILP master with exact full-quadratic Benders subproblems.

Do not let a Boolean-only master guess complete code charts blindly. Keep
the shared real output fields inside the master;each care row gets a free
input-only offset. This is the necessary field relaxation,not a full QUBO.
Fixed code survivors face the unbounded complete quadratic zero/gap LP.
Only exact integer Farkas cores cut the master. Every accepted formula is
integer-compiled with all offsets,ports,zero codes and unit pairs checked.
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
from scripts.synthesize_semantic_group_scalar_lift import read_parent_source
from scripts.probe_promoted_orbit_parent_band import audited_active_core
from scripts.probe_promoted_orbit_carry_cells import promoted_geometry
from scripts.search_relation_code_field_benders import oracle,replay_code_cut
from scripts.compile_conditional_promoted_carry import compile_record
from scripts.polish_streaming_fixed_leaf import atomic_json


def field_energy_design(X,outputs):
    """Code-block-major matrix for E_i(out)=A_i+R_i,out dot field."""
    A=np.column_stack((X,np.ones(len(X),dtype=np.int8)))
    blocks=[]
    for out in range(1<<outputs):
        bits=tuple(out>>j&1 for j in range(outputs))
        columns=[bits[j]*A for j in range(outputs)]
        columns.extend(np.full((len(X),1),bits[j]*bits[k],dtype=np.int8) for j,k in combinations(range(outputs),2))
        blocks.append(np.column_stack(columns))
    return np.vstack(blocks)


def run(source,output,*,seconds=60,outputs=2,max_iterations=100,minimum_field_margin=0.):
    import gurobipy as gp
    if outputs not in (2,3,4) or not 1<=seconds<=100 or not 1<=max_iterations<=1000:
        raise ValueError('finite field-master experiment required')
    if not (minimum_field_margin==0 or 1e-6<=minimum_field_margin<=1):
        raise ValueError('explicit normalized positive field margin must be0or[1e-6,1]')
    start=time.monotonic();base=audited_active_core(source);g=promoted_geometry(base)
    n=base['width'];inputs=n+1;words=tuple(g['words']);N=len(words);K=1<<outputs
    X=np.asarray([[w>>i&1 for i in range(inputs)] for w in words],dtype=np.int8)
    A=np.column_stack((np.ones(N,dtype=np.int8),X))
    carry=np.asarray([g['carry']>>i&1 for i in range(N)],dtype=np.int8)
    R=field_energy_design(X,outputs);dimension=R.shape[1];cuts=[];deadline=start+seconds
    report=dict(format='cryptoqubo.joint-field-master-quadratic-Benders.v1',source=source,
        modulus=g['modulus'],inputs=inputs,outputs=outputs,care_rows=N,
        field_parameters=dimension,status='running',cuts=cuts,iterations=0,
        quadratic_LPs=0,field_master_solves=0,all_parent_zero_codes_required=True,
        field_normalization_NOT_a_QUBO_coefficient_bound=True,
        normalized_zero_margin_NOT_infeasibility=True,public_catalog_mutated=False,
        minimum_field_margin=minimum_field_margin,
        positive_floor_is_bounded_field_search_NOT_general_infeasibility=bool(minimum_field_margin),
        uniform_linear_compiler_proved=False)
    def save():report['seconds']=time.monotonic()-start;atomic_json(output,report)
    with gp.Env(empty=True) as env:
        env.setParam('OutputFlag',0);env.setParam('ThreadLimit',1);env.start()
        with gp.Model('joint_real_field_and_code_master',env=env) as master:
            master.Params.Threads=1;master.Params.SoftMemLimit=1.;master.Params.MIPFocus=1
            master.Params.FeasibilityTol=1e-9;master.Params.IntFeasTol=1e-9
            fields=master.addMVar(dimension,lb=-1,ub=1)
            offsets=master.addMVar(N,lb=-dimension,ub=dimension)
            phase=master.addMVar(inputs+1,vtype=gp.GRB.BINARY)
            label=master.addMVar(N,vtype=gp.GRB.BINARY)
            wraps=master.addMVar(N,lb=0,ub=(inputs+2)//2,vtype=gp.GRB.INTEGER)
            master.addConstr(A.astype(float)@phase+carry==label+2*wraps)
            charged=[i+1 for i,v in enumerate(base['left_weights']) if not v]
            if charged:master.addConstr(phase[np.asarray(charged)].sum()<=4-outputs)
            # Lossless only for coefficient-UNBOUNDED feasibility: output
            # complements/permutations put slopes in ordered nonpositive form.
            slopes=[j*(inputs+1)+inputs-1 for j in range(outputs)]
            for j,p in enumerate(slopes):
                master.addConstr(fields[p]<=0)
                if j:master.addConstr(fields[slopes[j-1]]<=fields[p])
            margin=master.addMVar(1,lb=minimum_field_margin,ub=1);mixed=master.addMVar(N,lb=0,ub=1)
            master.addConstr(mixed<=label);master.addConstr(mixed<=margin[0])
            master.addConstr(mixed>=margin[0]-(1-label))
            select=master.addMVar((K,N),vtype=gp.GRB.BINARY)
            for code in range(K):
                block=R[code*N:(code+1)*N].astype(float)
                energy=offsets+block@fields;parity=code.bit_count()&1
                master.addConstr(energy>=0)
                master.addConstr(energy>=(margin[0]-mixed if parity else mixed))
                master.addConstr(select[code]<=(label if parity else 1-label))
                bound=dimension+block.sum(axis=1)
                master.addConstr(energy<=bound*(1-select[code]))
            master.addConstr(select.sum(axis=0)==1)
            if minimum_field_margin:
                master.setObjective(0);master.Params.SolutionLimit=1
            else:
                master.setObjective(margin[0],gp.GRB.MAXIMIZE);master.Params.BestObjStop=1e-5
            save()
            for iteration in range(max_iterations):
                remaining=deadline-time.monotonic()
                if remaining<.02:report['status']='deadline';break
                master.Params.TimeLimit=remaining;master.optimize();report['field_master_solves']+=1
                report['last_master_numeric_status']=int(master.Status)
                report['last_master_solutions']=int(master.SolCount)
                if not master.SolCount:report['status']='field_master_timeout_without_incumbent';break
                value=float(margin.X[0]);report['last_normalized_margin']=value
                if value<=1e-8:report['status']='zero_margin_only_NOT_infeasibility';break
                chosen=select.X;codes=np.argmax(chosen,axis=0).astype(np.int8)
                p=tuple(map(int,np.rint(phase.X)));truth=(A@np.asarray(p)+carry)%2
                if np.any(truth!=np.asarray([int(c).bit_count()&1 for c in codes])):
                    raise ValueError('joint field code-phase arithmetic failed exact replay')
                # Check numeric field residuals independently;not a leaf proof.
                f=fields.X;off=offsets.X
                for i,c in enumerate(codes):
                    for out in range(K):
                        e=float(off[i]+R[out*N+i]@f);wrong=(out.bit_count()&1)!=truth[i]
                        if e<(-1e-7) or (wrong and e<value-1e-7) or (out==c and abs(e)>1e-7):
                            raise ValueError('normalized field incumbent failed residual replay')
                report['iterations']=iteration+1;report['quadratic_LPs']+=1
                point=oracle(env,X,codes,'quadratic',min(4,max(.01,deadline-time.monotonic())),outputs)
                if point['status']=='integer_quadratic_care_graph':
                    cell=dict(source=source,input_axes=tuple(range(inputs)),outputs=outputs,affine_phase=p,
                        integer_cell=point['integer_cell'],parity_by_live_pattern=point['parity_by_live_pattern'])
                    built=compile_record(cell,exact_local_minimum=True)
                    if built['port_accounting']['increment']>6:raise ValueError('six-port budget violated')
                    report.update(status='verified_joint_field_master_lift',cell=cell,compiled=built);break
                if point['status']!='exact_obstruction':
                    report.update(status=point['status'],unresolved_point=point);break
                replay_code_cut(X,point)
                rows=point['rows'];cs=point['codes']
                master.addConstr(gp.quicksum(select[c,i] for i,c in zip(rows,cs))<=len(rows)-1)
                cuts.append(point);save()
            else:report['status']='iteration_limit'
    save();print({k:report[k] for k in ('status','field_master_solves','quadratic_LPs','seconds')},flush=True)
    return report


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--source',type=Path,required=True)
    p.add_argument('--parent',type=int);p.add_argument('--output',type=Path,required=True)
    p.add_argument('--outputs',type=int,choices=(2,3,4),default=2);p.add_argument('--seconds',type=float,default=60)
    p.add_argument('--minimum-field-margin',type=float,default=0.)
    a=p.parse_args();run(read_parent_source(a.source,a.parent),a.output,seconds=a.seconds,outputs=a.outputs,
        minimum_field_margin=a.minimum_field_margin)
