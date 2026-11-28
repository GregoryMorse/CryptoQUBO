"""Direct small-coefficient MILP for the complete coupled counter family.

Use minor counts b in[0,2**bits-1],not QUBO coefficients or guessed height
bounds. Full-care equality C*b=low+2*u+4*v and carry parity are exact.
Only a solver-reported UNSAT is possible here; no independent MIP proof is
claimed. Every incumbent is checked with exact integers before export.
"""
from pathlib import Path
import argparse,hashlib,json,sys,time
import numpy as np

ROOT=Path(__file__).resolve().parents[1]
if str(ROOT)not in sys.path:sys.path.insert(0,str(ROOT))
from scripts.search_modular_count_counter import verify_counter
from scripts.polish_streaming_fixed_leaf import atomic_json


def run(source,output,*,seconds=45,bits=3,fixed_control=False):
    import gurobipy as gp
    started=time.monotonic()
    if not 1<=seconds<=100 or bits not in(2,3):raise ValueError('finite direct counter MILP required')
    if output.exists():raise ValueError('fresh immutable direct counter solve required')
    with np.load(source,allow_pickle=False)as f:a={k:f[k]for k in f.files if k!='metadata'};meta=json.loads(str(f['metadata']))
    B=a['Bfull'][:,a['active_columns']];M=a['inverse_numerator'];C=a['C_numerator'];A=a['A'];cap=(1<<bits)-1;d=len(M)
    if(int(a['denominator'])!=1 or not np.array_equal(M@B[a['count_minor']],np.eye(d,dtype=np.int64))or not np.array_equal(C,B@M)):
        raise ValueError('exact unimodular counter minor required')
    if bits-1>=meta['removed_mask'].bit_count():raise ValueError('counter output budget must save states')
    target=a['carry'].copy();kept=meta['retained_teacher_indices']
    if kept:target^=np.bitwise_xor.reduce(a['old'][:,kept],axis=1)
    result=dict(format='cryptoqubo.direct-coupled-count-Gurobi.v1',status='direct_counter_unresolved_NOT_infeasibility',
        source_problem_sha256=hashlib.sha256(source.read_bytes()).hexdigest(),source_metadata=meta,
        counter_bits=bits,fixed_control=fixed_control,no_coefficient_cap_or_guessed_height=True,
        complete_actual_care_in_model=True,all_parent_affine_phases_allowed=True,
        public_modular_catalog_mutated=False,uniform_linear_compiler_proved=False)
    with gp.Env(empty=True)as env:
        env.setParam('OutputFlag',0);env.setParam('ThreadLimit',1);env.start()
        with gp.Model('complete_coupled_count',env=env)as model:
            model.Params.OutputFlag=0;model.Params.Threads=1;model.Params.SoftMemLimit=1
            model.Params.FeasibilityTol=1e-9;model.Params.IntFeasTol=1e-9
            model.Params.MIPFocus=1;model.Params.Heuristics=.5;model.Params.Seed=1074
            b=model.addMVar(d,lb=0,ub=cap,vtype=gp.GRB.INTEGER,name='minor_counts')
            state=model.addMVar((len(A),bits),vtype=gp.GRB.BINARY,name='full_count_bits')
            phi=model.addMVar(A.shape[1],vtype=gp.GRB.BINARY,name='physical_affine_phase')
            wraps=model.addMVar(len(A),lb=-1,ub=(A.sum(axis=1)+bits-1)//2+1,vtype=gp.GRB.INTEGER,name='parity_wraps')
            model.addConstr(C.astype(float)@b==state@np.asarray([1<<j for j in range(bits)],dtype=float))
            model.addConstr(state[:,1:].sum(axis=1)+A.astype(float)@phi-2*wraps==target)
            # The single S->cap-S symmetry preserves the output XOR up to a
            # free constant phase. Do NOT also impose a c0 parity convention.
            model.addConstr(b[0]<=cap//2)
            if fixed_control:
                if not meta['control']or bits!=3 or A.shape[1]!=4:raise ValueError('fixed full-range control only')
                form=np.zeros(a['Bfull'].shape[1],dtype=np.int64);form[:4]=[0,4,2,1]
                model.addConstr(b==(a['Bfull']@form)[a['count_minor']]);model.addConstr(phi==0)
            model.setObjective(0);model.update()
            with model.relax()as relaxation:
                relaxation.Params.OutputFlag=0;relaxation.Params.Threads=1
                relaxation.Params.TimeLimit=min(2,max(.01,seconds-(time.monotonic()-started)));relaxation.optimize()
                result.update(LP_solver_status=int(relaxation.Status),LP_seconds=float(relaxation.Runtime))
            result.update(model_variables=model.NumVars,model_constraints=model.NumConstrs,model_nonzeros=model.NumNZs,model_build_seconds=time.monotonic()-started)
            model.Params.TimeLimit=max(.01,seconds-(time.monotonic()-started));model.Params.SolutionLimit=1;model.optimize()
            result.update(solver_status=int(model.Status),solver_seconds=float(model.Runtime),solutions=int(model.SolCount),solver_nodes=float(model.NodeCount))
            if model.SolCount:
                values=np.rint(b.X).astype(np.int64)
                if np.any((values<0)|(values>cap)):raise ValueError('minor count incumbent out of range')
                gain=verify_counter(a,meta,M@values,bits)
                if fixed_control and gain['actual_count_values']!=list(range(8)):raise ValueError('fixed counter did not exercise all values')
                result.update(status='exact_direct_coupled_counter_REQUIRES_native_composition',**gain)
            elif model.Status==gp.GRB.INFEASIBLE:result['status']='solver_reported_coupled_counter_UNSAT_NOT_independent_proof'
    result['seconds']=time.monotonic()-started;atomic_json(output,result)
    if fixed_control and result['status']!='exact_direct_coupled_counter_REQUIRES_native_composition':raise ValueError('direct full-range counter control failed')
    print({k:result.get(k)for k in('status','outputs','solver_status','seconds','model_variables')},flush=True);return result


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for name in('source','output'):p.add_argument('--'+name,type=Path,required=True)
    p.add_argument('--seconds',type=float,default=45);p.add_argument('--bits',type=int,default=3);p.add_argument('--fixed-control',action='store_true')
    a=p.parse_args();run(a.source,a.output,seconds=a.seconds,bits=a.bits,fixed_control=a.fixed_control)
