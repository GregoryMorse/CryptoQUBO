"""MaxQ-first polish in an existing exact saturated native zero lattice.

Reuses the verified smooth-congruence kernel and unimodular LLL helpers.
All energy coefficients, INCLUDING the constant, are bounded by T. The
known fully verified seed proves feasibility before integer/cap selection.
Lattice/search coordinates are NOT physical QUBO auxiliaries.
"""
from pathlib import Path
import argparse,copy,json,math,sys,time
import numpy as np
import sympy as sp
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT)not in sys.path:sys.path.insert(0,str(ROOT))
from scripts.recover_dyadic_zero_lattice import full_smooth_kernel,reduce_basis
from scripts.probe_small_NAE_merge_charts import cube,integer_candidate,chart_for_new_separator
from scripts.audit_partial_alias_candidate import gray_audit
from scripts.polish_streaming_fixed_leaf import atomic_json
from sat_qubo.shared_inverse_leaf import verify_shared_leaf,shared_leaf_rank,metrics


def coordinate_bounds(basis,cap):
    B=sp.Matrix(np.asarray(basis,dtype=np.int64).tolist())
    if not B.rows or B.rows>B.cols or type(cap)is not int or cap<0:raise ValueError('nonempty integer row basis required')
    pivots=list(B.rref()[1])
    if len(pivots)!=B.rows:raise ValueError('independent lattice rows required')
    inverse=B[:,pivots].inv()
    bounds=[int(sp.ceiling(cap*sum(abs(inverse[j,i])for j in range(B.rows))))for i in range(B.rows)]
    if max(bounds,default=0)>10**9:raise ValueError('bounded exact inverse-coordinate envelope exceeded')
    return pivots,inverse,bounds


def run(parent,output,*,seconds=30,use_lll=True):
    import gurobipy as gp
    if output.exists()or not 1<=seconds<=60:raise ValueError('fresh bounded native lattice polish required')
    started=time.monotonic();audit=verify_shared_leaf(parent);scalar=gray_audit(parent)
    if scalar['all_zero_words']!=audit['all_zero_words']:raise AssertionError('seed oracles disagree')
    chart=chart_for_new_separator(parent);_,F,_,valid=cube(chart);F=F.astype(np.int64)
    seed=np.asarray(parent['coefficients'],dtype=np.int64);cap=metrics(parent)['maxQ'];Z=F[audit['all_zero_words']]
    result=dict(status='finite_native_zero_lattice_polish_prepared',modulus=parent['modulus'],variables=parent['variables'],
        source_parent=copy.deepcopy(parent),candidate=copy.deepcopy(parent),coefficient_cap_before_feasibility=False,
        full_native_cube_constraints_used=True,constant_in_maxQ_objective=True,
        lattice_coordinates_are_NOT_QUBO_auxiliaries=True,global_coefficient_minimality_proved=False)
    if not cap:result['status']='finite_already_zero_energy_leaf_retained';atomic_json(output,result);return result
    B,proof=full_smooth_kernel(Z)
    reduction=None
    if use_lll:B,reduction=reduce_basis(B)
    pivots,inverse,bounds=coordinate_bounds(B,cap)
    coordinates=(sp.Matrix([seed[pivots].tolist()])*inverse)
    if any(x.q!=1 for x in coordinates):raise AssertionError('full lattice lost integral source coordinates')
    alpha=np.asarray([int(x)for x in coordinates],dtype=np.int64)
    if not np.array_equal(alpha@B,seed)or np.any(Z@B.T):raise AssertionError('integer lattice replay failed')
    result.update(full_integer_kernel_proof=proof,unimodular_LLL_proof=reduction,
        full_integer_basis=B.tolist(),source_integer_coordinates=alpha.tolist(),exact_coordinate_bounds=bounds,
        basis_dimension=len(B),source_zero_words=audit['all_zero_words'])
    atomic_json(output,result)
    with gp.Env(params={'OutputFlag':0,'ThreadLimit':1})as env,gp.Model('conditioned_native_maxQ_first',env=env)as model:
        model.Params.Threads=1;model.Params.SoftMemLimit=.8;model.Params.MIPFocus=1
        model.Params.FeasibilityTol=1e-9;model.Params.IntFeasTol=1e-9
        a=model.addMVar(len(B),lb=-np.asarray(bounds),ub=np.asarray(bounds),vtype=gp.GRB.INTEGER)
        q=model.addMVar(F.shape[1],lb=-cap,ub=cap)
        T=model.addVar(lb=0,ub=cap,vtype=gp.GRB.INTEGER)
        model.addConstr(q==B.T.astype(float)@a);model.addMConstr(F.astype(float),q,'>',(~valid).astype(float))
        model.addConstr(q<=T);model.addConstr(q>=-T);model.setObjective(T)
        a.Start=alpha;q.Start=seed;T.Start=cap
        model.Params.TimeLimit=max(.05,seconds-(time.monotonic()-started));model.optimize()
        result.update(numeric_status=int(model.Status),numeric_maxQ_lower_bound=float(model.ObjBound),
            numeric_objective=float(model.ObjVal)if model.SolCount else None,numeric_runtime=float(model.Runtime))
        if model.SolCount:
            actual=np.rint(a.X).astype(np.int64)@B
            if np.max(np.abs(actual),initial=0)<=cap:
                try:point=integer_candidate(chart,tuple(map(int,actual)))
                except ValueError:point=None
                if point is not None and shared_leaf_rank(point)<shared_leaf_rank(result['candidate']):
                    if gray_audit(point)['all_zero_words']!=point['verification']['all_zero_words']:raise AssertionError('conditioned positive oracles disagree')
                    result['candidate']=point
    result.update(status='finite_conditioned_native_zero_lattice_polish_complete',seconds=time.monotonic()-started)
    atomic_json(output,result);print(parent['modulus'],cap,metrics(result['candidate'])['maxQ'],'basis',len(B),'lower',result['numeric_maxQ_lower_bound'],flush=True)
    return result


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--source',type=Path,required=True)
    p.add_argument('--output',type=Path,required=True);p.add_argument('--modulus',type=int,required=True);p.add_argument('--seconds',type=float,default=30)
    a=p.parse_args();points=[r['candidate']for r in json.loads(a.source.read_bytes())['records']if r.get('candidate')is not None and r['candidate']['modulus']==a.modulus]
    point=min(points,key=shared_leaf_rank);row=run(point,a.output,seconds=a.seconds)
    wrapper=dict(status=row['status'],records=[row],public_catalog_mutated=False,uniform_linear_recurrence_proved=False)
    atomic_json(a.output,wrapper)
