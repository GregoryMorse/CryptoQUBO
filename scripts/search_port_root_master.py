"""Complete finite one-coordinate Boolean-root master with actual port costs.

No arbitrary support or coefficient alphabet: an exact invertible spin-row
minor bounds EVERY integer coefficient of a Boolean affine form on this
antipodal, full-rank fixed zero chart. One-hot coefficient choices encode
modular decoder cancellations and prohibit hidden native states. LP first;
integer feasibility second. This is not all zero transversals or all charts.
"""
from pathlib import Path
import argparse,hashlib,json,math,sys,time
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:sys.path.insert(0,str(ROOT))
from scripts.diagnose_quadratic_zero_face import modular_pivots
from scripts.polish_streaming_fixed_leaf import atomic_json
from scripts.rechart_collective_release_states import rechart_cases


def load_case(proof):
    data=json.loads(proof.read_text())
    if 'case' in data:
        case=dict(data['case']);q=tuple(data['core_coefficients'])
    else:
        leaf=data['shared_leaf'];n=leaf['variables']-3
        case=dict(modulus=leaf['modulus'],width=n,left_offset=leaf['left_offset'],right_offset=leaf['right_offset'],
            left_weights=leaf['left_weights'][:n],right_weights=leaf['right_weights'][:n],selected=data['core_audit']['all_zero_words'])
        q=tuple(data['core_coefficients'])
    if case['width']!=25 or case['modulus']!=8192 or len(q)!=326:raise ValueError('finite explicit8192/25-state source required')
    return case,q


def exact_root_bounds(case):
    from sympy import Matrix,ilcm
    n=case['width'];words=tuple(case['selected']);mask=(1<<n)-1
    if any(mask^w not in set(words) for w in words):raise ValueError('complete antipodal teacher required')
    spin=np.asarray([[2*(w>>i&1)-1 for i in range(n)] for w in words],dtype=np.int64)
    chosen=modular_pivots(spin.T)
    if len(chosen)!=n:raise ValueError('full spin rank required; affine identities need a different lane')
    basis=Matrix(spin[list(chosen)].tolist());inverse=basis.inv();denominator=int(ilcm(*(v.q for v in inverse)))
    numerator=np.asarray([[int(v*denominator) for v in inverse.row(i)] for i in range(n)],dtype=np.int64)
    if (np.max(np.abs(numerator),initial=0)>10**6 or
            not np.array_equal(numerator@np.asarray(basis.tolist(),dtype=np.int64),denominator*np.eye(n,dtype=np.int64))):
        raise ValueError('exact inverse minor replay failed')
    bounds=tuple(int(sum(abs(v) for v in row))//denominator for row in numerator)
    if max(bounds)>64:raise ValueError('finite coefficient-domain guard reached; NOT infeasibility')
    proof=dict(independent_word_indices=chosen,independent_words=tuple(words[i] for i in chosen),
        inverse_integer_numerator=numerator.tolist(),inverse_denominator=denominator,integer_absolute_bounds=bounds,
        all_integer_affine_Boolean_roots_on_this_antipodal_teacher_are_bounded=True,
        centering_identity='2*offset+sum(coefficients)=1 for every nonconstant root',
        nonconstant_guaranteed_by_unit_pivot_and_full_spin_rank=True)
    return spin,bounds,proof


def master_matrix(case,spin,bounds,pivot,maximum_counted,*,minimum_retired=0):
    n=case['width'];m=case['modulus'];L=case['left_weights'];R=case['right_weights'];choices=[];cost=[]
    for i,bound in enumerate(bounds):
        values=(1,) if i==pivot else range(-bound,bound+1)
        for value in values:
            l=L[i] if i==pivot else (L[i]-L[pivot]*value)%m
            r=R[i] if i==pivot else (R[i]-R[pivot]*value)%m
            if not l and not r and not minimum_retired:continue
            choices.append((i,value));cost.append(int(bool(l))+int(bool(r)))
    if any(not any(i==j for i,_ in choices) for j in range(n)):raise ValueError('no coefficient choice for a native coordinate')
    count=len(choices);decode=np.zeros((n,count+1),dtype=np.int64)
    for j,(i,v) in enumerate(choices):decode[i,j]=v
    rows=[];rhs=[]
    def add(row,b):rows.append(list(map(int,row)));rhs.append(int(b))
    signed=spin@decode
    for row in signed:add(row,1)
    # Antipodal words already include both signs: |S*a|<=1.
    for i in range(n):
        row=[int(axis==i) for axis,_ in choices]+[0];add(row,1);add([-v for v in row],-1)
    centered=decode.sum(axis=0);centered[-1]=2;add(centered,1);add(-centered,-1)
    add([*cost,0],maximum_counted-8)
    if minimum_retired:add([-int(v==0) for v in cost]+[0],-minimum_retired)
    C=(1+sum(bounds)+1)//2
    lower=[0]*count+[-C];upper=[1]*count+[C]
    return np.asarray(rows,dtype=np.int64),np.asarray(rhs,dtype=np.int64),lower,upper,choices,decode,cost


def replay_box_farkas(A,b,lower,upper,proof):
    weights=proof['inequality_multipliers'];columns=[0]*len(lower);rhs=0
    for index,value in weights:
        if type(index) is not int or not 0<=index<len(b) or type(value) is not int or value<0:raise ValueError('nonnegative exact inequality multipliers required')
        rhs+=value*int(b[index])
        for j,a in enumerate(A[index]):columns[j]+=value*int(a)
    minimum=sum(v*(lo if v>=0 else hi) for v,lo,hi in zip(columns,lower,upper))
    if minimum<=rhs:raise ValueError('exact bounded-box Farkas inequality does not contradict the master')
    return dict(integer_weighted_lower_bound=minimum,integer_weighted_rhs=rhs,positive_gap=minimum-rhs,
        all_rows_and_finite_variable_bounds_replayed=True)


def recover_box_farkas(A,b,lower,upper,ray):
    for sign in (1,-1):
        direction=np.maximum(sign*np.asarray(ray,dtype=float),0);largest=float(np.max(direction,initial=0))
        if not largest:continue
        for power in range(4,25,2):
            weights=np.rint(direction/largest*(1<<power)).astype(np.int64)
            proof=dict(inequality_multipliers=[(i,int(v)) for i,v in enumerate(weights) if v],
                method='integer inequality aggregation and exact finite-box bound')
            try:proof['independent_scalar_replay']=replay_box_farkas(A,b,lower,upper,proof);return proof
            except ValueError:pass
    return None


def solve_pivot(case,spin,bounds,pivot,*,maximum_counted=40,seconds=15,minimum_retired=0):
    import gurobipy as gp
    started=time.monotonic();A,b,lower,upper,choices,decode,cost=master_matrix(case,spin,bounds,pivot,maximum_counted,minimum_retired=minimum_retired)
    report=dict(pivot=pivot,status='LP_search',coefficient_choices=len(choices),master_rows=len(b),
        arbitrary_coefficient_or_support_bound_NOT_assumed=True,maximum_counted=maximum_counted,minimum_retired=minimum_retired)
    with gp.Env(empty=True) as env:
        env.setParam('OutputFlag',0);env.setParam('ThreadLimit',1);env.start()
        with gp.Model('Boolean_root_port_label_master',env=env) as model:
            model.Params.Threads=1;model.Params.SoftMemLimit=.8;model.Params.Method=1;model.Params.DualReductions=0
            model.Params.InfUnbdInfo=1;model.Params.FeasibilityTol=1e-9;model.Params.IntFeasTol=1e-9
            x=model.addMVar(len(lower),lb=lower,ub=upper);constraints=model.addConstr(A.astype(float)@x<=b.astype(float))
            model.setObjective(0);model.Params.TimeLimit=min(4,seconds);model.optimize()
            report.update(LP_status=int(model.Status),LP_seconds=float(model.Runtime))
            if model.Status==gp.GRB.INFEASIBLE:
                proof=recover_box_farkas(A,b,lower,upper,constraints.FarkasDual)
                report.update(status='exact_LP_root_master_infeasible' if proof else 'numeric_LP_infeasible_NOT_exact_proof',exact_proof=proof)
            elif model.SolCount:
                lp=x.X.copy();x.VType=gp.GRB.INTEGER;model.update();x.Start=np.rint(lp)
                model.Params.MIPFocus=1;model.Params.Heuristics=.5;model.Params.SolutionLimit=1
                model.Params.TimeLimit=max(.1,seconds-(time.monotonic()-started));model.optimize()
                report.update(integer_status=int(model.Status),integer_seconds=float(model.Runtime))
                if model.SolCount:
                    point=list(map(int,np.rint(x.X)))
                    if any(not lo<=v<=hi for v,lo,hi in zip(point,lower,upper)) or np.any(A@np.asarray(point)>b):raise ValueError('integer master replay failed')
                    row=tuple(map(int,decode@np.asarray(point)));offset=point[-1]
                    if row[pivot]!=1 or 2*offset+sum(row)!=1 or any(offset+sum(v*(w>>i&1) for i,v in enumerate(row)) not in (0,1) for w in case['selected']):raise ValueError('root is not an exact Boolean affine coordinate')
                    records,_=rechart_cases(case,((offset,row),),require_retirement=False)
                    matching=[r for r in records if (r['case']['width']<=case['width']-minimum_retired if minimum_retired else r['case']['width']==case['width']) and r['target_counted_variables']<=maximum_counted and any(d['pivots']==(pivot,) for d in r['derivations'])]
                    if not matching:raise ValueError('port master did not produce the promised geometry')
                    for record in matching:
                        record['derivations']=[d for d in record['derivations'] if d['pivots']==(pivot,)]
                        for d in record['derivations']:d['forms']=((offset,row),)
                    report.update(status=('verified_root_retirement_geometry_NOT_QUBO_feasible' if minimum_retired else 'verified_Boolean_root_geometry_NOT_full_QUBO_audit'),root_form=(offset,row),cases=matching)
                else:report['status']='integer_master_infeasible_NO_external_certificate' if model.Status==gp.GRB.INFEASIBLE else 'integer_master_unresolved'
            else:report['status']='LP_unresolved_NOT_infeasibility'
    report['seconds']=time.monotonic()-started;return report


def run(source_proof,output,*,pivots=(),maximum_counted=40,seconds=15,minimum_retired=0):
    started=time.monotonic();case,q=load_case(source_proof);spin,bounds,proof=exact_root_bounds(case)
    selected=tuple(pivots) if pivots else tuple(range(case['width']))
    report=dict(format='cryptoqubo.complete-single-root-port-master.v1',status='running',source_case=case,
        reference=source_proof.as_posix(),reference_sha256=hashlib.sha256(source_proof.read_bytes()).hexdigest(),
        source_core_coefficients=q,root_coefficient_bound_proof=proof,maximum_counted=maximum_counted,records=[],cases=[],
        minimum_retired=minimum_retired,source_face_sha256=json.loads(source_proof.read_text()).get('source_face_sha256'),
        complete_for_integer_one_coordinate_unit_pivots_of_THIS_teacher=True,
        not_all_transversals_or_multicoordinate_maps_or_widths=True,public_catalog_mutated=False,QUBO_coefficient_solver_used=False)
    def save():report['seconds']=time.monotonic()-started;atomic_json(output,report)
    save()
    for pivot in selected:
        if not 0<=pivot<case['width']:raise ValueError('source coordinate pivot required')
        result=solve_pivot(case,spin,bounds,pivot,maximum_counted=maximum_counted,seconds=seconds,minimum_retired=minimum_retired)
        report['records'].append(result);report['cases'].extend(result.get('cases',[]));save()
        print(dict(pivot=pivot,status=result['status'],seconds=result['seconds']),flush=True)
    report['status']='requested_pivot_masters_terminal';save();return report


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--source-proof',type=Path,required=True);p.add_argument('--output',type=Path,required=True)
    p.add_argument('--pivots',type=int,nargs='*',default=[]);p.add_argument('--maximum-counted',type=int,default=40);p.add_argument('--seconds',type=float,default=15)
    p.add_argument('--retire-native',action='store_true')
    a=p.parse_args();run(a.source_proof,a.output,pivots=a.pivots,maximum_counted=a.maximum_counted,seconds=a.seconds,minimum_retired=int(a.retire_native))
