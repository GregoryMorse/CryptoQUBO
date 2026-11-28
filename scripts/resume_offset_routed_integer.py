"""Compare bounded integer backends on the SAME persisted offset model.

Solver coefficient variables (including their internal bit encodings) are
not auxiliary bits of the emitted QUBO. Positive certificates require an
independent whole active cube audit and full counted-interface composition.
Numerical LP points, restricted solver negatives and timeouts are not leaves.
"""
from pathlib import Path
import argparse
import json
import sys
import time
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:sys.path.insert(0,str(ROOT))
from scripts.search_offset_routed_inverse_leaf import offset_geometry,wrap_offset
from scripts.search_routed_copy_inverse_leaf import rows,HalfCubeOracle
from scripts.polish_streaming_fixed_leaf import score,atomic_json
from sat_qubo.shared_inverse_leaf import verify_shared_leaf


def bounded_integer_point(F,bounds,zeroF,hint,backend,seconds,*,coefficient_cap=2,maximum_coefficients=352,fixed_coefficients=(),tight_row_indices=()):
    # Validate BEFORE narrowing: otherwise .5 or256 would silently become a
    # binary byte and change the integer feasibility problem.
    F=np.asarray(F);bounds=np.asarray(bounds);zeroF=np.asarray(zeroF)
    hint=np.asarray(hint,dtype=float)
    if F.ndim!=2 or zeroF.ndim!=2 or bounds.ndim!=1 or hint.ndim!=1:
        raise ValueError('two-dimensional exact feature matrices required')
    n=F.shape[1]
    if (backend not in ('gurobi-nearest','gurobi-sparse','gurobi-feasible','z3-lia','z3-bv') or not 0<seconds<=60 or
        maximum_coefficients not in (352,466,497,529) or coefficient_cap not in (2,4) or
        (not backend.startswith('gurobi-') and coefficient_cap!=2) or
        not 1<=n<=maximum_coefficients or len(F)>20000 or len(zeroF)>1024 or
        F.ndim!=2 or zeroF.ndim!=2 or zeroF.shape[1]!=n or len(bounds)!=len(F) or
        len(hint)!=n or not np.all(np.isfinite(hint)) or
        np.any((F!=0)&(F!=1)) or np.any((zeroF!=0)&(zeroF!=1)) or
        np.any((bounds!=0)&(bounds!=1))):
        raise ValueError('finite binary feature matrix, exact labels and safe backend budget required')
    F=F.astype(np.int8);bounds=bounds.astype(np.int8);zeroF=zeroF.astype(np.int8)
    if (any(type(i) is not int or type(v) is not int or not 0<=i<n or abs(v)>coefficient_cap for i,v in fixed_coefficients) or
        len({i for i,v in fixed_coefficients})!=len(fixed_coefficients) or
        any(type(i) is not int or not 0<=i<len(F) for i in tight_row_indices) or
        (not backend.startswith('gurobi-') and (fixed_coefficients or tight_row_indices))):
        raise ValueError('finite exact coefficient face and existing row indices required')
    if backend.startswith('gurobi-'):
        import gurobipy as gp
        with gp.Env(empty=True) as env:
            env.setParam('OutputFlag',0);env.setParam('ThreadLimit',1);env.start()
            with gp.Model('nearest_integer_on_LP_face',env=env) as m:
                m.Params.Threads=1;m.Params.SoftMemLimit=.75;m.Params.TimeLimit=seconds
                m.Params.MIPFocus=1;m.Params.IntFeasTol=1e-9;m.Params.FeasibilityTol=1e-9
                q=m.addMVar(n,lb=-coefficient_cap,ub=coefficient_cap,vtype=gp.GRB.INTEGER)
                for i,v in fixed_coefficients:q[i].LB=v;q[i].UB=v
                m.addMConstr(F.astype(float),q,gp.GRB.GREATER_EQUAL,bounds.astype(float))
                m.addMConstr(zeroF.astype(float),q,gp.GRB.EQUAL,np.zeros(len(zeroF)))
                if tight_row_indices:
                    indices=list(tight_row_indices)
                    m.addMConstr(F[indices].astype(float),q,gp.GRB.EQUAL,bounds[indices].astype(float))
                if backend=='gurobi-nearest':
                    distance=m.addMVar(n,lb=0);m.addConstr(distance>=q-hint);m.addConstr(distance>=hint-q)
                    m.setObjective(distance.sum(),gp.GRB.MINIMIZE)
                elif backend=='gurobi-feasible':
                    m.setObjective(0)
                    m.Params.NoRelHeurTime=min(2.,seconds/4)
                    m.Params.Heuristics=.3
                else:
                    used=m.addMVar(n,vtype=gp.GRB.BINARY);absolute=m.addMVar(n,lb=0,ub=coefficient_cap)
                    m.addConstr(q<=coefficient_cap*used);m.addConstr(q>=-coefficient_cap*used)
                    m.addConstr(absolute>=q);m.addConstr(absolute>=-q)
                    m.setObjective((coefficient_cap*n+1)*used.sum()+absolute.sum(),gp.GRB.MINIMIZE)
                    used.Start=np.asarray([bool(v) for v in hint],dtype=float);absolute.Start=np.abs(hint)
                q.Start=np.clip(np.rint(hint),-coefficient_cap,coefficient_cap)
                m.optimize();point=tuple(map(int,np.rint(q.X))) if m.SolCount else None
                return point,dict(backend=backend,numeric_status=int(m.Status),solutions=int(m.SolCount),
                    nodes=float(m.NodeCount),runtime=float(m.Runtime),exact_UNSAT_proved=False)
    import z3
    s=z3.SolverFor('QF_LIA' if backend=='z3-lia' else 'QF_BV')
    s.set(timeout=max(1,int(seconds*1000)))
    descriptions=s.param_descrs()
    if 'max_memory' in {str(descriptions.get_name(i)) for i in range(descriptions.size())}:
        s.set(max_memory=768)
    if backend=='z3-lia':
        variables=[z3.Int(f'q{i}') for i in range(n)]
        for v in variables:s.add(v>=-2,v<=2)
        def expression(row):return z3.Sum([variables[i] for i in np.flatnonzero(row)])
        for row,b in zip(F,bounds):s.add(expression(row)>=int(b))
        for row in zeroF:s.add(expression(row)==0)
        decode=lambda model:tuple(model.eval(v,model_completion=True).as_long() for v in variables)
    else:
        # Sum(q+2) <=4*n <2**width: unsigned sums cannot wrap. Encode q0
        # as the all-zero code, so SAT phases do not start at dense q=-2.
        width=(4*n).bit_length();values=(0,1,-1,2,-2)
        variables=[z3.BitVec(f'coefficient{i}',3) for i in range(n)]
        for v in variables:s.add(z3.ULE(v,4))
        shifted=[z3.If(v==0,z3.BitVecVal(2,width),z3.If(v==1,z3.BitVecVal(3,width),
            z3.If(v==2,z3.BitVecVal(1,width),z3.If(v==3,z3.BitVecVal(4,width),z3.BitVecVal(0,width)))))
            for v in variables]
        def expression(row):return sum((shifted[i] for i in np.flatnonzero(row)),z3.BitVecVal(0,width))
        for row,b in zip(F,bounds):s.add(z3.UGE(expression(row),z3.BitVecVal(2*int(row.sum())+int(b),width)))
        for row in zeroF:s.add(expression(row)==z3.BitVecVal(2*int(row.sum()),width))
        decode=lambda model:tuple(values[model.eval(v,model_completion=True).as_long()] for v in variables)
    started=time.monotonic();status=s.check();point=decode(s.model()) if status==z3.sat else None
    return point,dict(backend=backend,status=str(status),reason_unknown=s.reason_unknown() if status==z3.unknown else None,
        seconds=time.monotonic()-started,exact_UNSAT_proved=False,finite_fixed_chart_only=True)


def run(checkpoint,output,backend,seconds=120,warm_certificate=None):
    if not 1<=seconds<=150:raise ValueError('finite continuation deadline required')
    data=json.loads(checkpoint.read_text())
    if data.get('format')!='cryptoqubo.offset-routed-relaxation.v1' or data.get('integer_certificate'):
        raise ValueError('explicitly unverified numeric continuation required')
    source=data['seed_source'];source['verification']=verify_shared_leaf(source)
    case=offset_geometry(data['modulus'],source,data.get('extra_coordinates','none'))
    if tuple(case['seed'])!=tuple(data['seed_core_coefficients']) or case['width']!=data['core_variables']:
        raise AssertionError('continuation source geometry changed')
    master=set(map(int,data['master_words']))|set(case['selected'])
    if len(master)>20000 or any(w<0 or w>=1<<case['width'] for w in master):raise ValueError('finite cut-word guard')
    hint=data['numeric_coefficients'];oracle=HalfCubeOracle(case);_,zeroF,_=rows(case,case['selected'])
    started=time.monotonic();deadline=started+seconds;bad,audit=oracle.scan(case['seed'],exact=True)
    if bad:raise AssertionError('independent exact feasibility seed failed')
    bestq=case['seed'];best=wrap_offset(case,bestq,audit);baseline=score(best['coefficients'])
    if warm_certificate is not None:
        warm=json.loads(warm_certificate.read_text());point=warm['best_core_coefficients']
        if (warm.get('format')!='cryptoqubo.offset-routed-inverse-leaf.v1' or
            warm['modulus']!=case['modulus'] or tuple(warm['seed_core_coefficients'])!=tuple(case['seed']) or
            any(int(v)!=v for v in point) or max(map(abs,point))>2):
            raise ValueError('same-geometry exact bounded warm certificate required')
        bad,full=oracle.scan(point,exact=True)
        if bad:raise AssertionError('warm certificate failed fresh whole-cube audit')
        bestq=tuple(map(int,point));best=wrap_offset(case,bestq,full);baseline=score(best['coefficients']);hint=bestq
    stages=[];reason='deadline';iteration=0
    while time.monotonic()<deadline:
        _,F,bounds=rows(case,sorted(master))
        point,stage=bounded_integer_point(F,bounds,zeroF,hint,backend,min(45.,max(.01,deadline-time.monotonic())))
        iteration+=1;stage.update(iteration=iteration,master_rows=len(master));stages.append(stage)
        if point is None:reason='fixed_chart_backend_unresolved_or_negative_not_global_UNSAT';break
        q=np.asarray(point,dtype=np.int64)
        if np.any(F.astype(np.int64)@q<bounds) or np.any(zeroF.astype(np.int64)@q):
            raise AssertionError('backend point failed exact integer master replay')
        bad,audit=oracle.scan(point,exact=True,deadline=deadline)
        if bad is None:reason='oracle_deadline';break
        if not bad:
            candidate=wrap_offset(case,point,audit)
            if score(candidate['coefficients'])<score(best['coefficients']):bestq,best=point,candidate
            reason='verified_Q2';break
        novel=set(bad)-master
        if not novel:raise AssertionError('exact master/oracle discrepancy')
        master.update(novel)
        # Sparse refinement has an objective independent of this hint. Keep
        # its certified feasible incumbent as the MIP start after new cuts,
        # rather than replacing it with a just-refuted provisional point.
        hint=bestq if backend=='gurobi-sparse' else point
    report=dict(format='cryptoqubo.offset-routed-inverse-leaf.v1',modulus=case['modulus'],
        status='verified_Q2' if score(best['coefficients'])[0]<=2 else 'no_new_Q2_certificate',
        stop_reason=reason,seed_source=source,seed_core_coefficients=case['seed'],best_core_coefficients=bestq,
        extra_coordinates=data.get('extra_coordinates','none'),
        core_variables=case['width'],actual_disjoint_variables=best['existing_variables'],baseline_score=baseline,
        best_score=score(best['coefficients']),best_certificate=best,stages=stages,backend=backend,
        checkpoint_source=str(checkpoint),master_rows=len(master),seconds=time.monotonic()-started,
        warm_certificate_source=str(warm_certificate) if warm_certificate is not None else None,
        public_catalog_mutated=False,exact_UNSAT_proved=False,uniform_linear_recurrence_proved=False)
    atomic_json(output,report);print(dict(backend=backend,status=report['status'],reason=reason,best=report['best_score']),flush=True)
    return report


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--checkpoint',type=Path,required=True)
    p.add_argument('--output',type=Path,required=True);p.add_argument('--seconds',type=float,default=120)
    p.add_argument('--backend',choices=('gurobi-nearest','gurobi-sparse','z3-lia','z3-bv'),required=True)
    p.add_argument('--warm-certificate',type=Path)
    a=p.parse_args();run(a.checkpoint,a.output,a.backend,a.seconds,a.warm_certificate)
