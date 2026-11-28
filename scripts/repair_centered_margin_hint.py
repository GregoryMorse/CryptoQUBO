"""Finite exact integer repair around a reconstructible zero-field near miss."""

import argparse,json,time
from pathlib import Path
import sys

import numpy as np

ROOT=Path(__file__).resolve().parents[1]
if str(ROOT)not in sys.path:sys.path.insert(0,str(ROOT))

from compiler.active_margin_lattice_rounding import candidates
from sat_qubo.modular_cache import DEFAULT_MODULAR_CACHE,load_modular_cache
from sat_qubo.shared_inverse_leaf import inverse_leaf_fingerprint
from scripts.polish_upper_prime_zerofield import centered_rows,centered_witnesses,legacy_seed
from scripts.admit_real_coordinate_gains import audit
from scripts.gray_half_cube_oracle import GrayHalfCubeOracle
from scripts.polish_streaming_fixed_leaf import (atomic_json,constant_bound_multiplier,features,physical_score,
    side_residues,thresholds)
from scripts.publish_signed_trit_circuit_gain import sha


def run(path,output,seconds):
    import gurobipy as gp
    from scripts.recover_dyadic_zero_lattice import full_smooth_kernel,reduce_basis
    if output.exists() or not 12<=seconds<=100:raise ValueError('finite untouched repair destination required')
    data=json.loads(path.read_bytes());m=data['modulus']
    epoch=sha(DEFAULT_MODULAR_CACHE)
    if data['status']!='bounded_centered_polish_complete' or data['legacy_catalog_sha256']!=epoch or m!=67:
        raise ValueError('matched complete p67 rounding result required')
    source=legacy_seed(m,load_modular_cache()[m,1,False]);n=source['variables'];full=(1<<n)-1
    if inverse_leaf_fingerprint(source)!=data['source_fingerprint']:raise ValueError('source formula changed')
    known=data['verified_real_relaxation_active_words'];lp=np.asarray(data['verified_real_relaxation_coefficients'])
    inc=np.asarray(source['coefficients'],dtype=np.int64);baseline=physical_score(source['coefficients']);cap=baseline[0]-1
    left=side_residues(source['left_weights'][:n//2],m);right=side_residues(source['right_weights'][n//2:],m)
    w=centered_witnesses(source);R=constant_bound_multiplier(w);_,Z=features(w,n)
    eq=np.vstack((Z,centered_rows(n)));B,proof=full_smooth_kernel(eq);B,red=reduce_basis(B)
    oracle=GrayHalfCubeOracle(dict(source,width=n))
    # Recompute the numerical target's full-cube margin, not a positivity proof.
    bad,real=oracle.scan(lp,early_violations=True)
    if bad or real['status']!='verified':raise ValueError('archived real target does not replay')
    _,F=features(known,n);F=F.astype(np.int64);rhs=thresholds(known,left,right,n//2,m,1).astype(np.int64)
    pool=[]
    for q in candidates(B,inc,lp,F,rhs):
        if physical_score(q)[0]>cap:continue
        v=np.asarray(q,dtype=np.int64);loss=np.maximum(rhs-F@v,0)
        if np.any(eq@v):raise ValueError('near hint lost exact equalities')
        pool.append((int(loss.sum()),int(loss.max(initial=0)),physical_score(q),q))
    if not pool:raise ValueError('no improving-width or lower-cap hint reconstructed')
    score,_,_,hint=min(pool);base=np.asarray(hint,dtype=np.int64)
    report=dict(status='running',modulus=m,before_score=baseline,legacy_catalog_sha256=epoch,
        source_fingerprint=inverse_leaf_fingerprint(source),lattice_proof=proof['congruence'],LLL_replay=red,
        near_hint=list(hint),near_hint_subset_deficit=score,runs=[],improved=False)
    atomic_json(output,report);deadline=time.monotonic()+seconds
    for radius in (1,2,4):
        if time.monotonic()+2>=deadline or report['improved']:break
        with gp.Env(params={'OutputFlag':0,'ThreadLimit':1})as env,gp.Model('centered_integer_margin_repair',env=env)as model:
            model.Params.Threads=1;model.Params.SoftMemLimit=.9;model.Params.MIPFocus=1
            model.Params.IntFeasTol=1e-8;model.Params.FeasibilityTol=1e-8;model.Params.SolutionLimit=1
            x=model.addMVar(len(B),vtype=gp.GRB.INTEGER,lb=-radius,ub=radius)
            move=B.T.astype(float)@x
            model.addConstr(move[:-1]<=cap-base[:-1]);model.addConstr(move[:-1]>=-cap-base[:-1])
            model.addConstr(move[-1]<=cap*R-base[-1]);model.addConstr(move[-1]>=-cap*R-base[-1])
            a=model.addMVar(len(B),lb=0);model.addConstr(a>=x);model.addConstr(a>=-x);model.setObjective(a.sum())
            active=set()
            def add(words):
                W=sorted({min(int(y),int(y)^full) for y in words}-active)
                if not W:return False
                _,A=features(W,n);r=thresholds(W,left,right,n//2,m,1)
                model.addMConstr((A@B.T).astype(float),x,'>',(r-A@base).astype(float))
                active.update(W);return True
            add(known);initial,_=oracle.scan(hint,exact=True)
            add(initial)
            stage_end=(deadline if radius==4 else min(deadline,time.monotonic()+seconds*(.3 if radius==1 else .33)))
            for _ in range(25):
                remaining=stage_end-time.monotonic()-1
                if remaining<.2:break
                model.Params.TimeLimit=remaining;model.optimize()
                row=dict(radius=radius,solver_status=int(model.Status),active_rows=len(active));report['runs'].append(row)
                if not model.SolCount:break
                q=tuple(map(int,base+np.rint(x.X).astype(np.int64)@B))
                if np.any(eq@np.asarray(q,dtype=np.int64)) or physical_score(q)[0]>cap:
                    raise ValueError('nonintegral solver repair proposal')
                bad,exact=oracle.scan(q,exact=True,deadline=stage_end,early_violations=True)
                row['audit']=exact['status']
                if bad is None:break
                if not bad:
                    child=dict(source,coefficients=q,construction_type='conditioned_zero_lattice_margin_repair')
                    child['verification'],child['independent_scalar_audit']=audit(child)
                    report.update(improved=True,after_score=physical_score(q),verified_candidate=child)
                    break
                if not add(bad):break
                atomic_json(output,report)
    if sha(DEFAULT_MODULAR_CACHE)!=epoch:raise ValueError('legacy epoch changed')
    report['status']='bounded_centered_repair_complete';atomic_json(output,report)
    print('CENTERED_MARGIN_REPAIR',m,report['near_hint_subset_deficit'],report['improved'],report.get('after_score'),
          len(report['runs']),flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--source',type=Path,required=True)
    p.add_argument('--output',type=Path,required=True);p.add_argument('--seconds',type=float,default=49)
    a=p.parse_args();run(a.source,a.output,a.seconds)
