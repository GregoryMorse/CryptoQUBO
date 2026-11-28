"""Direct, coefficient-unbounded feasibility on arithmetic-complete child charts.

These literal identifications do NOT preserve every old zero, or even one old
zero for every pair. They preserve arithmetic coverage; a NEW separator must
be synthesized. All256 child words are constrained, then integer certificates
are audited. Numerical rejection concerns only these fixed decoder charts.
"""
from pathlib import Path
import argparse
import sys
import time
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT)not in sys.path:sys.path.insert(0,str(ROOT))
from scripts.polish_small_shared_ternary import seed
from scripts.polish_streaming_fixed_leaf import features,common_denominator_candidates,atomic_json
from compiler.existential_literal_restriction import restrict_literal
from sat_qubo.shared_inverse_leaf import verify_shared_leaf,metrics,inverse_leaf_fingerprint


def run(first,second,phase,output,seconds=12):
    import gurobipy as gp
    if output.exists()or not 1<=seconds<=30:raise ValueError('fresh bounded decoder feasibility required')
    started=time.monotonic();parent=seed('retired9')
    child=restrict_literal(parent,dict(first=first,second=second,phase=phase))
    if child['variables']!=8 or child['auxiliary_bits']:raise ValueError('eight decoder-visible coordinates required')
    bits,F=features(range(256),8);m=81
    X=(child['left_offset']+bits.astype(np.int64)@np.asarray(child['left_weights']))%m
    Y=(child['right_offset']+bits.astype(np.int64)@np.asarray(child['right_weights']))%m
    valid=X*Y%m==1;validrows=np.flatnonzero(valid)
    groups=[np.flatnonzero(valid&(X==a))for a in range(m)if a%3]
    if any(not len(rows)for rows in groups):raise ValueError('arithmetic coverage rejected before coefficient solving')
    oldE=F.astype(np.int64)@np.asarray(child['coefficients']);trace=[];best=None
    report=dict(format='cryptoqubo.direct-eight-coordinate-unit81-feasibility.v1',
        parent=parent,parent_fingerprint=inverse_leaf_fingerprint(parent),decoder_proposal=child,
        variables=8,modulus=81,complete_arithmetic_unit_groups=len(groups),valid_raw_words=len(validrows),
        coefficient_cap=None,stages=trace,global_infeasibility_proved=False,
        scope='one fixed arithmetic-complete literal child chart; no old zero-care restriction',
        uniform_linear_compiler_proved=False,production_catalog_mutated=False)
    def accept(point,selected):
        nonlocal best
        for q in common_denominator_candidates(point,F[selected],maximum=100000,denominator_limit=512):
            leaf=dict(child,coefficients=list(map(int,q)))
            try:verification=verify_shared_leaf(leaf)
            except ValueError:continue
            if 'aliases'in leaf:leaf['decoder_source_aliases']=leaf.pop('aliases')
            leaf.update(verification=verification,metrics=metrics(leaf),source_polynomial_restriction_claimed=False,
                coefficient_source_fingerprint=inverse_leaf_fingerprint(parent),
                construction_type='direct_ANY_unit_fiber_separator_on_eight_coordinate_literal_chart')
            best=leaf;return True
        return False
    with gp.Env(params={'OutputFlag':0,'ThreadLimit':1})as env:
        selections=[('all_valid',validrows),('minimum_old_energy',np.asarray([r[np.argmin(oldE[r])]for r in groups])),
                    ('first',np.asarray([r[0]for r in groups])),('last',np.asarray([r[-1]for r in groups]))]
        for name,selected in selections:
            remaining=seconds-(time.monotonic()-started)
            if remaining<.1 or best:break
            with gp.Model('eight_coordinate_'+name,env=env)as model:
                model.Params.Threads=1;model.Params.TimeLimit=min(1,remaining);model.Params.SoftMemLimit=1
                model.Params.FeasibilityTol=1e-9
                q=model.addMVar(F.shape[1],lb=-gp.GRB.INFINITY)
                model.addMConstr(F.astype(float),q,'>',(~valid).astype(float))
                model.addMConstr(F[selected].astype(float),q,'=',np.zeros(len(selected)))
                model.optimize();record=dict(name=name,status=int(model.Status),solutions=int(model.SolCount))
                if model.SolCount:record['integer_verified']=accept(q.X,selected)
                trace.append(record)
        remaining=seconds-(time.monotonic()-started)
        if best is None and remaining>.1:
            with gp.Model('eight_coordinate_exact_ANY_indicators',env=env)as model:
                model.Params.Threads=1;model.Params.TimeLimit=remaining;model.Params.SoftMemLimit=1
                model.Params.PreSOS1BigM=0;model.Params.FeasibilityTol=1e-9;model.Params.IntFeasTol=1e-9
                q=model.addMVar(F.shape[1],lb=-gp.GRB.INFINITY)
                model.addMConstr(F.astype(float),q,'>',(~valid).astype(float))
                z=model.addMVar(len(validrows),vtype=gp.GRB.BINARY);qlist=q.tolist();zlist=z.tolist()
                indices={int(w):i for i,w in enumerate(validrows)}
                for w in validrows:
                    model.addGenConstrIndicator(zlist[indices[int(w)]],True,
                        gp.LinExpr(F[w].astype(float).tolist(),qlist),'=',0)
                for rows in groups:model.addConstr(z[[indices[int(w)]for w in rows]].sum()>=1)
                model.optimize();record=dict(name='ANY',status=int(model.Status),solutions=int(model.SolCount))
                if model.SolCount:record['integer_verified']=accept(q.X,validrows[np.flatnonzero(z.X>.5)])
                trace.append(record)
    report.update(status='integer_full_cube_certificate_verified'if best else'fixed_chart_unresolved_or_numerically_rejected',
                  best_certificate=best,seconds=time.monotonic()-started)
    atomic_json(output,report)
    print((first,second,phase),report['status'],None if best is None else metrics(best),report['seconds'],flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--first',type=int,required=True);p.add_argument('--second',type=int,required=True)
    p.add_argument('--phase',type=int,choices=(0,1),required=True)
    p.add_argument('--output',type=Path,required=True);p.add_argument('--seconds',type=float,default=12)
    a=p.parse_args();run(a.first,a.second,a.phase,a.output,a.seconds)
