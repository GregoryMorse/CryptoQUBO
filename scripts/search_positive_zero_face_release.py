"""Find small COLLECTIVE zero-face releases, not more redundant single pairs.

N is a complete exact left dependency basis of the even quadratic evaluation
matrix C. A nonzero v>=0 with N*v=0 is an attainable nonnegative energy change
ON THE OLD ZERO CHART. Its support is a real candidate block to release. It
does not establish nonnegativity on the rest of the Boolean cube, alternate
semantic representatives, or a valid new QUBO. Those remain subsequent tests.
"""
from fractions import Fraction
from itertools import combinations
from math import gcd,lcm
from pathlib import Path
import argparse
import json
import sys
import time
import numpy as np

ROOT=Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:sys.path.insert(0,str(ROOT))
from scripts.diagnose_quadratic_zero_face import cut_rows,replay
from scripts.polish_streaming_fixed_leaf import atomic_json,features


def exact_positive_vector(values,relations):
    fractions=[Fraction(0) if abs(float(v))<1e-8 else Fraction(float(v)).limit_denominator(4096) for v in values]
    if any(v<0 or abs(float(v)-float(old))>1e-6 for v,old in zip(fractions,values)):return None
    denominator=lcm(*(v.denominator for v in fractions))
    if denominator>1<<48:return None
    integer=tuple(int(v*denominator) for v in fractions);divisor=gcd(*integer)
    if not divisor:return None
    integer=tuple(v//divisor for v in integer)
    if max(integer)>10**9:return None
    if any(sum(int(a)*b for a,b in zip(row,integer)) for row in relations):return None
    return integer


def quadratic_direction(selected,width,values):
    """Produce an exact native polynomial attaining a positive chart vector."""
    import sympy as sp
    pairs,_bits,C=cut_rows(selected,width)
    solution,parameters=sp.Matrix(C.tolist()).gauss_jordan_solve(sp.Matrix(values))
    solution=solution.subs({p:0 for p in parameters})
    denominator=lcm(*(int(v.q) for v in solution));weights=tuple(int(v*denominator) for v in solution)
    linear=[0]*width;couplings=[]
    for t,(i,j) in zip(weights[1:],combinations(range(width),2)):
        linear[i]+=t;linear[j]+=t;couplings.append(-2*t)
    q=tuple((*linear,*couplings,weights[0]));_,F=features(pairs,width)
    wanted=tuple(denominator*v for v in values)
    if any(sum(int(a)*b for a,b in zip(row,q))!=v for row,v in zip(F,wanted)):
        raise ValueError('native quadratic direction does not reproduce the exact chart values')
    return dict(coefficients=q,chart_energy_multiplier=denominator,
        nonzero_pair_indices=[i for i,v in enumerate(values) if v],
        globally_nonnegative_or_new_QUBO_NOT_claimed=True)


def run(source,output,*,seconds=45,anchors=4):
    import gurobipy as gp
    if not 1<=seconds<=90 or not 1<=anchors<=8:raise ValueError('finite small release search required')
    started=time.monotonic();deadline=started+seconds;proof=json.loads(source.read_text());face=proof['zero_face']
    selected=face['selected_zero_words'];width=face['width'];replay(selected,face)
    pairs,_bits,C=cut_rows(selected,width);N=np.asarray(face['integer_row_relations'],dtype=np.int64).reshape((-1,len(C)))
    support=np.count_nonzero(C,axis=0);feature=int(np.argmin(np.where(support,support,len(C)+1)))
    seed=C[:,feature];best=tuple(map(int,seed));best_support=int(np.count_nonzero(seed));records=[]
    indices=list(map(int,np.flatnonzero(seed)))[:anchors]
    report=dict(format='cryptoqubo.positive-collective-zero-face-release.v1',source=source.as_posix(),
        initial_support=best_support,status='searching',records=records,anchor_indices=indices,
        NOT_a_catalog_formula_or_global_minimum=True)
    def save():
        report.update(best_positive_chart_vector=best,best_support=best_support,seconds=time.monotonic()-started)
        atomic_json(output,report)
    save()
    with gp.Env(empty=True) as env:
        env.setParam('OutputFlag',0);env.setParam('ThreadLimit',1);env.start()
        for anchor in indices:
            if time.monotonic()+1>=deadline:break
            with gp.Model('positive_collective_zero_release',env=env) as model:
                model.Params.OutputFlag=0;model.Params.Threads=1;model.Params.SoftMemLimit=.8
                model.Params.FeasibilityTol=1e-9;model.Params.IntFeasTol=1e-9;model.Params.MIPFocus=1
                v=model.addMVar(len(C),lb=0,ub=1);z=model.addMVar(len(C),vtype=gp.GRB.BINARY)
                model.addConstr(N.astype(float)@v==0);model.addConstr(v<=z);model.addConstr(v[anchor]==1)
                model.addConstr(z.sum()<=best_support);model.setObjective(z.sum());v.Start=seed;z.Start=seed
                model.Params.TimeLimit=min(10,deadline-time.monotonic());model.optimize()
                row=dict(anchor=anchor,numeric_status=int(model.Status),solutions=int(model.SolCount));records.append(row)
                if model.SolCount:
                    exact=exact_positive_vector(v.X,N)
                    if exact is not None:
                        count=sum(bool(x) for x in exact);row.update(exact_positive_support=count)
                        if count<best_support:best=exact;best_support=count
                save()
    direction=quadratic_direction(selected,width,best)
    decoder=proof['core_decoder'];m=decoder['modulus'];H=m//8
    released=[pairs[i] for i in direction['nonzero_pair_indices']]
    labels=[(decoder['right_offset']+sum(w*(word>>i&1) for i,w in enumerate(decoder['right_weights'])))%H for word in released]
    report.update(status='exact_positive_collective_release_direction',native_quadratic_direction=direction,
        released_antipodal_pair_words=released,released_prefix_labels=labels,
        original_source_zeros=len(selected),old_zero_words_nonredundant_at_equality_level=2*best_support,
        alternate_representative_and_full_cube_checks_STILL_REQUIRED=True)
    save();print(dict(initial=report['initial_support'],best=best_support,
        released_prefix_labels=labels,NOT_a_new_QUBO=True),flush=True);return report


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--source',type=Path,required=True)
    p.add_argument('--output',type=Path,required=True);p.add_argument('--seconds',type=float,default=45)
    p.add_argument('--anchors',type=int,default=4);a=p.parse_args();run(a.source,a.output,seconds=a.seconds,anchors=a.anchors)
