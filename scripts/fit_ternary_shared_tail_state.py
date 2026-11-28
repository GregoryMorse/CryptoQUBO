"""Test whether two modulo-3 products can share one Boolean state."""

import argparse
from itertools import combinations, product
from pathlib import Path
import sys

import numpy as np

ROOT=Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0,str(ROOT))

from scripts.polish_streaming_fixed_leaf import atomic_json,features


def care_rows():
    for bits in product((0,1),repeat=7):
        a,*raw=bits
        args=[(b,c) for b,c in zip(raw[::2],raw[1::2])]
        if any(len({a,b,c})==1 for b,c in args):
            continue
        T=[c-b for b,c in args]
        z=[int((T[0]+t)%3!=0)^int(not a) for t in T[1:]]
        for i,y in enumerate(z,1):
            # s*t0*ti = s*t0^2 + s*ti^2 - s*(t0+ti)^2 (mod 3).
            assert (sum(args[0])+sum(args[i])-y-(2*a-1)*T[0]*T[i])%3==0
        yield sum(b<<i for i,b in enumerate(bits)),z[0]+2*z[1]


def run(cap,seconds):
    import gurobipy as gp
    n=10
    B,F=features(range(1<<n),n)
    F=F.astype(np.int64)
    good={a:(a+(z<<7),a+(z<<7)+(1<<9)) for a,z in care_rows()}
    covered=set(w for ws in good.values() for w in ws)
    allcare=[a+(s<<7) for a in good for s in range(8)]
    rhs=np.array([int(a not in covered) for a in allcare],dtype=np.int64)
    report=dict(status='bounded_no_quadratic_cell',inputs=7,additional_states=3,
                pinned_readout_rule='shared pivot with two signed-square residue bits and one freely chosen state',
                care_words=len(allcare),cap=cap)
    with gp.Env(params={'OutputFlag':0,'ThreadLimit':1}) as env,gp.Model(env=env) as model:
        model.Params.Threads=1;model.Params.SoftMemLimit=.36;model.Params.TimeLimit=seconds
        model.Params.SolutionLimit=1
        q=model.addMVar(F.shape[1],vtype=gp.GRB.INTEGER,lb=-cap,ub=cap)
        model.addConstr(F[allcare]@q>=rhs)
        variables=q.tolist()
        for i,(a,b) in enumerate(good.values()):
            if i==0:
                model.addConstr(F[a]@q==0)
                continue
            z=model.addVar(vtype=gp.GRB.BINARY)
            for k,w in enumerate((a,b)):
                row=F[w];ids=np.flatnonzero(row)
                ex=gp.LinExpr(row[ids].tolist(),[variables[int(j)] for j in ids])
                model.addGenConstrIndicator(z,k,ex==0)
        model.optimize()
        report.update(solver_status=int(model.Status),seconds=model.Runtime,nodes=int(model.NodeCount))
        if not model.SolCount:
            return report
        v=np.rint(q.X).astype(np.int64)
    E=F@v
    if np.any(E[allcare]<rhs) or any(min(E[list(ws)])!=0 for ws in good.values()):
        raise ValueError('nonexact result on promised trit inputs')
    edges={edge:n+i for i,edge in enumerate(combinations(range(n),2))}
    outside=np.setdiff1d(np.arange(1<<n),allcare)
    strength=max(1,1-int(E[outside].min()))
    for j in (1,3,5):
        ids=[0,j,j+1]
        v[-1]+=strength
        v[ids]-=strength
        for e in combinations(ids,2):
            v[edges[e]]+=strength
    P=F@v
    if (np.any(P[outside]<1) or np.any(P[allcare]<rhs) or any(min(P[list(ws)])!=0 for ws in good.values())):
        raise ValueError('composed guard replay failed')
    report.update(status='verified',coefficients=v.tolist(),compiled_maxQ=int(np.abs(v).max()),
                  guard_strength=strength,independently_checked_words=len(B))
    return report


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('output',type=Path);p.add_argument('--cap',type=int,choices=range(1,129),default=32)
    p.add_argument('--seconds',type=int,choices=range(1,61),default=33)
    a=p.parse_args()
    if a.output.exists():
        p.error('fresh receipt required')
    r=run(a.cap,a.seconds);atomic_json(a.output,r)
    print(r['status'],r.get('solver_status'),r.get('compiled_maxQ'),flush=True)
