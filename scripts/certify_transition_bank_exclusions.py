"""Turn care-chart LP negatives into exact feature-moment contradictions."""

import argparse
from fractions import Fraction
import json
import math
from pathlib import Path
import sys
import warnings

import numpy as np
from scipy.optimize import linprog
from scipy.sparse import csr_matrix, hstack, vstack
from sympy import ZZ
from sympy.polys.matrices import DomainMatrix
from sympy.polys.matrices.exceptions import DMError

ROOT=Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0,str(ROOT))

from compiler.prime_square_parent_lift import _parent_chart
from scripts.fit_projective_transition_cells import Cell, allowed_transitions, transition_pairs
from scripts.polish_streaming_fixed_leaf import atomic_json


def exact_circuit(cell,care):
    b,good=cell.bounds(care)
    bad=np.flatnonzero(b>0)
    X=cell.F
    ac=vstack((hstack((X[bad].T,X[good].T)),
               csr_matrix(np.r_[np.ones(len(bad)),np.zeros(len(good))][None,:])),format='csr')
    with warnings.catch_warnings():
        warnings.simplefilter('ignore')
        fit=linprog(np.zeros(len(bad)+len(good)),A_eq=ac,b_eq=np.r_[np.zeros(X.shape[1]),1],
                    bounds=[(0,None)]*len(bad)+[(None,None)]*len(good),method='highs',
                    options={'threads':1,'time_limit':3})
    if not fit.success:
        return dict(status='no_reconstructed_circuit',lp_status=int(fit.status))
    def checks(multipliers):
        if not all(v>=0 for v in multipliers[:len(bad)]) or not any(multipliers[:len(bad)]):
            return None
        # Verify with Python integer addition, independent of floating-point
        # solver arithmetic and not requiring a bound on the denominator.
        check=[0]*X.shape[1]
        terms=[]
        for index,weight in zip((*bad,*good),multipliers,strict=True):
            if not weight:
                continue
            for i in X.indices[X.indptr[index]:X.indptr[index+1]]:
                check[i]+=weight
            terms.append([int(index),weight])
        if not any(check):
            return dict(status='exact_contradiction',positive_floor=sum(multipliers[:len(bad)]),terms=terms)
        return None

    for limit in (32,256,8192):
        fractions=[Fraction(float(v)).limit_denominator(limit) for v in fit.x]
        den=math.lcm(*(c.denominator for c in fractions))
        ans=checks([int(v*den) for v in fractions])
        if ans is not None:
            return ans
    # HiGHS supplies a small support. Solve its moment equations over Z
    # rather than guessing the denominators of an ill-conditioned vertex.
    support=np.flatnonzero(np.abs(fit.x)>1e-9)
    if 0<len(support)<=ac.shape[0]:
        A=DomainMatrix.from_list(ac[:,support].toarray().astype(np.int64).tolist(),ZZ)
        y=DomainMatrix.from_list([[0]]*(X.shape[1])+[[1]],ZZ)
        try:
            w,den=A.solve_den(y,method='rref')
        except DMError:
            pass
        else:
            mult=[0]*len(fit.x)
            for k,row in zip(support,w.to_list(),strict=True):
                mult[k]=int(row[0])*(1 if den>0 else -1)
            ans=checks(mult)
            if ans is not None:
                return dict(ans,recovery='exact_support_solve')
    return dict(status='floating_candidate_not_certified',lp_status=int(fit.status))


def run(data,packed=None,packed_fit=None):
    p,d,words,*_=_parent_chart(data['parent_in'],None)
    roots=tuple(sorted(w|(v<<d) for w,v in zip(words,data['feature'],strict=True)))
    cols=data['cols'];cell=Cell(d+1,len(cols),roots)
    receipts=[]
    for rec in data['tests'] if packed_fit is None else packed_fit['tests']:
        if packed is None:
            ports=transition_pairs(rec['anchor'],rec['modes'],p)
            mapped=tuple(tuple((cols[i],c) if i>=0 else (i,c) for i,c in pair) for pair in ports)
            metadata=dict(anchor=rec['anchor'],modes=rec['modes'])
        else:
            family=packed['prototypes'][rec['prototype']]['ports']
            mapped=tuple(((b[0],1-b[1]),(a[0],1-a[1])) if k else (tuple(a),tuple(b))
                         for (a,b,_),k in zip(family,rec['flips'],strict=True))
            metadata=dict(prototype=rec['prototype'],flips=rec['flips'])
        care=allowed_transitions(roots,mapped)
        proof=exact_circuit(cell,care)
        receipts.append(dict(**metadata,**proof))
    return dict(prime=p,roots=roots,cols=cols,outputs=len(cols),records=receipts,
                exact_contradictions=sum(r['status']=='exact_contradiction' for r in receipts))


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('source',type=Path);p.add_argument('output',type=Path)
    p.add_argument('--packed',nargs=2,type=Path,metavar=('DIRECTIONS','FITS'))
    a=p.parse_args()
    if a.output.exists():
        p.error('fresh receipt required')
    row,=json.loads(a.source.read_bytes())['records']
    options=() if a.packed is None else (json.loads(a.packed[0].read_bytes())['records'][0],
                                        json.loads(a.packed[1].read_bytes()))
    r=run(row,*options);atomic_json(a.output,r)
    print(r['prime'],r['exact_contradictions'],'/',len(r['records']),flush=True)
