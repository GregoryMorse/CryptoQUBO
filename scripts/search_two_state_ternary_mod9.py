"""Complete arithmetic menu for a two-state signed product modulo nine."""

import argparse
from fractions import Fraction
from itertools import combinations_with_replacement,product
import json
import math
from pathlib import Path
import sys
import warnings

import numpy as np
from scipy.optimize import Bounds,LinearConstraint,OptimizeWarning,linprog,milp

ROOT=Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0,str(ROOT))

from compiler.projective_qubo import lift_matrix,project_word
from scripts.polish_streaming_fixed_leaf import features,atomic_json


def arithmetic_menu(modulus):
    q=tuple(range((modulus+1)//2))
    left=np.array([(a,0,b) for a,b in product(range(modulus),repeat=2)],dtype=np.int16)
    right=np.array(list(product(range(modulus),repeat=3)),dtype=np.int16)
    t=np.arange(-1,2)
    for a,b in combinations_with_replacement(q,2):
        S=[0,a,b,(a+b)%modulus]
        B=(t[None,None,:,None]*t[None,None,None,:]-left[:,None,:,None]-right[None,:,None,:])%modulus
        hit=np.isin(B,S).all(axis=(2,3))
        for i,j in zip(*np.nonzero(hit)):
            opts=[[k for k,v in enumerate(S) if v==w] for w in B[i,j].flat]
            yield (a,b),left[i].tolist(),right[j].tolist(),opts


def care_rows():
    raw=((1,0),(0,0),(0,1))
    words=[]
    for i,j in product(range(3),repeat=2):
        row=(1,*raw[i],*raw[j],0,0)
        w=sum(b<<q for q,b in enumerate(row))
        words.append([project_word(w^(state<<5),7,0) for state in range(4)])
    return words


def readout(coeff,left,right,m):
    r=right[1]
    w=[left[0],left[2],right[0]-r,right[2]-r,*coeff]
    off=-sum(w)-r
    return off%m,[(r-off)%m,*(t%m for t in w)]


def exact_rejection(H,b,Z):
    """Find a sparse Farkas combination and replay it in integer arithmetic."""
    d=len(H[0]); k=len(H); p=len(Z)
    M=np.r_[np.column_stack((H.T,Z.T,-Z.T)),np.r_[b,np.zeros(2*p,dtype=np.int64)][None,:]]
    want=np.r_[np.zeros(d,dtype=np.int64),1]
    with warnings.catch_warnings():
        warnings.simplefilter('ignore',OptimizeWarning)
        lp=linprog(np.zeros(k+2*p),A_eq=M,b_eq=want,bounds=(0,None),method='highs',options={'threads':1})
    if lp.status!=0:
        return None
    def reconstruct(vals):
        den=math.lcm(*(v.denominator for v in vals))
        w=[v.numerator*(den//v.denominator) for v in vals]
        if sum(map(abs,w))>=1<<43 or any(a<0 for a in w) or any((M@np.array(w,dtype=np.int64)-den*want)):
            return None
        return dict(geo=[[i,a] for i,a in enumerate(w[:k]) if a],
                    zero=[[i,w[k+i]-w[k+p+i]] for i in range(p) if w[k+i]!=w[k+p+i]],mass=den)
    for cap in (32,4096,1000000):
        cert=reconstruct([Fraction(float(a)).limit_denominator(cap) for a in lp.x])
        if cert:
            return cert
    import sympy as sp
    at=np.flatnonzero(lp.x>1.e-8)
    solution,parameters=sp.Matrix(M[:,at]).gauss_jordan_solve(sp.Matrix(want))
    solution=solution.subs({z:0 for z in parameters}); exact=[Fraction(0)]*len(lp.x)
    for i,v in zip(at,solution):
        exact[int(i)]=Fraction(int(v.p),int(v.q))
    return reconstruct(exact)


def replay_rejection(H,b,Z,cert):
    r=np.zeros(H.shape[1],dtype=np.int64); m=0
    if (sum(abs(v) for menu in ('geo','zero') for i,v in cert[menu])>=1<<43
            or any(type(i) is not int or type(v) is not int for menu in ('geo','zero') for i,v in cert[menu])):
        raise ValueError('nonexact or out-of-range Farkas coefficient')
    for i,v in cert['geo']:
        if not 0<=i<len(H) or v<0:
            raise ValueError('invalid inequality multiplier')
        r+=v*H[i];m+=v*int(b[i])
    for i,v in cert['zero']:
        if not 0<=i<len(Z):
            raise ValueError('invalid zero multiplier')
        r+=v*Z[i]
    if np.any(r) or m<1 or m!=cert['mass']:
        raise ValueError('Farkas identity did not replay')
    return m


def replay_all(report):
    F=features(range(64),6)[1].astype(np.int64)
    care=care_rows(); allowed=sorted(w for row in care for w in row); H=F[allowed]
    makekey=lambda c,f,g,ids:(tuple(c),tuple(f),tuple(g),tuple(ids))
    certs={makekey(r['coeff'],r['left'],r['right'],r['ids']):r['certificate'] for r in report['proofs']}
    if len(certs)!=len(report['proofs']):
        raise ValueError('duplicate section proof')
    for coeff,f,g,opts in arithmetic_menu(9):
        valid={row[k] for row,ss in zip(care,opts) for k in ss}
        rhs=np.asarray([int(w not in valid) for w in allowed])
        for ids in product(*opts):
            k=makekey(coeff,f,g,ids)
            if k not in certs:
                raise ValueError('incomplete two-state section census')
            replay_rejection(H,rhs,F[[row[i] for row,i in zip(care,ids)]],certs.pop(k))
    if certs:
        raise ValueError('section proof outside the arithmetic census')
    return len(report['proofs'])


def run(cap,certify=False):
    m=9;n=7
    L0,_=lift_matrix(n,0)
    L=np.column_stack((L0,np.r_[np.zeros(len(L0)-1,dtype=np.int64),1]))
    B,F=features(range(1<<(n-1)),n-1); F=F.astype(np.int64)
    X=features(range(1<<n),n)[1].astype(np.int64)
    care=care_rows();allowed=sorted(w for row in care for w in row)
    # First allow arbitrary energy on forbidden raw inputs. An infeasible
    # promised-domain section cannot be repaired by a domain penalty.
    H=F[allowed]
    report=dict(status='no_verified_cell',modulus=m,cap=cap,charts=0,sections=0,rejected_lp=0,unknown_lp=0,proofs=[],
                feasible_lp=0,by_state_weights={},candidate=None)
    d=L.shape[1]
    for coeff,f,g,opts in arithmetic_menu(m):
        report['charts']+=1
        name=str(coeff); nsec=report['by_state_weights'].setdefault(name,dict(charts=0,sections=0,rejected_lp=0))
        nsec['charts']+=1
        valid={row[k] for row,ss in zip(care,opts) for k in ss}
        rhs=np.asarray([int(w not in valid) for w in allowed])
        for ids in product(*opts):
            report['sections']+=1; nsec['sections']+=1
            chosen=[row[k] for row,k in zip(care,ids)]; Z=F[chosen]
            with warnings.catch_warnings():
                warnings.simplefilter('ignore',OptimizeWarning)
                model=linprog(np.zeros(d),A_eq=Z,b_eq=np.zeros(len(Z)),A_ub=-H,b_ub=-rhs,
                              bounds=[(None,None)]*d,method='highs',options={'threads':1})
            if model.status==2:
                report['rejected_lp']+=1; nsec['rejected_lp']+=1
                if certify:
                    proof=exact_rejection(H,rhs,Z)
                    if proof is not None:
                        replay_rejection(H,rhs,Z,proof)
                        report['proofs'].append(dict(coeff=coeff,left=f,right=g,ids=ids,certificate=proof))
                continue
            if model.status!=0:
                report['unknown_lp']+=1
                continue
            report['feasible_lp']+=1
            allrhs=np.asarray([int(w not in valid) for w in range(len(F))])
            with warnings.catch_warnings():
                warnings.filterwarnings('ignore',message='Unrecognized options detected')
                out=milp(np.zeros(d),integrality=np.ones(d),bounds=Bounds(-cap*3,cap*3),
                         constraints=[LinearConstraint(F,allrhs,np.inf),LinearConstraint(Z,0,0),LinearConstraint(L,-cap,cap)],
                         options={'time_limit':1.,'threads':1})
            if out.x is None:
                continue
            y=np.rint(out.x).astype(np.int64); q=L@y
            if np.any(F@y<allrhs) or np.any(Z@y) or np.max(np.abs(q))>cap:
                raise ValueError('numeric cell result failed exact replay')
            off,w=readout(coeff,f,g,m)
            cover=set()
            for word in np.flatnonzero(X@q==0):
                row=[int(word)>>i&1 for i in range(n)]
                a,b,c,d0,e,h,k=row
                t,u=c-b,e-d0
                v=(off+sum(r*s for r,s in zip(w,row)))%m
                if any(len(z)==1 for z in ({a,b,c},{a,d0,e})) or v!=(2*a-1)*t*u%m:
                    raise ValueError('two-state cell has an incorrect zero')
                cover.add((a,t,u))
            if len(cover)!=18:
                raise ValueError('two-state cell lost a promised input pair')
            report.update(status='verified',candidate=dict(coefficients=q.tolist(),weights=w,offset=off,
                state_weights=coeff,left_univariate=f,right_univariate=g,verified_rows=1<<n,cap=int(abs(q).max())))
            return report
    if certify and len(report['proofs'])==report['sections']:
        report['status']='exact_infeasible_two_state_product'
        report['exact_sections_replayed']=replay_all(report)
    return report


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('output',type=Path)
    p.add_argument('--cap',type=int,choices=range(1,129),default=48)
    p.add_argument('--certify',action='store_true')
    p.add_argument('--replay',action='store_true')
    a=p.parse_args()
    if a.replay:
        print('EXACT REPLAY',replay_all(json.loads(a.output.read_bytes())),flush=True)
        sys.exit(0)
    if a.output.exists():p.error('fresh receipt required')
    r=run(a.cap,a.certify);atomic_json(a.output,r);print({k:v for k,v in r.items() if k!='proofs'},flush=True)
