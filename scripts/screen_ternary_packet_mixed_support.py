"""Eliminate all quadratic terms that depend only on the promised inputs."""

import argparse
from fractions import Fraction
from itertools import combinations
import json
import math
from pathlib import Path
import sys
import time
import warnings

import numpy as np
from scipy.linalg import qr, solve
from scipy.optimize import OptimizeWarning, linprog
from scipy.sparse import csr_matrix, hstack

ROOT=Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0,str(ROOT))

from scripts.fit_ternary_native_packet import lift_features, prepare, rational_recovery, replay
from scripts.polish_streaming_fixed_leaf import atomic_json
from scripts.search_two_state_ternary_mod9 import replay_rejection


def output_terms(Y):
    i,j=np.triu_indices(Y.shape[1],1)
    return np.c_[Y,Y[:,i]*Y[:,j]]


def hidden_rows(X,Y):
    return np.c_[(X[:,:,None]*Y[:,None,:]).reshape(len(X),-1),output_terms(Y)]


def tensor_differences(G):
    """Integer anchored differences in each of the six ternary axes."""
    cube=G.reshape(*([3]*6),G.shape[-1]).copy()
    for k in range(6):
        W=np.moveaxis(cube,k,0)
        W[1:] -= W[0]
    return cube.reshape(G.shape)


def high_rows(G):
    """Discard coefficients depending on <=4 trits in the tensor basis."""
    transformed=tensor_differences(G)
    idx=np.arange(3**6)
    support=sum((idx//3**k%3!=0) for k in range(6))
    H=transformed[support>4]
    return H[np.any(H,axis=1)]


def full_relative(X,O,seed,q):
    p,j=X.shape[1],O.shape[1]
    mixed=q[:p*j].reshape(p,j)
    E=(X@mixed)@O.T+output_terms(O)@q[p*j:]
    return E-E[np.arange(len(X)),seed][:,None]


def exact_integer_grid(floating, check):
    for d in (1,2,3,4,6,8,12,24,48,60,120,240,360,720,2520,5040,60060):
        scaled=floating*d
        if np.max(np.abs(scaled-np.rint(scaled))) < 1.e-5:
            integers=np.rint(scaled).astype(np.int64)
            if check(integers,d):
                return integers,d
    raise ValueError('no exact rational-grid replay for the raw-feature span')


def modular_nonsingular(P,prime=1009):
    M=P.copy()%prime
    for j in range(len(M)):
        candidates=np.flatnonzero(M[j:,j])
        if not len(candidates):
            return False
        k=j+int(candidates[0])
        M[[j,k]]=M[[k,j]]
        scale=M[j+1:,j]*pow(int(M[j,j]),-1,prime)%prime
        M[j+1:,j:]=(M[j+1:,j:]-scale[:,None]*M[j,j:])%prime
    return True


def exact_projector(X):
    """Identify a basis numerically, prove all interpolation in integers."""
    F=tensor_differences(lift_features(X))
    _,r,k=qr(F.astype(float),mode='economic',pivoting=True)
    rank=int(np.count_nonzero(np.abs(r.diagonal())>1.e-8))
    cols=k[:rank]
    B=F[:,cols]
    _,_,i=qr(B.T.astype(float),mode='economic',pivoting=True)
    pts=i[:rank]
    P=B[pts]
    if not any(modular_nonsingular(P,prime) for prime in (1009,1013,1019)):
        raise ValueError('selected raw-feature pivot lacked an exact rank witness')
    extension=solve(P.T.astype(float),B.T.astype(float)).T
    C,d=exact_integer_grid(extension,lambda C,d:np.array_equal(C@P,d*B))
    # Required for an exclusion: verify that interpolation also reconstructs
    # *every other* raw-only feature, not just the selected columns.
    if not np.array_equal(C@F[pts],d*F):
        raise ValueError('selected raw columns did not span the entire input space')
    return P,cols,pts,C,d,F.shape[1]


def recover_full(X,O,seed,invalid,point,known,projector):
    P,cols,pts,_,_,nraw=projector
    coeff_raw=np.zeros(nraw)
    coeff_raw[cols]=solve(P.astype(float),-known[pts]@point)
    p,j=X.shape[1],O.shape[1]
    coeff_hidden=point[p*j:]
    c=np.zeros((p+j,p+j))
    c[np.triu_indices(p,1)[0],np.triu_indices(p,1)[1]]=coeff_raw[p:-1]
    c[:p,p:]=point[:p*j].reshape(p,j)
    i,k=np.triu_indices(j,1);c[p+i,p+k]=coeff_hidden[j:]
    q=np.r_[coeff_raw[:p],coeff_hidden[:j],c[np.triu_indices(p+j,1)],coeff_raw[-1]]
    return rational_recovery(q,X,O,seed,invalid)


def solve_den(A,b):
    """Exact fraction-free square solve over Z."""
    from sympy import ZZ
    from sympy.polys.matrices import DomainMatrix

    D=DomainMatrix.from_list(A.tolist(),ZZ).to_sparse()
    Y=DomainMatrix.from_list([[int(x)] for x in b],ZZ).to_sparse()
    X,den=D.solve_den(Y,method='rref')
    return [int(row[0]) for row in X.to_list()],int(den)


def face_recovery(X,O,seed,invalid,point,known,tensor,projector,Aeq):
    """Round in the exact face, including every numerically active zero."""
    E=full_relative(X,O,seed,point)
    pick=np.nonzero((~invalid)&(np.abs(E)<1.e-7))
    H=known[pick[0]]-hidden_rows(X[pick[0]],O[pick[1]])
    Z=np.unique(np.vstack((Aeq,H)),axis=0)
    Z=Z[np.any(Z,axis=1)]
    _,R,ii=qr(Z.T.astype(float),mode='economic',pivoting=True)
    rank=int(np.count_nonzero(np.abs(R.diagonal())>1.e-8))
    Zb=Z[ii[:rank]]
    _,_,jj=qr(Zb.astype(float),mode='economic',pivoting=True)
    piv,free=jj[:rank],jj[rank:]
    P=Zb[:,piv]
    plan=dict(face_rows=len(Z),face_rank=rank,free_columns=len(free),precision_attempts=[])
    if not any(modular_nonsingular(P,p) for p in (1009,1013,1019)):
        return None,plan
    Praw,cols,pts,_,_,nraw=projector
    p,n=X.shape[1],O.shape[1]
    for scale in (128,1024,8192,65536,524288):
        vf=np.rint(2*scale*point[free]).astype(np.int64)
        if sum(abs(vf.astype(object)))>=1<<53:
            raise ValueError('plateau on an unsafe coefficient scale')
        v,dd=solve_den(P,-Zb[:,free]@vf)
        W=np.zeros(len(point),dtype=object)
        W[free]=[int(x)*dd for x in vf];W[piv]=v
        if dd<0:
            W=-W;dd=-dd
        if np.any(Z@W):
            raise ValueError('numerical pivot did not span the exact zero face')
        gg=math.gcd(dd*scale,*map(abs,W))
        W=W//gg;gap=(dd*scale)//gg
        if sum(map(abs,W))>=1<<59:
            plan['precision_attempts'].append([scale,'integer_too_large'])
            continue
        V=np.array(W,dtype=np.int64)
        delta=full_relative(X,O,seed,V)
        if np.any(delta<0) or np.any(delta[invalid]<gap):
            plan['precision_attempts'].append([scale,'violated_relative_floor'])
            continue
        raw,dr=solve_den(Praw,-tensor[pts]@W)
        if dr<0:
            raw=[-a for a in raw];dr=-dr
        raw0=np.zeros(nraw,dtype=object);raw0[cols]=raw
        W=W*dr;gap*=dr
        cm=np.zeros((p+n,p+n),dtype=object)
        cm[np.triu_indices(p,1)]=raw0[p:-1]
        cm[:p,p:]=W[:p*n].reshape(p,n)
        i,j=np.triu_indices(n,1);cm[p+i,p+j]=W[p*n+n:]
        q=list(map(int,np.r_[raw0[:p],W[p*n:p*n+n],cm[np.triu_indices(p+n,1)],raw0[-1]]))
        g=math.gcd(gap,*q)
        q=[a//g for a in q];gap//=g
        if sum(map(abs,q))<1<<61 and replay(X,O,seed,invalid,q,gap):
            plan['precision_attempts'].append([scale,'verified'])
            return (q,gap),plan
        plan['precision_attempts'].append([scale,'full_replay_failed'])
    return None,plan


def exact_slack_dual(A,b,equalities,seconds):
    """Find a sparse dual from the positive minimum common slack."""
    D=A.shape[1]
    G=hstack((A,-np.ones((len(b),1))),format='csr')
    Z=np.c_[equalities,np.zeros(len(equalities))]
    with warnings.catch_warnings():
        warnings.simplefilter('ignore',OptimizeWarning)
        r=linprog(np.r_[np.zeros(D),1],A_ub=G,b_ub=-b,A_eq=Z,b_eq=np.zeros(len(Z)),
                  bounds=[(None,None)]*D+[(0,None)],method='highs-ipm',
                  options={'threads':1,'time_limit':seconds})
    if not r.success or r.fun<1.e-7:
        return None
    l=-r.ineqlin.marginals;m=r.eqlin.marginals
    i=np.flatnonzero(l>1.e-10); j=np.flatnonzero(np.abs(m)>1.e-10)
    # Small support makes exact reconstruction and replay practical.
    H=-A[i].toarray().astype(np.int64)
    E=equalities[j]
    for limit in (16,256,4096,65536,1000000):
        vals=[Fraction(float(v)).limit_denominator(limit) for v in np.r_[l[i],m[j]]]
        factor=math.lcm(*(v.denominator for v in vals))
        counts=[v.numerator*(factor//v.denominator) for v in vals]
        if sum(map(abs,counts))>=1<<43:
            continue
        count=np.asarray(counts,dtype=np.int64)
        if np.any(count[:len(i)]@H+count[len(i):]@E):
            continue
        mass=int(count[:len(i)]@b[i])
        if mass<=0:
            continue
        cert=dict(geo=[[int(k),int(v)] for k,v in zip(i,count[:len(i)]) if v],
                  zero=[[int(k),int(v)] for k,v in zip(j,count[len(i):]) if v],mass=mass)
        replay_rejection(-A.toarray().astype(np.int64),b,equalities,cert)
        return cert
    return None


def screen(profile,r,seconds,*, use_exact_span=False,certify=False,exact_face=False):
    X,O,seed,b=prepare(profile,r)
    known=hidden_rows(X,O[seed])
    projector=exact_projector(X) if use_exact_span else None
    if projector is not None:
        _,_,pts,C,d,_=projector
        tensor=tensor_differences(known)
        Aeq=d*tensor-C@tensor[pts]
        Aeq=np.unique(Aeq[np.any(Aeq,axis=1)],axis=0)
    else:
        Aeq=high_rows(known)
    seed_rows={(i,int(w)^1<<k) for i,w in enumerate(seed) for k in range(8)}
    report=dict(removed=profile['removed'],offset=r['offset'],codec=r['weights'],hidden_columns=known.shape[1],
                mandatory_span_equalities=len(Aeq),exact_raw_span=use_exact_span,
                events=[],status='bounded_unresolved')
    if projector is not None:
        report['raw_feature_rank']=len(projector[1])
        report['integer_interpolation_denominator']=projector[4]
    ending=time.monotonic()+seconds
    for _ in range(18 if use_exact_span else 10):
        if ending-time.monotonic()<.3:
            break
        p,w=np.asarray(sorted(seed_rows),dtype=np.int64).T
        A=csr_matrix(known[p]-hidden_rows(X[p],O[w]),dtype=float)
        with warnings.catch_warnings():
            warnings.simplefilter('ignore',OptimizeWarning)
            result=linprog(np.zeros(known.shape[1]),A_ub=A,b_ub=-b[p,w].astype(float),
                           A_eq=Aeq,b_eq=np.zeros(len(Aeq)),bounds=(None,None),
                           method='highs-ipm',options={'threads':1,'time_limit':max(.1,ending-time.monotonic())})
        ev=dict(status=int(result.status),floors=len(p))
        report['events'].append(ev)
        if not result.success:
            if result.status==2:
                report['status']='necessary_lp_rejected_not_exact_certified'
                if certify:
                    proof=exact_slack_dual(A,b[p,w].astype(np.int64),Aeq,5)
                    if proof:
                        report.update(status='exact_infeasible_frozen_guide_section',certificate=proof,
                                      active_floor_rows=[[int(i),int(j)] for i,j in zip(p,w,strict=True)])
            break
        V=b-full_relative(X,O,seed,result.x)
        ev['violations']=int(np.count_nonzero(V>1.e-7))
        if not ev['violations']:
            if projector is None:
                report['status']='numerical_pass_full_relative_floors_only'
            else:
                ans=recover_full(X,O,seed,b,result.x,tensor,projector)
                report['status']='numerical_only_full_raw_span'
                if ans is None and exact_face:
                    ans,receipt=face_recovery(X,O,seed,b,result.x,known,tensor,projector,Aeq)
                    report['exact_face_fit']=receipt
                if ans:
                    q,gap=ans
                    report.update(status='exact_positive_on_promised_core_words',coefficients=q,
                                  unit_gap_numerator=gap,integer_maxQ=max(map(abs,q)))
            break
        ix=np.flatnonzero(V.ravel()>1.e-7)
        ix=ix[np.argsort(-V.ravel()[ix])[:384]]
        before=len(seed_rows)
        seed_rows.update((int(k//len(O)),int(k%len(O))) for k in ix)
        if len(seed_rows)==before:
            raise ValueError('violated active row after numerical solve')
    return report


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('source',type=Path)
    p.add_argument('output',type=Path)
    p.add_argument('--seconds',type=int,choices=range(1,16),default=5)
    p.add_argument('--exact-raw-span',action='store_true')
    p.add_argument('--certify-rejections',action='store_true')
    p.add_argument('--exact-face-recovery',action='store_true')
    p.add_argument('--removed',type=int,nargs=4)
    p.add_argument('--offsets',type=int,nargs='+')
    a=p.parse_args()
    if a.output.exists():
        p.error('fresh output required')
    d=json.loads(a.source.read_bytes())
    out=dict(status='running',records=[])
    for profile in d['removed_profiles']:
        if a.removed is not None and profile['removed']!=a.removed:
            continue
        for r in profile['records']:
            if r['status']!='relaxed_survivors' or a.offsets is not None and r['offset'] not in a.offsets:
                continue
            row=screen(profile,r,a.seconds,use_exact_span=a.exact_raw_span,certify=a.certify_rejections,
                       exact_face=a.exact_face_recovery)
            out['records'].append(row)
            atomic_json(a.output,out)
            print({k:v for k,v in row.items() if k not in ('coefficients','certificate','active_floor_rows')},flush=True)
    out['status']='finished'
    atomic_json(a.output,out)
