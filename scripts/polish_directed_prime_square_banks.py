"""Certify sparser directed two-state banks on catalog prime-square leaves."""

import argparse
from hashlib import sha256
from itertools import combinations
import json
from pathlib import Path
import sys
import time
import warnings

import numpy as np
from scipy.optimize import Bounds, LinearConstraint, milp
from scipy.sparse import csr_matrix, eye, hstack, vstack

ROOT=Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0,str(ROOT))

from compiler.anchored_prime_square import construct, _strong
from compiler.prime_square_parent_lift import _parent_chart
from sat_qubo.shared_inverse_leaf import (
    SHARED_CATALOG, inverse_leaf_fingerprint, metrics, shared_leaf_rank, verify_shared_leaf_certificate,
)
from sat_qubo.modular_cache import _zero_auxiliary_terms, _zero_auxiliary_vector
from scripts.admit_anchored_prime_squares import component_cube_audit
from scripts.generate_modular_feasibility_tree import atomic_text
from scripts.polish_streaming_fixed_leaf import atomic_json
from scripts.promote_round244_1024 import shared_summary


def select_arcs(leaf):
    proof=leaf['prime_square_parent']
    a=proof['anchor']; support=proof['active_columns']; s=len(support)
    _,_,z,*_=_parent_chart(proof['parent'],None)
    masks={a^sum((w>>i&1)<<j for j,i in enumerate(support)) for w in z}
    pairs=list(combinations(range(s),2))
    arcs=sorted((*pairs,*((j,i) for i,j in pairs)))
    t=len(arcs)+len(pairs)
    cap=metrics(leaf)['maxQ']
    c=np.ones(t+1); c[-1]=1+t
    rows=[]; lo=[]; hi=[]
    def add(coefficients,l,u):
        row=np.zeros(t+1,dtype=np.int64)
        for k,v in coefficients:
            row[k]+=v
        rows.append(row);lo.append(l);hi.append(u)
    ix={e:i for i,e in enumerate(arcs)}
    for k,(i,j) in enumerate(pairs,len(arcs)):
        add(((ix[i,j],1),(k,-1)),-np.inf,0)
        add(((ix[j,i],1),(k,-1)),-np.inf,0)
        # Count each bidirectional pair as one output-output coupling.
        add(((ix[i,j],1),(ix[j,i],1),(t,-1)),-np.inf,0)
    for mask in masks:
        u=(mask-1)&mask
        while u:
            add(((k,1) for k,(i,j) in enumerate(arcs) if u>>i&1 and (mask^u)>>j&1),1,np.inf)
            u=(u-1)&mask
    for v in range(s):
        b=a>>v&1
        add([(k,1) for k,(i,j) in enumerate(arcs) if j==v]+[(t,-1)],-np.inf,-1)
        add([(k,(1-b)*(j==v)+(a>>j&1)*(i==v)) for k,(i,j) in enumerate(arcs)]
            +[(t,-1)],-np.inf,b-1)
    with warnings.catch_warnings():
        warnings.simplefilter('ignore',RuntimeWarning)
        fit=milp(c,integrality=np.ones(t+1),bounds=Bounds(np.r_[np.zeros(t),metrics(proof['parent'])['maxQ']],
                                                        np.r_[np.ones(t),cap]),
                 constraints=LinearConstraint(rows,lo,hi),options={'threads':1,'time_limit':5})
    if fit.x is None:
        return None,int(fit.status)
    picked=tuple(e for e,w in zip(arcs,np.rint(fit.x[:len(arcs)]),strict=True) if w==1)
    if not all(_strong(u,picked) for u in masks):
        raise ValueError('directed graph does not replay')
    return picked,int(fit.status)


def fit_literal(leaf):
    proof=leaf['prime_square_parent']; a=proof['anchor']; rows=proof['active_columns']; s=len(rows)
    _,_,z,*_=_parent_chart(proof['parent'],None)
    valid={sum((w>>i&1)<<j for j,i in enumerate(rows)) for w in z}
    m=(1<<s)-1
    words=np.arange(1<<s,1<<(2*s),dtype=np.int64)
    bits=(words[:,None]>>np.arange(2*s))&1
    pairs=[(i,j) for i,j in combinations(range(2*s),2) if j>=s]
    i,j=np.array(pairs).T
    F=csr_matrix(np.c_[bits[:,s:],bits[:,i]*bits[:,j]])
    lo=np.zeros(len(words),dtype=np.int8); hi=np.full(len(words),np.inf)
    for k,w in enumerate(words):
        u,b=int(w)&m,int(w)>>s
        if u in valid:
            if b==u^a:
                hi[k]=0
            else:
                lo[k]=1
    k=F.shape[1]; I=eye(k,format='csr')
    cap=metrics(leaf)['maxQ']; parent_peak=metrics(proof['parent'])['maxQ']
    # Four times each Ising field is integral. Include every repeated
    # bank contribution on a parent bit before imposing the old field cap.
    _,h,edges=_zero_auxiliary_terms(proof['parent']['coefficients'],proof['parent']['variables'])
    old_field=np.array([2*h[u]+sum(q for e,q in edges.items() if u in e) for u in rows]+[0]*s)
    field=np.zeros((2*s,k),dtype=np.int64)
    for u in range(s):
        field[s+u,u]=2
    digits=(proof['parent']['modulus']-1).bit_length()
    for hidx,(i,j) in enumerate(pairs,s):
        field[i,hidx]=digits if i<s else 1
        field[j,hidx]=1
    field_cap=int(4*metrics(leaf)['maxh'])
    events=[]; best=None
    for c in sorted({cap,max(2,parent_peak)}):
        if c>cap:
            continue
        # Lexicographic support, then L1; no terms touching only the parent.
        Z=csr_matrix((k,k))
        M=vstack((hstack((F,csr_matrix((len(words),2*k)))),
                  hstack((I,-c*I,Z)),hstack((-I,-c*I,Z)),
                  hstack((I,Z,-I)),hstack((-I,Z,-I)),
                  hstack((field,csr_matrix((2*s,2*k))))),format='csr')
        with warnings.catch_warnings():
            warnings.simplefilter('ignore',RuntimeWarning)
            fit=milp(np.r_[np.zeros(k),np.full(k,c*k+1),np.ones(k)],
                     integrality=np.r_[np.ones(2*k),np.zeros(k)],
                     bounds=Bounds(np.r_[np.full(k,-c),np.zeros(2*k)],np.r_[np.full(k,c),np.ones(k),np.full(k,c)]),
                     constraints=LinearConstraint(M,np.r_[lo,np.full(4*k,-np.inf),-field_cap-old_field],
                                                    np.r_[hi,np.zeros(4*k),field_cap-old_field]),
                     options={'threads':1,'time_limit':7})
        events.append(dict(cap=c,status=int(fit.status)))
        if fit.x is None:
            continue
        coeff=np.rint(fit.x[:k]).astype(np.int64)
        energies=F@coeff
        if (np.any(energies<lo) or np.any(energies>hi) or np.abs(coeff).max()>c
                or np.abs(field@coeff+old_field).max()>field_cap):
            raise ValueError('rounded literal bank did not verify')
        q=_zero_auxiliary_vector(0,[0]*s+coeff[:s].tolist(),dict(zip(pairs,coeff[s:],strict=True)))
        best=construct(proof['parent'],rows,a,bank_coefficients=q)
        break
    return best,events


def run(out, commit, literal, moduli):
    raw=SHARED_CATALOG.read_bytes(); bank=json.loads(raw)
    entries=bank['entries']; archive=bank.setdefault('adapter_frontier_variants',[])
    fingerprints={inverse_leaf_fingerprint(x) for x in archive}
    receipts=[]
    for i,leaf in enumerate(entries):
        proof=leaf.get('prime_square_parent',{})
        if proof.get('version')!=2 or moduli and leaf['modulus'] not in moduli:
            continue
        if literal:
            cand,events=fit_literal(leaf)
            search=dict(events=events)
        else:
            arcs,state=select_arcs(leaf)
            cand=None if arcs is None else construct(proof['parent'],proof['active_columns'],proof['anchor'],
                                                       directed_arcs=arcs)
            search=dict(arcs=arcs,solver_status=state)
        if cand is None:
            receipts.append(dict(modulus=leaf['modulus'],no_candidate=True,**search))
            continue
        oldm,newm=metrics(leaf),metrics(cand)
        row=dict(modulus=leaf['modulus'],variables=leaf['variables'],**search,previous=oldm,proposed=newm,
                 improved=shared_leaf_rank(cand)<shared_leaf_rank(leaf) and newm['maxh']<=oldm['maxh'])
        receipts.append(row)
        if not row['improved']:
            continue
        for field in ('left_weights','right_weights','left_offset','right_offset'):
            if json.dumps(cand[field])!=json.dumps(leaf[field]):
                raise ValueError('directed bank changed an affine readout')
        previous=verify_shared_leaf_certificate(leaf)
        bound=verify_shared_leaf_certificate(cand)
        independent=component_cube_audit(cand['coefficients'],cand['variables'],proof['parent']['variables'],
                                         deadline=time.monotonic()+45)
        if not bound['all_zero_words']==independent['all_zero_words']==previous['all_zero_words']:
            raise ValueError('whole-cube audit changed the original zero chart')
        cand.update(metrics=newm,verification=bound,independent_component_cube_audit=independent,
                    source='compiler/anchored_prime_square.py')
        ident=inverse_leaf_fingerprint(leaf)
        if ident not in fingerprints:
            archive.append(dict(leaf,adapter_frontier_note='original symmetric digit banks'))
            fingerprints.add(ident)
        entries[i]=cand
        row.update(fingerprint=inverse_leaf_fingerprint(cand),previous_fingerprint=ident,
                   conditioned_assignments=independent['assignments'],gap=independent['minimum_invalid_energy'],
                   unit_pairs=bound['unit_pairs'])
        print(leaf['modulus'],oldm['maxQ'],newm['maxQ'],oldm['quadratic_terms'],newm['quadratic_terms'],flush=True)
    report=dict(published=False,literal_banks=literal,before_sha256=sha256(raw).hexdigest(),records=receipts)
    if commit:
        if not any(row.get('fingerprint') for row in receipts) or SHARED_CATALOG.read_bytes()!=raw:
            raise ValueError('nothing eligible or the live catalog changed during verification')
        atomic_text(out.parent/'before_directed_bank_catalog.json',raw.decode('utf-8'))
        display=shared_summary(bank)
        atomic_json(SHARED_CATALOG,bank)
        atomic_text(SHARED_CATALOG.with_suffix('.txt'),display)
        report.update(published=True,after_sha256=sha256(SHARED_CATALOG.read_bytes()).hexdigest())
    atomic_json(out,report)


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('output',type=Path)
    parser.add_argument('--commit',action='store_true')
    parser.add_argument('--literal',action='store_true',help='fit the local penalty directly')
    parser.add_argument('--moduli',nargs='+',type=int)
    a=parser.parse_args()
    if a.output.exists():
        parser.error('fresh receipt required')
    run(a.output,a.commit,a.literal,a.moduli)
