"""Seeded joint packet: encode only the weighted sum of the retired states."""

import argparse
from itertools import combinations, combinations_with_replacement, product
import json
from pathlib import Path
import sys

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0,str(ROOT))

from scripts.polish_streaming_fixed_leaf import atomic_json
from scripts.probe_joint_ternary_sum_guides import care_samples
from scripts.probe_ternary_joint_carries import screen
from scripts.search_two_state_ternary_mod9 import replay_rejection


def unique_codes(image):
    """All normalized nonzero three-bit affine codes unique on this image."""
    for w in combinations_with_replacement(range(1,5),3):
        sums = [sum((u>>j&1)*v for j,v in enumerate(w)) for u in range(8)]
        for offset in range(9):
            y=[(v+offset)%9 for v in sums]
            if all(y.count(i)==1 for i in image):
                yield w,offset,tuple(y.index(i) if i in image else -1 for i in range(9))


def preference_rows(raw, codeword, weights, offset, residual):
    """A linear necessary condition across *all* wrong output codewords."""
    O = (np.arange(8)[:,None]>>np.arange(3))&1
    sq = np.asarray([O[:,i]*O[:,j] for i,j in combinations(range(3),2)]).T
    Z = (offset+O@weights)%9
    cases,switch=np.nonzero(residual[:,None]!=Z)
    correct=codeword[cases]
    delta=O[switch]-O[correct]
    X=np.c_[np.ones(len(cases),dtype=np.int64),raw[cases]]
    return np.c_[(delta[:,:,None]*X[:,None,:]).reshape(len(cases),-1),sq[switch]-sq[correct]]


def run(seconds):
    raw,old,total=care_samples(True)
    native=np.zeros(len(total),dtype=np.int64)
    for p in range(3):
        native += -2+raw[:,p*4+1]-raw[:,p*4+3]
    w=np.tile([-1,1,3],3)
    if np.any(native+old@w!=total):
        raise ValueError('seed readout no longer matches exact signed products')
    rows=[]
    totals={'profiles':0,'single_flip_exact':0,'joined_preference_exact':0,'unknown':0,'relaxed_survivors':0}
    bank={}
    for removed in combinations(range(9),4):
        kept=tuple(i for i in range(9) if i not in removed)
        residual=old[:,removed]@w[list(removed)]%9
        image=tuple(map(int,np.unique(residual)))
        X=np.c_[raw,old[:,kept]]
        record=dict(removed=removed,kept=kept,image=image,records=[])
        for weights,offset,code in unique_codes(image):
            codeword=np.asarray(code)[residual]
            output=(codeword[:,None]>>np.arange(3))&1
            row=dict(weights=weights,offset=offset,code=code,bit=None,certificate=None)
            totals['profiles']+=1
            for bit in (0,1,2):
                sig=removed,code,bit
                if sig not in bank:
                    H=(1-2*output[:,bit,None])*np.c_[np.ones(len(X),dtype=np.int64),X,np.delete(output,bit,axis=1)]
                    ans=screen(H,np.ones(len(H),dtype=np.int64),[],seconds)
                    bank[sig]=(ans['lp_status'],ans['certificate'])
                st,cert=bank[sig]
                if cert is not None:
                    totals['single_flip_exact']+=1
                    row.update(bit=bit,certificate=cert,status='single_flip_exact')
                    break
                if st!=0:
                    totals['unknown']+=1
                    row.update(bit=bit,lp_status=st,status='bounded_inconclusive')
                    break
            else:
                H=preference_rows(X,codeword,weights,offset,residual)
                ans=screen(H,np.ones(len(H),dtype=np.int64),[],seconds)
                key='joined_preference_exact' if ans['certificate'] else 'relaxed_survivors' if ans['lp_status']==0 else 'unknown'
                totals[key]+=1
                row.update(status=key,lp_status=ans['lp_status'],certificate=ans['certificate'])
            record['records'].append(row)
        rows.append(record)
    return dict(status='seeded_native_residual_screen',**totals,removed_profiles=rows)


def replay(report):
    raw,old,_=care_samples(True)
    w=np.tile([-1,1,3],3)
    keepall=set(combinations(range(9),4))
    counts={'profiles':0,'single_flip_exact':0,'joined_preference_exact':0,'unknown':0,'relaxed_survivors':0}
    for p in report['removed_profiles']:
        removed,kept=tuple(p['removed']),tuple(p['kept'])
        keepall.remove(removed)
        if kept!=tuple(i for i in range(9) if i not in removed):
            raise ValueError('kept/removed guide sets disagree')
        residual=old[:,removed]@w[list(removed)]%9
        unique=tuple(map(int,np.unique(residual)))
        if tuple(p['image'])!=unique:
            raise ValueError('saved residual image differs from the actual one')
        X=np.c_[raw,old[:,kept]]
        codes=set(unique_codes(unique))
        for row in p['records']:
            weights,offset,code=tuple(row['weights']),row['offset'],tuple(row['code'])
            codes.remove((weights,offset,code))
            st=row['status']
            counts['profiles']+=1
            counts['unknown' if st=='bounded_inconclusive' else st]+=1
            if not row['certificate']:
                if st in ('single_flip_exact','joined_preference_exact'):
                    raise ValueError('missing saved exact rejection')
                continue
            codeword=np.asarray(code)[residual]
            output=(codeword[:,None]>>np.arange(3))&1
            if st=='single_flip_exact':
                bit=row['bit']
                H=(1-2*output[:,bit,None])*np.c_[np.ones(len(X),dtype=np.int64),X,np.delete(output,bit,axis=1)]
            elif st=='joined_preference_exact':
                H=preference_rows(X,codeword,weights,offset,residual)
            else:
                raise ValueError('unexpected certificate outside the exact exclusion statuses')
            replay_rejection(H,np.ones(len(H),dtype=np.int64),np.empty((0,H.shape[1]),dtype=np.int64),row['certificate'])
        if codes:
            raise ValueError('incomplete code menu')
    if keepall or any(report[k]!=v for k,v in counts.items()):
        raise ValueError('incomplete receipt or count mismatch')
    return counts


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('output',type=Path)
    p.add_argument('--seconds',type=int,choices=range(1,10),default=2)
    p.add_argument('--replay',action='store_true')
    a=p.parse_args()
    if a.replay:
        print('EXACT REPLAY',replay(json.loads(a.output.read_bytes())),flush=True)
        sys.exit(0)
    if a.output.exists():
        p.error('fresh output required')
    r=run(a.seconds)
    atomic_json(a.output,r)
    print({k:v for k,v in r.items() if k!='removed_profiles'},flush=True)
