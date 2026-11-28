"""Test the exact one-count compression of the current rank-two window."""
import argparse
import json
from pathlib import Path
import sys

import numpy as np

ROOT=Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:sys.path.insert(0,str(ROOT))
from compiler.bounded_next_carry_profile import certified_chart
from compiler.current_care_technology import pack
from compiler.dyadic_tangent_lift import fringe_branches,stage
from compiler.phased_affine_count import fit
from compiler.quadratic_carry_chart import prepare_full_care
from sat_qubo.shared_inverse_leaf import inverse_leaf_fingerprint
from scripts.derive_dyadic_quadratic_gate_lift import BinarySpan
from scripts.polish_streaming_fixed_leaf import atomic_json


def echelon_mod(matrix,p):
    """Finite-field lower bound for the rational rank; full rank is exact."""
    A=np.asarray(matrix,dtype=np.int64)%p
    at=0
    pivots=[]
    for j in range(A.shape[1]):
        ids=np.flatnonzero(A[at:,j])
        if not len(ids):continue
        i=at+int(ids[0]);A[[at,i]]=A[[i,at]]
        A[at]=A[at]*pow(int(A[at,j]),-1,p)%p
        A[at+1:]=(A[at+1:]-A[at+1:,j,None]*A[at,None,:])%p
        at+=1
        pivots.append(j)
    return A[:at],pivots


def bitrows(values,n):
    return np.unpackbits(np.frombuffer(values.to_bytes((n+7)//8,'little'),dtype=np.uint8),
                         bitorder='little')[:n].astype(np.int64)


def run(source,output,seconds,tangent):
    raw=json.loads(source.read_bytes()); point=raw['best']['certificate']
    obj=point['affine_port_lift']; parent=obj['parent']; n=parent['modulus']
    window=[(1,21),(2,21),(1,4,25,30),(2,4,25,30)]
    if output.exists() or not set(window)<=set(map(tuple,obj['spec']['cells'])):
        raise ValueError('fixed verified four-cell window and new output required')
    context=dict(certified_chart(parent),modulus=n)
    B=context['B']; A=prepare_full_care(B); C=A['C']; minor=A['minor_rows']
    a=B[:,1]^B[:,2]; b=B[:,4]^B[:,21]^B[:,25]^B[:,30]
    one=np.concatenate([C*(1-2*t[:,None])-C*(1-2*t[minor])[None,:] for t in (a,b)])
    rank=len(echelon_mod(one,101)[1])
    # If every coefficient divisible by 3 on a designated endpoint
    # quadrant, a row in its mod-3 span cannot have count 1 or 2.
    ansatz=[]
    for u,v in ((0,0),(0,1),(1,0),(1,1)):
        chosen=(a==u)&(b==v)
        M=A['A'][chosen]
        basis,pivots=echelon_mod(M,3)
        other_rows=np.flatnonzero((a==u)&(b!=v)); residual=A['A'][other_rows].copy()
        for j,row in zip(pivots,basis):residual=(residual-residual[:,j,None]*row[None,:])%3
        match=np.flatnonzero(~residual.any(axis=1))
        other=other_rows[match[0]] if len(match) else None
        ansatz.append(dict(endpoint=[u,v],rank_over_F3=len(pivots),
                           ruled_out_by_interior_row=None if other is None else int(other)))
    report=dict(status='running',modulus=point['modulus'],cells=window,
        parent_fingerprint=inverse_leaf_fingerprint(parent),complete_rows=len(B),
        common_anchor_linear_constraints_rank_over_F101=rank,
        common_nonliteral_Boolean_anchor_excluded_by_full_rank=rank==C.shape[1],
        scaled_majority_sum_ansatz=ansatz,tangent_phase=tangent,
        parity_phase_bits_sha_domain='ordered parent zero chart')
    atomic_json(output,report)
    print('WINDOW ALGEBRA',rank,ansatz,flush=True)
    directions=[]
    if tangent:
        width=n.bit_length()-1
        graphs,_=fringe_branches(context,[stage(context,1<<s) for s in range((width+1)//2,width)])
        if len(graphs)!=1:raise ValueError('fixed one-target tangent quotient required')
        g=graphs[0]; affine=BinarySpan(tuple(g['ordinary']))
        D=BinarySpan(tuple(affine.reduce(x)[0] for x in g['columns'][len(g['ordinary']):]))
        directions=[bitrows(x,len(B)) for x,_ in D.basis.values()]
    result=fit(A,a&b,directions,seconds=seconds,centered=not tangent)
    phase=result.pop('phase')
    result['phase_bits_hex']=None if phase is None else hex(pack(phase))
    report.update(status='phased_window_finished',result=result)
    atomic_json(output,report)
    print('WINDOW RESULT',{k:v for k,v in result.items() if k!='phase_bits_hex'},flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--source',type=Path,required=True)
    p.add_argument('--output',type=Path,required=True)
    p.add_argument('--seconds',type=int,default=45)
    p.add_argument('--tangent',action='store_true')
    a=p.parse_args();run(a.source,a.output,a.seconds,a.tangent)
