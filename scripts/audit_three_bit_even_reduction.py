"""Replay fixed odd states and expose the exact remaining two-bit problem."""

import argparse
import json
from pathlib import Path
import sys

ROOT=Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0,str(ROOT))

from compiler.bounded_next_carry_profile import certified_chart
from compiler.three_bit_tangent_module import ZERO8,add8,digit8,even_residual,neg8,planes8
from compiler.two_bit_tangent_module import Mod4Basis,ZERO
from sat_qubo.shared_inverse_leaf import inverse_leaf_fingerprint
from scripts.polish_streaming_fixed_leaf import atomic_json
from scripts.probe_three_bit_tangent_module import replay_decoder
from scripts.probe_three_bit_weighted_rewrite import free_basis,raw_cell,times8


def run(catalog,path,output):
    if output.exists():raise ValueError('new even-reduction report required')
    d=json.loads(catalog.read_bytes());spec=json.loads(path.read_bytes());M=spec['parent_modulus']
    p=next(p for p in d['entries'] if p['modulus']==M and inverse_leaf_fingerprint(p)==spec['parent_fingerprint'])
    C=dict(certified_chart(p),modulus=M);B,L,R=(C[k] for k in ('B','L','R'))
    F,labels,K=free_basis(C);T=planes8(-L*((L*R-1)//M)%8)
    odd=[];even=[]
    for c in spec['coefficients']:
        if c['kind']!='count':continue
        a=raw_cell(B,c['axes'],c['mask'],c['offset']);(odd if c['weight']&1 else even).append(a)
    cols=lambda atoms:[(a[3],0,0) for a in atoms]
    res=even_residual(F,cols(odd),T)
    if res is None:raise AssertionError('the verified odd support cannot match the low bit')
    rhs,coeff,shifts,changes=res
    basis=Mod4Basis()
    for v in [*(v for v,_ in shifts),*changes]:basis.insert(v)
    q,_=basis.quotient();restricted=q(rhs);rank0=basis.ranks()
    for v in cols(even):basis.insert(v[:2])
    rr,w=basis.solve(rhs)
    if rr!=ZERO or w is None:raise AssertionError('existing even support failed')
    def weight(j):return (w[0]>>j&1)+2*(w[1]>>j&1)
    for j,(_,v) in enumerate(shifts):coeff=add8(coeff,times8(v,weight(j)))
    selected=[(a,1+2*weight(len(shifts)+j)) for j,a in enumerate(odd)]
    selected += [(a,2*weight(len(shifts)+len(odd)+j)) for j,a in enumerate(even)]
    check=ZERO8
    for j,v in enumerate(F):check=add8(check,times8(v,digit8(coeff,j)))
    for a,k in selected:check=add8(check,times8((a[3],0,0),k))
    if add8(check,neg8(T))!=ZERO8:raise AssertionError('lifting from the even module lost the full correction')
    witness=[dict(label,weight=k) for j,label in enumerate(labels) if (k:=digit8(coeff,j))]
    witness.extend(dict(kind='count',axes=a,mask=p,offset=o,weight=k) for (a,p,o,_),k in selected if k)
    proof=replay_decoder(C,witness,K)
    result=dict(source=path.as_posix(),parent_modulus=M,child_modulus=8*M,
        parent_fingerprint=spec['parent_fingerprint'],fixed_odd_cells=len(odd),
        original_paid_even_cells=len(even),replayed_paid_even_cells=sum(bool(k) for _,k in selected[len(odd):]),
        available_correction_slots=(51 if M==16384 else 48)-p['variables']-3,
        exact_quotient_ranks=rank0,post_fix_residual_bit_counts=list(map(int.bit_count,restricted)),
        coefficients=witness,decoder_replay=proof,
        scope='exact equivalence conditional on the specified odd-support set, not an optimality claim')
    atomic_json(output,result)
    print({k:v for k,v in result.items() if k!='coefficients'},flush=True)


if __name__=='__main__':
    s=argparse.ArgumentParser(description=__doc__)
    s.add_argument('--catalog',type=Path,required=True)
    s.add_argument('--witness',type=Path,required=True)
    s.add_argument('--output',type=Path,required=True)
    a=s.parse_args();run(a.catalog,a.witness,a.output)
