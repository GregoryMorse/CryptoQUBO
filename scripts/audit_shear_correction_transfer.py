"""Compare an exact three-bit correction module before and after a verified shear."""

import argparse
import json
from pathlib import Path
import sys

import numpy as np

ROOT=Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:sys.path.insert(0,str(ROOT))

from compiler.affine_inverse_recode import verify as verify_recode
from compiler.bounded_next_carry_profile import certified_chart
from compiler.three_bit_tangent_module import Mod8Basis,ZERO8,add8,digit8,neg8,planes8
from sat_qubo.shared_inverse_leaf import inverse_leaf_fingerprint
from scripts.polish_streaming_fixed_leaf import atomic_json
from scripts.probe_three_bit_tangent_module import replay_decoder
from scripts.probe_three_bit_weighted_rewrite import free_basis,raw_cell,times8


def module(columns):
    F=Mod8Basis()
    for c in columns:F.insert(c)
    return F


def run(a):
    if a.output.exists():raise ValueError('fresh shear transfer evidence required')
    family=json.loads(a.recoded.read_bytes());dest=family['entries'][a.index];p=dest['affine_port_lift']['parent']
    raw=json.loads(a.source.read_bytes());old=raw.get('best',raw);m=dest['modulus'];n=dest['variables']
    old_fp=inverse_leaf_fingerprint(p);new_fp=inverse_leaf_fingerprint(dest)
    if old['parent_fingerprint']!=old_fp:raise ValueError('transfer source changed base chart')
    verify_recode(dest);A,C=(dict(certified_chart(q),modulus=m) for q in (p,dest))
    if not np.array_equal(A['B'],C['B']):raise ValueError('shear changed Boolean care vectors')
    # Same row order means raw functions can be compared without a
    # permutation or an assumption about a copied carry solution.
    ga,la,ka=free_basis(A);gc,lc,kc=free_basis(C);G,H=(module(s) for s in (ga,gc))
    a_to_c=sum(H.solve(v)[0]!=ZERO8 for v in ga);c_to_a=sum(G.solve(v)[0]!=ZERO8 for v in gc)
    roots=[planes8(-s['L']*((s['L']*s['R']-1)//m)%8) for s in (A,C)]
    units=[k for k in (1,3,5,7) if H.solve(add8(roots[1],neg8(times8(roots[0],k))))[0]==ZERO8]
    counts=[x for x in old['coefficients'] if x['kind']=='count'];readout=[raw_cell(C['B'],x['axes'],x['mask'],x['offset']) for x in counts]
    t=module((*gc,*((x[-1],0,0) for x in readout)));r,w=t.solve(roots[1]);transferred=None
    if r==ZERO8:
        labels=[*lc,*(dict(axes=x['axes'],mask=x['mask'],offset=x['offset'],kind='count') for x in counts)]
        coeff=[dict(q,weight=k) for j,q in enumerate(labels) if (k:=digit8(w,j))]
        replay=replay_decoder(C,coeff,kc)
        transferred=dict(parent_modulus=m,parent_fingerprint=new_fp,child_modulus=8*m,
            constructed_variable_count=n+3+sum(v['kind']=='count' for v in coeff),coefficients=coeff,decoder_replay=replay)
    report=dict(status='finished',parent_modulus=m,source_fingerprint=old_fp,destination_fingerprint=new_fp,
        equal_free_modules=a_to_c==c_to_a==0,source_free_generators_outside=a_to_c,destination_free_generators_outside=c_to_a,
        source_free_ranks=G.ranks(),destination_free_ranks=H.ranks(),mod8_units_matching_target=units,
        preserves_every_common_grammar_support=a_to_c==c_to_a==0 and bool(units),
        source_count_cells=len(counts),transferred=transferred)
    atomic_json(a.output,report)
    print({k:v for k,v in report.items() if k!='transferred'},None if transferred is None else transferred['constructed_variable_count'],flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--recoded',type=Path,required=True);p.add_argument('--source',type=Path,required=True)
    p.add_argument('--output',type=Path,required=True);p.add_argument('--index',type=int,default=0);run(p.parse_args())
