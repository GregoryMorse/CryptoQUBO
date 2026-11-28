"""Audit the four-cell rank-two window of the 51-bit dyadic fallback."""
import argparse
import json
from pathlib import Path
import sys

import numpy as np

ROOT=Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:sys.path.insert(0,str(ROOT))
from compiler.bounded_next_carry_profile import certified_chart
from compiler.current_care_technology import pack
from compiler.dyadic_tangent_lift import cell_column,verify
from compiler.quadratic_carry_chart import prepare_full_care
from scripts.polish_streaming_fixed_leaf import atomic_json
from scripts.publish_verified_tangent_lift import independent_zeros


def run(source,output):
    cand=json.loads(source.read_bytes())['best']['certificate']
    recipe=cand['affine_port_lift']
    chosen=((1,21),(2,21),(1,4,25,30),(2,4,25,30))
    if not set(chosen)<=set(map(tuple,recipe['spec']['cells'])) or output.exists():
        raise ValueError('expected the nominated four-cell window and a new report')
    proof=verify(cand); independent_zeros(cand,proof['all_zero_words'])
    parent=recipe['parent']; C=certified_chart(parent); B=C['B']
    physical=[(1<<len(B))-1,*map(pack,B.T)]
    expected=0
    for cell in chosen:expected^=cell_column(cell,physical)
    a=B[:,1]^B[:,2]; b=B[:,4]^B[:,21]^B[:,25]^B[:,30]; high=a&b
    if pack(high)!=expected:raise AssertionError('biclique factorization failed care replay')
    A=prepare_full_care(B); D=A['denominator']; cache={}
    def form(bits):
        key=tuple(bits.tolist()) if (np.any(bits<0) or np.any(bits>1)) else pack(bits)
        if key not in cache:
            u=A['numerator']@bits[A['minor_rows']]
            cache[key]=(list(map(int,u//D)) if not np.any(u%D) and np.array_equal(A['A']@u,D*bits)
                        else None)
        return cache[key]
    individual=[form(v) for v in (a,b,a^b)]
    sum_forms={f'{i},{j}':form((a^i)+(b^j)) for i in (0,1) for j in (0,1)}
    anchors=[]
    for i,z in enumerate([np.zeros(len(B),dtype=np.int64),*B.T],-1):
        x,y=form(z^a),form(z^b)
        if x is not None and y is not None:anchors.append(dict(literal=i,x=x,y=y))
    words=set(C['zeros']); mask=(1<<B.shape[1])-1
    antipodal=all((w^mask) in words for w in words)
    even=(2%2==0 and 4%2==0)
    both_values=bool(np.min(high)==0 and np.max(high)==1)
    # If the desired high bit is even and nonconstant on antipodes, a
    # count S in [0,3] would need S(x)+S(~x) both <=2 and >=4. That
    # sum is constant for an affine S; adding an odd affine phase can
    # escape this obstruction, and still needs independent synthesis.
    result=dict(status='exact_four_cell_biclique_window',
        modulus=cand['modulus'],candidate_variables=cand['variables'],
        verified_inverse_pairs=proof['unit_pairs'],complete_parent_rows=len(B),
        cells=chosen,parity_supports=[[1,2],[4,21,25,30]],minor_denominator=D,
        tested_factor_and_sum_readouts=individual,signed_sum_readouts=sum_forms,
        checked_literal_or_constant_anchors=B.shape[1]+1,valid_anchors=anchors,
        exact_antipodal_chart=antipodal,product_even_under_complement=even,
        product_nonconstant=both_values,one_affine_count_with_no_phase_is_excluded=antipodal and even and both_values,
        nonliteral_anchors_and_odd_phase_count_remain_untested=True)
    atomic_json(output,result)
    print(json.dumps(result),flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--source',type=Path,required=True)
    p.add_argument('--output',type=Path,required=True)
    args=p.parse_args();run(args.source,args.output)
