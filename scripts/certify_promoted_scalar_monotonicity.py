"""Exact GF(2) necessary test for ONE new scalar state in a promoted lift.

For a quadratic graph with scalar output z, E(x,u,1)-E(x,u,0) is affine
in x,u. Its u coefficient is a constant,so all correct output flips along
the independent promoted bit u have one common orientation. The exact carry
derivative d(x) is known. For each phase on u,restrict to rows where the
output flips: carry(x,0) must equal an affine combination of old physical
states there. Gaussian elimination either gives the ENTIRE necessary phase
family,or an integer XOR contradiction. No LP or coefficient bound is used.
Scope:the fixed complete inherited zero chart and half-modulus carry digit,
not all radices or all possible encodings of the next modulus.
"""
from pathlib import Path
import argparse
import json
import sys
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:sys.path.insert(0,str(ROOT))
from scripts.probe_promoted_orbit_parent_band import audited_active_core
from scripts.probe_promoted_orbit_carry_cells import promoted_geometry
from scripts.polish_streaming_fixed_leaf import atomic_json


def affine_system(words,target,variables):
    if len(words)!=len(target):raise ValueError('paired exact equations required')
    basis={}
    for index,(word,t) in enumerate(zip(words,target)):
        if type(word) is not int or not 0<=word<1<<variables or type(t) is not int or t not in (0,1):
            raise ValueError('literal finite Boolean equations required')
        row=1|(word<<1);rhs=t;provenance=1<<index
        while row:
            pivot=row.bit_length()-1
            if pivot not in basis:basis[pivot]=(row,rhs,provenance);break
            b,r,p=basis[pivot];row^=b;rhs^=r;provenance^=p
        if not row and rhs:
            support=tuple(i for i in range(len(words)) if provenance>>i&1)
            return dict(status='exact_affine_phase_contradiction',row_support=support)
    n=variables+1;free=tuple(i for i in range(n) if i not in basis)
    particular=0
    for pivot in sorted(basis):
        row,rhs,_=basis[pivot]
        if rhs^((row&particular).bit_count()&1):particular|=1<<pivot
    kernel=[]
    for f in free:
        vector=1<<f
        for pivot in sorted(basis):
            row,_,_=basis[pivot]
            if (row&vector).bit_count()&1:vector|=1<<pivot
        kernel.append(vector)
    for word,t in zip(words,target):
        row=1|(word<<1)
        if (row&particular).bit_count()%2!=t or any((row&k).bit_count()%2 for k in kernel):
            raise ValueError('exact affine phase family failed replay')
    return dict(status='necessary_affine_phase_family',rank=len(basis),dimension=len(free),
        particular=particular,kernel=tuple(kernel),variable_meaning='bit0=common flip orientation;bit(i+1)=phase on old physical coordinate i')


def profile(base):
    g=promoted_geometry(base);n=base['width'];old=tuple(base['selected']);cases=[]
    zero=tuple(int(g['carry']>>(2*j)&1) for j in range(len(old)))
    derivative=tuple(int((g['carry']>>(2*j)&1)^(g['carry']>>(2*j+1)&1)) for j in range(len(old)))
    for phase_u in (0,1):
        rows=tuple(i for i,d in enumerate(derivative) if d^phase_u)
        result=affine_system(tuple(int(old[i]) for i in rows),tuple(zero[i] for i in rows),n)
        if result['status']=='exact_affine_phase_contradiction':
            support=tuple(rows[i] for i in result['row_support']);result['old_zero_row_support']=support
            word=0;bit=0
            for i in support:word^=1|(int(old[i])<<1);bit^=zero[i]
            if word or bit!=1 or any(not (derivative[i]^phase_u) for i in support):
                raise ValueError('independent XOR contradiction replay failed')
            result.update(XOR_of_affine_rows=word,XOR_of_required_carry_bits=bit)
        cases.append(dict(promoted_input_phase=phase_u,flipping_rows=len(rows),**result))
    return dict(format='cryptoqubo.exact-promoted-scalar-monotonicity.v1',modulus=g['modulus'],
        parent_modulus=base['modulus'],old_core_variables=n,old_zero_rows=len(old),cases=cases,
        fixed_inherited_chart_one_new_half_digit_excluded=all(c['status']=='exact_affine_phase_contradiction' for c in cases),
        global_or_other_radix_lower_bound_claimed=False,public_catalog_mutated=False,
        uniform_linear_compiler_proved=False)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--source',type=Path,required=True)
    p.add_argument('--output',type=Path,required=True);a=p.parse_args()
    source=json.loads(a.source.read_text())['source'];base=audited_active_core(source)
    result=dict(profile(base),source=source);atomic_json(a.output,result)
    print({k:result[k] for k in ('modulus','fixed_inherited_chart_one_new_half_digit_excluded','cases')})
