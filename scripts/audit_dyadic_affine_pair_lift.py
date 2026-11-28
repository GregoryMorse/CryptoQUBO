#!/usr/bin/env python3
"""Exact two-high-port lift criterion, with independently checkable XOR witnesses.

For old X*Y=1 modulo M=2**r, high digit corrections satisfy
  ((X*Y-1)//M) mod2 = d0 + sum(di*zi) mod2.
Appending equal ports of weight M then covers both next-bit inverse lifts.
Failure is certified by source ZERO rows whose affine-feature XOR is zero
but whose carry XOR is one. This excludes only preserving this polynomial
and congruent labels; it does not exclude changed state charts or QUBOs.
"""
import argparse
import json
from pathlib import Path
import sys

ROOT=Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:sys.path.insert(0,str(ROOT))
from sat_qubo.modular_cache import load_modular_cache,_zero_auxiliary_terms,_zero_auxiliary_vector
from sat_qubo.modular_qubo import qubo_energy
from scripts.polish_streaming_fixed_leaf import atomic_json
from scripts.verify_affine_streaming_leaf import verify_affine_leaf


def binary_solve_with_trace(rows,values,columns):
    """Return a particular solution or exact original-row contradiction."""
    coefficient_mask=(1<<columns)-1;pivots={}
    for index,(row,value) in enumerate(zip(rows,values)):
        equation=int(row)|(int(value)<<columns);trace=1<<index
        while equation&coefficient_mask:
            pivot=(equation&coefficient_mask).bit_length()-1
            if pivot not in pivots:
                pivots[pivot]=(equation,trace);break
            previous,previous_trace=pivots[pivot];equation^=previous;trace^=previous_trace
        else:
            if equation>>columns&1:
                indices=[i for i in range(len(rows)) if trace>>i&1]
                total=0;rhs=0
                for i in indices:total^=int(rows[i]);rhs^=int(values[i])
                if total or rhs!=1:raise AssertionError('binary contradiction identity failed')
                return None,indices
    solution=0
    for pivot,(equation,_trace) in sorted(pivots.items()):
        rhs=(equation>>columns)&1
        if ((equation&solution).bit_count()&1)^rhs:solution|=1<<pivot
    if any((int(row)&solution).bit_count()%2!=int(value) for row,value in zip(rows,values)):
        raise AssertionError('binary solution identity failed')
    return solution,None


def audit(record,*,verify_positive_cube=True):
    if record.get('auxiliary_bits',0):raise ValueError('aux-free source required')
    m=record['modulus'];L=record['left_basis'];R=record['right_basis'];n=len(L)+len(R)
    if m<2 or m&(m-1) or record.get('target',1)!=1:raise ValueError('finite dyadic unit source required')
    rows=[tuple(w[1]) for w in record['zero_witnesses']]
    packed=[];carries=[];details=[]
    for b in rows:
        if len(b)!=n or any(value not in (0,1) for value in b):raise ValueError('source bit row invalid')
        x=record.get('left_offset',0)+sum(w*t for w,t in zip(L,b))
        y=record.get('right_offset',0)+sum(w*t for w,t in zip(R,b[len(L):]))
        if qubo_energy(record['coefficients'],b,())!=0 or (x*y-1)%m:
            raise ValueError('source row is not an exact unit zero')
        carry=((x*y-1)//m)&1
        packed.append(sum(v<<i for i,v in enumerate(b))|(1<<n));carries.append(carry)
        details.append(dict(bits=b,integer_X=x,integer_Y=y,carry=carry))
    solution,contradiction=binary_solve_with_trace(packed,carries,n+1)
    result=dict(format='cryptoqubo.dyadic-affine-pair-lift.v1',source_modulus=m,modulus=2*m,
        source_variables=n,target_variables=n+2,source_maxQ=max(map(abs,record['coefficients'])),
        source_zero_rows_checked=len(rows),coefficient_solver_used=False,
        scope='fixed source polynomial, congruent old labels, equal new high ports; no different-chart lower bound')
    if contradiction is not None:
        result.update(status='exact_no_affine_equal_high_port_lift',
            contradiction_indices=contradiction,contradiction_rows=[details[i] for i in contradiction],
            affine_feature_xor=0,carry_xor=1)
        return result
    updated=[(w+m*((solution>>i)&1))%(2*m) for i,w in enumerate((*L,*R))]
    lo=(record.get('left_offset',0)+m*((solution>>n)&1))%(2*m)
    ro=record.get('right_offset',0)%(2*m)
    c,linear,pairs=_zero_auxiliary_terms(record['coefficients'],n)
    positions=[i if i<len(L) else i+1 for i in range(n)]
    new_linear=[0]*(n+2)
    for i,v in enumerate(linear):new_linear[positions[i]]=v
    a=len(L);b=n+1;new_linear[a]=new_linear[b]=1
    new_pairs={(positions[i],positions[j]):v for (i,j),v in pairs.items()};new_pairs[a,b]=-2
    q=_zero_auxiliary_vector(c,new_linear,new_pairs)
    leaf=dict(status='sat',mode='product',modulus=2*m,target=1,left_offset=lo,right_offset=ro,
        left_basis=[*updated[:len(L)],m],right_basis=[*updated[len(L):],m],
        coefficients=q,auxiliary_bits=0,existing_variables=n+2,max_abs_coefficient=max(map(abs,q)),
        construction='exact congruent-label binary lift plus one independent equality edge')
    if verify_positive_cube:
        if n+2>20:raise ValueError('positive full-cube audit capped at20 variables')
        leaf['verification']=verify_affine_leaf(leaf)
    result.update(status='sat',high_digit_solution=solution,certificate=leaf)
    return result


def legacy_record(modulus):
    entry=load_modular_cache(ROOT/'sat_qubo/data/qubo_mod_n_eq_k.json')[modulus,1,False]
    l=entry[0];r=entry[1]
    return dict(modulus=modulus,target=1,left_basis=entry[2],right_basis=entry[3],
        coefficients=entry[6],auxiliary_bits=len(entry[7]),zero_witnesses=[
            ((),tuple(a>>i&1 for i in range(l))+tuple(b>>i&1 for i in range(r)),())
            for a,b,_ in entry[5]])


def main():
    parser=argparse.ArgumentParser(description=__doc__);parser.add_argument('--output',type=Path,required=True)
    args=parser.parse_args();results=[]
    for m in (2,4,8,16,32,64):
        result=audit(legacy_record(m));result['source']='production-cache';results.append(result)
    for filename in ('qubo_mod_n_eq_k_affine_dyadic.json','qubo_mod_n_eq_k_affine_dyadic_maxQ2.json'):
        for record in json.loads((ROOT/'sat_qubo/data'/filename).read_text())['entries']:
            if record['auxiliary_bits']:continue
            result=audit(record);result['source']=filename;results.append(result)
    atomic_json(args.output,dict(format='cryptoqubo.dyadic-affine-pair-lift-census.v1',records=results,
        uniform_recurrence_proved=False,negative_scope='only congruent labels on the given source geometry'))


if __name__=='__main__':main()
