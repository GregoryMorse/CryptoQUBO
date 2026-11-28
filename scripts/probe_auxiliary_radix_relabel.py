#!/usr/bin/env python3
"""Exact auxiliary-to-radix relabeling test on EVERY zero of a small leaf.

We preserve decoded operands, not just a chosen transversal. The coefficient
polynomial is unchanged. A modular linear zero relation can absorb a physical
auxiliary into a genuine affine radix. Absence of that relation is only a
negative for this fixed labeling and side partition, not for all radices.
"""
from __future__ import annotations

import argparse
import itertools
import math
from pathlib import Path
import sys

import numpy as np

ROOT=Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0,str(ROOT))
from sat_qubo.modular_cache import load_modular_cache
from sat_qubo.modular_qubo import _assemble_coefficients,qubo_energy
from scripts.polish_streaming_fixed_leaf import atomic_json,features,score,side_residues


def nullspace_mod_prime(rows,prime):
    """Exact reduced-row kernel over GF(prime), including an affine column."""
    if prime<2 or any(prime%i==0 for i in range(2,math.isqrt(prime)+1)):
        raise ValueError('prime field required')
    width=len(rows[0]); pivots={}
    for values in rows:
        row=[int(value)%prime for value in values]
        for column,basis in sorted(pivots.items()):
            multiplier=row[column]
            if multiplier:
                row=[(a-multiplier*b)%prime for a,b in zip(row,basis)]
        if not any(row):
            continue
        column=next(i for i,value in enumerate(row) if value)
        inverse=pow(row[column],-1,prime)
        row=[value*inverse%prime for value in row]
        for old,basis in tuple(pivots.items()):
            multiplier=basis[column]
            if multiplier:
                pivots[old]=[(a-multiplier*b)%prime for a,b in zip(basis,row)]
        pivots[column]=row
    kernel=[]
    for column in range(width):
        if column in pivots:
            continue
        vector=[0]*width; vector[column]=1
        for pivot,row in pivots.items():
            vector[pivot]=-row[column]%prime
        if any(sum(int(a)*b for a,b in zip(row,vector))%prime for row in rows):
            raise AssertionError('exact modular kernel check failed')
        kernel.append(vector)
    return len(pivots),kernel


def combined_vector(entry):
    n=len(entry[2])+len(entry[3]); s=len(entry[7])
    if s!=1:
        raise ValueError('one source auxiliary required')
    q=tuple(map(int,entry[6])); linear=[*q[:n],0]; pairs={}; index=n
    for a,b in itertools.combinations(range(n),2):
        pairs[a,b]=q[index]; index+=1
    for a in range(n):
        pairs[a,n]=q[index]; index+=1
    linear[n]=q[index]; index+=1
    if index!=len(q)-1:
        raise AssertionError('source coefficient feature order mismatch')
    converted=_assemble_coefficients(n+1,0,linear,pairs,q[-1])
    for support in [(),*((i,) for i in range(n+1)),*itertools.combinations(range(n+1),2)]:
        bits=tuple(int(i in support) for i in range(n+1))
        if qubo_energy(converted,bits)!=qubo_energy(q,bits[:n],bits[n:]):
            raise AssertionError('source whole-polynomial conversion mismatch')
    return converted


def probe(prime=23):
    entry=load_modular_cache(ROOT/'sat_qubo/data/qubo_mod_n_eq_k_compact_bounded.json')[prime,1,False]
    n=len(entry[2])+len(entry[3]); width=n+1; split=len(entry[2])
    if width>15:
        raise ValueError('whole source cube capped at15 variables')
    q=combined_vector(entry)
    words=np.arange(1<<width,dtype=np.uint64); bits,matrix=features(words,width)
    energies=matrix@np.asarray(q,dtype=np.int64)
    if np.any(energies<0):
        raise AssertionError('source has negative energy')
    zero=bits[energies==0]
    x=zero[:,:split]@np.asarray(entry[2],dtype=np.int64)%prime
    y=zero[:,split:n]@np.asarray(entry[3],dtype=np.int64)%prime
    expected={(a,pow(a,-1,prime)) for a in range(1,prime)}
    if set(zip(map(int,x),map(int,y)))!=expected or np.any(x*y%prime!=1):
        raise AssertionError('complete source zero semantics failed')
    report=dict(format='cryptoqubo.exact-auxiliary-radix-relabel.v1',modulus=prime,
        target=1,source_variables=width,source_auxiliaries=1,source_score=score(q),
        source_full_cube_rows=len(bits),source_complete_zero_states=len(zero),
        source_cube_integer_verified=True,physical_auxiliary_added=False,
        scope='fixed source polynomial, original operand labels and side partition; all source zeros',
        candidates=[],side_diagnostics=[],uniform_recurrence_proved=False)
    for side,columns,weights in [('left',list(range(split)),entry[2]),
                                ('right',list(range(split,n)),entry[3])]:
        rows=np.column_stack((zero[:,columns],zero[:,n],np.ones(len(zero),dtype=np.int8)))
        rank,kernel=nullspace_mod_prime(rows,prime)
        solutions=[vector for vector in kernel if vector[-2]]
        report['side_diagnostics'].append(dict(side=side,columns=len(columns)+2,
            rank=rank,nullity=len(kernel),auxiliary_absorbing_relations=solutions))
        if not solutions:
            continue
        vector=solutions[0]
        updated=tuple((int(w)+v)%prime for w,v in zip(weights,vector[:-2]))+(vector[-2],)
        offset=vector[-1]
        left=updated if side=='left' else tuple(entry[2])
        right=updated if side=='right' else tuple(entry[3])
        lo=offset if side=='left' else 0; ro=offset if side=='right' else 0
        permutation=(*range(split),n,*range(split,n)) if side=='left' else tuple(range(width))
        reordered=bits[:,permutation]
        newx=(lo+reordered[:,:len(left)]@np.asarray(left,dtype=np.int64))%prime
        newy=(ro+reordered[:,len(left):]@np.asarray(right,dtype=np.int64))%prime
        if np.any((newx[energies==0]!=x)|(newy[energies==0]!=y)):
            raise AssertionError('radix relabeling did not preserve ALL zero operands')
        if np.any(energies<(newx*newy%prime!=1).astype(int)):
            raise AssertionError('whole relabeled cube failed exact gap audit')
        full=all(set(map(int,(o+side_residues(b,prime))%prime))==set(range(prime))
                 for o,b in ((lo,left),(ro,right)))
        report['candidates'].append(dict(status='sat',left_basis=left,right_basis=right,
            left_offset=lo,right_offset=ro,auxiliary_bits=0,existing_variables=width,
            permutation=permutation,source_combined_coefficients=q,
            all_zero_semantics_preserved=True,whole_cube_integer_verified=True,
            full_residue_interfaces_verified=full,modular_null_relation=vector))
    report['status']='sat' if report['candidates'] else 'no_preserving_linear_relabel'
    return report


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output',type=Path,required=True)
    args=parser.parse_args()
    atomic_json(args.output,probe())


if __name__=='__main__':
    main()
