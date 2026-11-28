#!/usr/bin/env python3
"""Relabel a verified QUBO zero geometry without preserving old operands.

All coefficients remain unchanged. Finite-field affine decoders must send
EVERY source zero to an inverse pair, cover all22 unit pairs and cover zero
on each interface. SAT is independently audited on the entire8192-word cube.
SMT variables/bit-blasting are solver-internal, never physical QUBO bits.
"""
from __future__ import annotations
import argparse
from pathlib import Path
import sys
import time

import numpy as np
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0,str(ROOT))
from sat_qubo.modular_cache import load_modular_cache,_zero_auxiliary_terms,_zero_auxiliary_vector
from scripts.probe_auxiliary_radix_relabel import combined_vector
from scripts.polish_streaming_fixed_leaf import atomic_json,features,score


def partition(case):
    if case in ('control','right'):
        return tuple(range(7)),(*range(7,12),12)
    if case=='left':return (*range(7),12),tuple(range(7,12))
    if case=='swap':return (0,1,2,3,4,5,7),(6,8,9,10,11,12)
    raise ValueError('unknown finite decoder partition')


def probe(case,seconds,centered=False):
    import z3
    started=time.monotonic(); left,right=partition(case)
    entry=load_modular_cache(ROOT/'sat_qubo/data/qubo_mod_n_eq_k_compact_bounded.json')[23,1,False]
    coefficients=combined_vector(entry)
    bits,matrix=features(np.arange(8192,dtype=np.uint64),13)
    energies=matrix@np.asarray(coefficients,dtype=np.int64)
    if np.any(energies<0) or max(map(abs,coefficients))!=2:
        raise AssertionError('source is not a nonnegative maxQ2 polynomial')
    zeros=bits[energies==0]
    weights=[z3.BitVec(f'w{i}',5) for i in range(13)]
    lo,ro=z3.BitVec('lo',5),z3.BitVec('ro',5)
    solver=z3.SolverFor('QF_BV');solver.set(timeout=int(seconds*1000),random_seed=136)
    for index,value in enumerate(weights):
        solver.add(z3.ULT(value,z3.BitVecVal(23,5)))
        if case!='control' or index!=12:
            solver.add(value!=0)
    for value in (lo,ro):solver.add(z3.ULT(value,z3.BitVecVal(23,5)))
    solver.add(weights[left[0]]==1) # lossless reciprocal unit-scaling gauge
    if centered:
        zero_words={sum(int(bit)<<i for i,bit in enumerate(row)) for row in zeros}
        if {word^8191 for word in zero_words}!=zero_words:
            raise AssertionError('centred-decoder reduction requires antipodal zero closure')
        # Let X'=A-X,Y'=B-Y be the decoded complements. For all22 units,
        # XY=X'Y'=1 implies B*X^2-A*B*X+A=0. A quadratic over GF23 cannot
        # have22 distinct roots unless A=B=0. Hence offsets=-sum(weights)/2.
        for side,offset in ((left,lo),(right,ro)):
            total=z3.BitVecVal(0,9)
            for index in side:total+=z3.ZeroExt(4,weights[index])
            residue_sum=z3.URem(total,z3.BitVecVal(23,9))
            negative_half=z3.URem(z3.BitVecVal(23*12,9)-residue_sum*z3.BitVecVal(12,9),z3.BitVecVal(23,9))
            solver.add(offset==z3.Extract(4,0,negative_half))
    def residue(row,side,offset):
        total=z3.ZeroExt(4,offset)
        for index in side:
            if int(row[index]):total+=z3.ZeroExt(4,weights[index])
        return z3.Extract(4,0,z3.URem(total,z3.BitVecVal(23,9)))
    if centered:
        # Signed sums are2*decoded operands. Products therefore equal4.
        # All sums fit9 bits; products of reduced residues fit10 bits.
        def signed_residue(row,side):
            total=z3.BitVecVal(0,9)
            for index in side:
                term=weights[index] if int(row[index]) else z3.BitVecVal(23,5)-weights[index]
                total+=z3.ZeroExt(4,term)
            return z3.Extract(4,0,z3.URem(total,z3.BitVecVal(23,9)))
        half=[row for row in zeros if sum(int(bit)<<i for i,bit in enumerate(row))<4096]
        x=[signed_residue(row,left) for row in half]
        y=[signed_residue(row,right) for row in half]
    else:
        x=[residue(row,left,lo) for row in zeros]
        y=[residue(row,right,ro) for row in zeros]
    for a,b in zip(x,y):
        product=z3.ZeroExt(5,a)*z3.ZeroExt(5,b)
        solver.add(z3.URem(product,z3.BitVecVal(23,10))==(4 if centered else 1))
    for value in range(1,12 if centered else 23):
        solver.add(z3.Or(*(z3.Or(b==value,b==23-value) if centered else b==value for b in y)))
    for side,offset in ((left,lo),(right,ro)):
        # Unit coverage follows from thezero constraints; explicitly also
        # require a word decoding to0, not just an odd/unit interface.
        alternatives=[]
        for word in range(1<<len(side)):
            row=[0]*13
            for i,index in enumerate(side):row[index]=(word>>i)&1
            alternatives.append(residue(row,side,offset)==0)
        solver.add(z3.Or(*alternatives))
    if case=='control':
        for i,value in enumerate((*entry[2],*entry[3],0)):solver.add(weights[i]==value)
        solver.add(lo==0,ro==0)
    result=solver.check()
    report=dict(format='cryptoqubo.free-affine-decoder-labels.v1',case=case,status=str(result),
        modulus=23,target=1,physical_variables=13,left_coordinate_indices=left,
        right_coordinate_indices=right,source_complete_zero_states=len(zeros),
        source_coefficient_score=score(coefficients),source_whole_cube_nonnegative_verified=True,
        old_operand_labels_pinned=case=='control',all_radix_weights_nonzero=case!='control',
        query_bitvector_arithmetic_overflow_free=True,query_upper_sum_bound=22*9,
        scope='all finite-field affine labelings at this fixed partition and complete source zero geometry',
        solver_internal_variables_not_physical=True,uniform_recurrence_proved=False,
        independent_unsat_proof_checked=False)
    report.update(antipodal_centering_enforced=centered,
        centering_proved_from_complete_prime_unit_coverage=centered,
        product_equations=len(x),independent_affine_offsets=0 if centered else 2)
    if result==z3.unknown:report['reason_unknown']=solver.reason_unknown()
    if result==z3.sat:
        model=solver.model(); values=[model.eval(v,model_completion=True).as_long() for v in weights]
        offsets=[model.eval(v,model_completion=True).as_long() for v in (lo,ro)]
        newx=(bits[:,left]@np.asarray([values[i] for i in left],dtype=np.int64)+offsets[0])%23
        newy=(bits[:,right]@np.asarray([values[i] for i in right],dtype=np.int64)+offsets[1])%23
        if np.any(energies<(newx*newy%23!=1).astype(int)):
            raise AssertionError('relabelled whole cube violates modular validity')
        covered=set(zip(map(int,newx[energies==0]),map(int,newy[energies==0])))
        if covered!={(a,pow(a,-1,23)) for a in range(1,23)}:
            raise AssertionError('relabelled source does not cover every inverse pair')
        for side,offset in ((left,offsets[0]),(right,offsets[1])):
            residues={offset}
            for index in side:residues|={(a+values[index])%23 for a in tuple(residues)}
            if residues!=set(range(23)):raise AssertionError('radix interface incomplete')
        permutation=(*left,*right); inverse={old:new for new,old in enumerate(permutation)}
        constant,linear,pairs=_zero_auxiliary_terms(coefficients,13)
        q=tuple(_zero_auxiliary_vector(constant,[linear[i] for i in permutation],
            {tuple(sorted((inverse[a],inverse[b]))):value for (a,b),value in pairs.items()}))
        report.update(left_basis=[values[i] for i in left],right_basis=[values[i] for i in right],
            left_offset=offsets[0],right_offset=offsets[1],coefficients=q,
            auxiliary_bits=1 if case=='control' else 0,existing_variables=13,
            selected_words=[sum(int(row[i])<<j for j,i in enumerate(permutation)) for row in zeros],
            whole_cube_integer_verified=True,complete_semantic_coverage=True,
            full_residue_interfaces_verified=True)
        if case=='control':
            # This diagnostic includes a zero-weight physical auxiliary.
            # Do not expose it as an importable zero-auxiliary SAT leaf.
            report['status']='positive_control_passed'
            report['source_combined_coefficients']=report.pop('coefficients')
            report['existing_variables']=12
    report['seconds']=time.monotonic()-started
    return report


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--case',choices=('control','right','left','swap'),required=True)
    parser.add_argument('--seconds',type=float,default=20)
    parser.add_argument('--centered',action='store_true')
    parser.add_argument('--output',type=Path,required=True)
    args=parser.parse_args()
    if not 0<args.seconds<=120:parser.error('finite time budget required')
    atomic_json(args.output,probe(args.case,args.seconds,args.centered))


if __name__=='__main__':main()
