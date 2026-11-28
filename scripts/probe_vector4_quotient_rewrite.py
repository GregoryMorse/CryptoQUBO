#!/usr/bin/env python3
"""Try verified four-input vector cells in the finite4096 parity quotient.

Input permutations and complements are instantiated through exact Boolean
substitution, never assumed to preserve a coefficient bound. Candidate truth
classes are reduced modulo the already exposed coordinates. A bounded scan
does not retain a million-column dictionary or allocate a Boolean cube.
"""
from __future__ import annotations
import argparse
import itertools
import json
from pathlib import Path
import sys
import time

ROOT=Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0,str(ROOT))
from compiler.atom_qubo import evaluate_qubo
from scripts.probe_majority_quotient_rewrite import gf2_basis,reduce_column
from scripts.probe_reused_output_quotient import reused_scalar_dictionary
from scripts.polish_streaming_fixed_leaf import atomic_json
from sat_qubo.majority_radix_qubo import direct_power_two_majority_dag_qubo_r12_auxfree

NONLINEAR=tuple(word for word in range(16) if word.bit_count()>=2)


def anf4(values):
    result=list(values)
    for bit in range(4):
        for word in range(16):
            if word&(1<<bit):
                result[word]^=result[word^(1<<bit)]
    return result


def verified_templates():
    data=json.loads((ROOT/'sat_qubo/data/qubo_vector4x2_coupled_gadgets.json').read_text())
    templates={}
    for record in data['cells']:
        truth=record['truth_words']; q=record['coefficient_vector']
        if len(truth)!=16 or len(q)!=22:
            raise ValueError('four-input/two-output integer cell required')
        for raw in range(16):
            for outputs in range(4):
                bits=tuple((raw>>i)&1 for i in range(4))+tuple((outputs>>i)&1 for i in range(2))
                energy=evaluate_qubo(q,bits)
                if energy<(0 if outputs==truth[raw] else 1) or (outputs==truth[raw] and energy):
                    raise AssertionError('complete64-row integer cell audit failed')
        for permutation in itertools.permutations(range(4)):
            for complement in range(16):
                values=[]
                for word in range(16):
                    original=sum((((word>>permutation[i])&1)^((complement>>i)&1))<<i for i in range(4))
                    values.append(truth[original].bit_count()%2)
                formula=anf4(values)
                key=sum(formula[word]<<i for i,word in enumerate(NONLINEAR))
                if key:
                    templates.setdefault(key,dict(cell=record,input_permutation=permutation,
                        input_complement_mask=complement,formula=formula))
    return templates,len(data['cells'])


def monomial_columns(signals,full):
    result=[full]*16
    for word in range(1,16):
        bit=(word&-word).bit_length()-1
        result[word]=result[word^(1<<bit)]&signals[bit]
    return result


def probe(seconds=30):
    started=time.monotonic(); templates,source_cells=verified_templates()
    problem,source=direct_power_two_majority_dag_qubo_r12_auxfree()
    rows=[word for _semantic,word,_aux in source.zero_witnesses]
    original=[sum(row[index]<<i for i,row in enumerate(rows)) for index in range(24)]
    cols=original[:20]; full=(1<<len(rows))-1
    pivots=gf2_basis([*cols,full]); target=original[20]^original[21]^original[22]^original[23]
    remainder,_=reduce_column(target,pivots)
    scalar,_old,_matches=reused_scalar_dictionary(cols,full,pivots)
    tested=0; winner=None; timeout=False
    for nodes in itertools.combinations(range(20),4):
        if time.monotonic()-started>seconds:
            timeout=True; break
        monomials=monomial_columns([cols[i] for i in nodes],full)
        quotients=[reduce_column(monomials[word],pivots)[0] for word in NONLINEAR]
        for key,template in templates.items():
            residual=0
            for i,monomial in enumerate(quotients):
                if key>>i&1:
                    residual^=monomial
            tested+=1
            extra=None if residual==remainder else scalar.get(residual^remainder)
            if residual!=remainder and extra is None:
                continue
            formula=template['formula']; column=0
            for word in range(16):
                if formula[word]:
                    column^=monomials[word]
            winner=(nodes,template,column,extra); break
        if winner:
            break
    report=dict(format='cryptoqubo.vector4-order-two-quotient-rewrite.v1',modulus=4096,target=1,
        verified_source_cells=source_cells,vector_parity_nonlinear_templates=len(templates),
        scalar_quotient_classes=len(scalar),template_placements_tested=tested,
        maximum_new_output_cost=3,local_integer_cell_rows=64,complete_source_semantics=2048,
        search_exhausted=not timeout and winner is None,uniform_recurrence_proved=False,
        scope='fixed r12 chart; verified4-input/two-output cell with all input permutations/complements and optional reused scalar cell')
    if winner is None:
        report['status']='unknown_time_limit' if timeout else 'no_rewrite_in_stated_vector4_family'
    else:
        nodes,template,column,extra=winner
        combined=target^column
        if extra:
            combined^=extra['column']
        residual,mask=reduce_column(combined,pivots)
        if residual:
            raise AssertionError('vector4 rewrite residue is nonzero')
        outputs=2+int(extra is not None)
        left=tuple((problem.left_basis[i]+2048*((mask>>i)&1))%4096 for i in range(20))+(2048,)*outputs
        lo=(1+2048*((mask>>20)&1))%4096
        newrows=[]; semantics=set()
        permutation=template['input_permutation']; complement=template['input_complement_mask']
        for row in rows:
            raw=sum((row[nodes[permutation[i]]]^((complement>>i)&1))<<i for i in range(4))
            code=template['cell']['truth_words'][raw]
            new=(code&1,(code>>1)&1)
            if extra:
                index=len(newrows); new+=((extra['column']>>index)&1,)
            word=(*row[:20],*new,*row[24:])
            x=(lo+sum(w*b for w,b in zip(left,word)))%4096
            y=(1+sum(w*b for w,b in zip(problem.right_basis,word[len(left):])))%4096
            if x*y%4096!=1:
                raise AssertionError('vector4 chart loses a unit inverse')
            semantics.add((x,y)); newrows.append(word)
        if semantics!={(a,pow(a,-1,4096)) for a in range(1,4096,2)}:
            raise AssertionError('vector4 chart incomplete')
        report.update(status='exact_decoder_rewrite',left_basis=left,left_offset=lo,
            right_basis=problem.right_basis,right_offset=1,new_affine_variables=31+outputs,
            vector_cell_inputs=tuple(nodes[i] for i in permutation),
            vector_cell_input_complement_mask=complement,vector_cell=template['cell'],
            scalar_cell=None if extra is None else {k:v for k,v in extra.items() if k!='column'},
            parity_weight_adjustment_mask=mask,
            selected_words=[sum(b<<i for i,b in enumerate(row)) for row in newrows],
            all_unit_semantics_verified=True,coefficient_polynomial_constructed=False)
    report['seconds']=time.monotonic()-started
    return report


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output',type=Path,required=True)
    parser.add_argument('--seconds',type=float,default=30)
    args=parser.parse_args()
    if not 0<args.seconds<=120:
        parser.error('finite probe limit must be in(0,120] seconds')
    atomic_json(args.output,probe(args.seconds))


if __name__=='__main__':
    main()
