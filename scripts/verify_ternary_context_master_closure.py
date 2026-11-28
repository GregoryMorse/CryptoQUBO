#!/usr/bin/env python3
"""Independently check exact row proofs and the finite field closure in Z3.

This uses integer/modular arithmetic only. The claim concerns the specified
fixed-prefix/one-new-port contextual grammar, NOT arbitrary243 leaves or a
global variable lower bound. A timeout remains unknown. Portable SMT2 is
saved so the master conclusion can be independently reproduced.
"""
from __future__ import annotations
import argparse
import json
from pathlib import Path
import sys
import time

ROOT=Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:sys.path.insert(0,str(ROOT))
from scripts.search_ternary_context_product_cell import prefix_table,conditional_table,verify_conditional_farkas
from scripts.polish_streaming_fixed_leaf import atomic_json


def verify_closure(source,output,seconds=15):
    import z3
    if not 0<seconds<=30:raise ValueError('bounded independent verifier required')
    began=time.monotonic();record=json.loads(source.read_text(encoding='utf-8'))
    cuts=[]
    for trial in record['trials']:
        proof=trial.get('exact_row_contradiction')
        if proof is None:continue
        _bits,matrix,valid,_groups=conditional_table(trial['decoder'])
        if not verify_conditional_farkas(proof,matrix,~valid,trial['selected_rows']):
            raise AssertionError('portable row contradiction failed exact independent verification')
        cuts.append(proof)
    if not cuts:raise ValueError('closure verification requires exact cross-label cuts')
    inputs,target,groups=prefix_table();solver=z3.Solver();solver.set(timeout=int(seconds*1000))
    labels=[z3.Int(f'label_{i}') for i in range(13)]
    chosen=[z3.Bool(f'choose_{i}') for i in range(len(inputs))]
    outputs=[z3.Bool(f'output_{i}') for i in range(len(inputs))]
    for label in labels:solver.add(label>=0,label<=2)
    solver.add(labels[11]<=1,labels[12]>=1)
    affine=[labels[0]+z3.Sum([int(v)*label for v,label in zip(row,labels[1:])]) for row in inputs]
    for group in groups:solver.add(z3.PbEq([(chosen[i],1) for i in group],1))
    for i in range(len(inputs)):
        solver.add(z3.Implies(chosen[i],(affine[i]+z3.If(outputs[i],1,0)-int(target[i]))%3==0))
    for proof in cuts:
        support=[]
        for row,_weight in proof['zero_weights']:
            i=row//2;support.extend((chosen[i],outputs[i] if row&1 else z3.Not(outputs[i])))
        required=[]
        for row,_weight in proof['inequality_weights']:
            i=row//2;required.append((affine[i]+(row&1)-int(target[i]))%3==0)
        solver.add(z3.Implies(z3.And(*support),z3.And(*required)))
    # Generated verification artifact, not a hand-edited source file.
    smt_path=output.with_suffix('.smt2');smt_path.parent.mkdir(parents=True,exist_ok=True)
    smt_path.write_text(solver.to_smt2(),encoding='utf-8',newline='\n')
    result=solver.check()
    report=dict(format='cryptoqubo.exact-context-field-closure.v1',status=str(result),
        verified_exact_row_proofs=len(cuts),independent_backend='Z3 integer and modular arithmetic',
        smt2_file=str(smt_path),source_file=str(source),integer_field_labels=13,
        semantic_shared_trit_groups=54,scope=record['scope'],
        global_modulus_infeasibility_proved=False,uniform_linear_recurrence_proved=False,
        seconds=time.monotonic()-began)
    if result==z3.unknown:report['reason_unknown']=solver.reason_unknown()
    atomic_json(output,report);return report


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--source',type=Path,required=True)
    p.add_argument('--output',type=Path,required=True);p.add_argument('--seconds',type=float,default=15)
    a=p.parse_args();r=verify_closure(a.source,a.output,a.seconds)
    print({key:r[key] for key in ('status','verified_exact_row_proofs','seconds')})
