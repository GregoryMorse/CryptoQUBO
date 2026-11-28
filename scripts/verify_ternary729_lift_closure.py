#!/usr/bin/env python3
"""Independent INTEGER/modular replay of a fixed-parent729 field closure."""
import argparse
import json
from pathlib import Path
import sys
import time

ROOT=Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:sys.path.insert(0,str(ROOT))
from scripts.search_ternary729_joint_lift_cell import prefix_table,conditional_geometry
from scripts.search_ternary_merged_weighted_cell import cut_support,verify_moment_identity
from scripts.polish_streaming_fixed_leaf import atomic_json


def verify(source,output,seconds=15):
    import z3
    if not 0<seconds<=30:raise ValueError('bounded exact closure replay required')
    began=time.monotonic();record=json.loads(source.read_text());ports=record['outputs'];stride=1<<ports
    _inputs,target,features,groups=prefix_table();_bits,matrix,_groups=conditional_geometry(ports)
    solver=z3.Solver();solver.set(timeout=int(seconds*1000));labels=[z3.Int(f'label_{i}') for i in range(15)]
    zeros=[z3.Bool(f'zero_{i}') for i in range(len(matrix))]
    for label in labels:solver.add(label>=0,label<=2)
    if record['seed_only']:solver.add(*[label==0 for label in labels])
    affine=[z3.Sum([int(v)*label for v,label in zip(row,labels)]) for row in features]
    for row in range(len(matrix)):
        i,code=divmod(row,stride)
        solver.add(z3.Implies(zeros[row],(affine[i]+code.bit_count()-int(target[i]))%3==0))
    for group in groups:solver.add(z3.Or(*[zeros[stride*i+code] for i in group for code in range(stride)]))
    for proof in record['geometry_cuts']:
        if not verify_moment_identity(proof,matrix):raise AssertionError('portable zero implication is not exact')
        positive,support=cut_support(proof)
        solver.add(z3.Implies(z3.And(*[zeros[row] for row in support]),z3.And(*[zeros[row] for row in positive])))
    smt=output.with_suffix('.smt2');smt.parent.mkdir(parents=True,exist_ok=True)
    smt.write_text(solver.to_smt2(),encoding='utf-8',newline='\n');status=solver.check()
    result=dict(status=str(status),source=str(source),smt2_file=str(smt),outputs=ports,
        independent_backend='Z3 INTEGER/modular model, no bitvector arithmetic',
        exact_moment_identities_verified=len(record['geometry_cuts']),semantic_parent_unit_groups=162,
        scope=record['scope'],global_modulus_infeasibility_proved=False,uniform_linear_recurrence_proved=False,
        seconds=time.monotonic()-began)
    if status==z3.unknown:result['reason_unknown']=solver.reason_unknown()
    atomic_json(output,result);return result


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--source',type=Path,required=True)
    p.add_argument('--output',type=Path,required=True);p.add_argument('--seconds',type=float,default=15)
    a=p.parse_args();r=verify(a.source,a.output,a.seconds);print({k:r[k] for k in ('status','outputs','seconds')})
