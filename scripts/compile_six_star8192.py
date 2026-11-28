"""Rebuild the finite8192six-majority identity as an exact44-port QUBO.

Root full active cube,each16-assignment local gate cube,coefficient sums,
all512local zero codes,all4096unit pairs,COPY contraction and four offset
faces are checked. No2^30or2^44full cube is allocated or claimed enumerated.
This is a finite8-port increment,NOT the desired six-per-bit recurrence.
"""
from pathlib import Path
import argparse
import json
import sys

ROOT=Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:sys.path.insert(0,str(ROOT))
from scripts.compile_conditional_promoted_carry import compile_record
from scripts.polish_streaming_fixed_leaf import atomic_json
from sat_qubo.shared_inverse_leaf import metrics


def run(path,output):
    d=json.loads(path.read_text())
    if d['format']!='cryptoqubo.promoted-five-star-carry.v1' or d['modulus']!=8192 or len(d['cells'])!=6:
        raise ValueError('explicit finite six-star8192identity required')
    built=compile_record(d['cell'],exact_local_minimum=True);f=built['disjoint_leaf']
    if f['existing_variables']!=44 or f['auxiliary_bits'] or built['all_high_orbit_unit_pairs']!=4096:
        raise ValueError('fully counted44-port/unit coverage expectation failed')
    l=f['left_basis'];r=f['right_basis']
    bqm=dict(variables=44,coefficients=f['coefficients'],left_weights=(*l,*([0]*len(r))),right_weights=(*([0]*len(l)),*r))
    result=dict(format='cryptoqubo.verified-finite-six-star8192.v1',source_identity=path.as_posix(),
        cell=d['cell'],compiled=built,disjoint_metrics=metrics(bqm),
        parent_port_count=built['port_accounting']['parent_disjoint_ports'],
        actual_increment=built['port_accounting']['increment'],
        per_bit_six_increment_claimed=False,global_minimality_proved=False,
        uniform_linear_compiler_proved=False,public_catalog_mutated=False)
    atomic_json(output,result);print(dict(variables=44,unit_pairs=4096,**result['disjoint_metrics']),flush=True)
    return result


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--identity',type=Path,required=True)
    p.add_argument('--output',type=Path,required=True);a=p.parse_args();run(a.identity,a.output)
