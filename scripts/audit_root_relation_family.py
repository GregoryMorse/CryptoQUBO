"""Test root cells as an inverse RELATION, not as a fit to one polynomial.

Every certified cell is nonnegative and vanishes on the complete source
witness chart. Their sum is therefore a sound candidate. A full integer
semantic-cube scan asks whether any INVALID zero remains; coefficientwise
failure to reconstruct an optimal QUBO is deliberately irrelevant here.
"""
from pathlib import Path
import argparse,hashlib,json,sys,time

ROOT=Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:sys.path.insert(0,str(ROOT))

from scripts.decompose_verified_root_cells import root_penalty
from scripts.search_routed_copy_inverse_leaf import HalfCubeOracle
from scripts.polish_streaming_fixed_leaf import atomic_json
from sat_qubo.modular_qubo import qubo_energy


def run(library,output):
    started=time.monotonic();data=json.loads(library.read_text());case=data['case'];n=case['width'];total=[0]*len(data['core_coefficients'])
    for cell in data['cells']:
        c,row=cell['root'];divisor=cell['positive_divisor'];q=cell['coefficients']
        if type(divisor) is not int or divisor<1 or root_penalty(c,row)!=tuple(divisor*v for v in q):raise ValueError('uncertified integer-root polynomial')
        if any(c+sum(a*(w>>i&1) for i,a in enumerate(row)) not in (0,1) for w in case['selected']):raise ValueError('cell loses a required witness')
        total=[a+b for a,b in zip(total,q)]
    if any(qubo_energy(total,tuple(w>>i&1 for i in range(n))) for w in case['selected']):raise ValueError('root sum lost source zeros')
    bad,audit=HalfCubeOracle(case).scan(tuple(total),exact=True,collect_zero_words=False)
    witnesses=[]
    for w in sorted(bad or (),key=lambda w:(w.bit_count(),w)):
        bits=tuple(w>>i&1 for i in range(n));x=(case['left_offset']+sum(v*b for v,b in zip(case['left_weights'],bits)))%case['modulus'];y=(case['right_offset']+sum(v*b for v,b in zip(case['right_weights'],bits)))%case['modulus']
        energy=qubo_energy(total,bits)
        if x*y%case['modulus']==1 or energy!=0:raise ValueError('counterexample is not an invalid root-family zero')
        witnesses.append(dict(word=w,left=x,right=y,energy=energy,all_cells_zero=all(qubo_energy(c['coefficients'],bits)==0 for c in data['cells'])))
    result=dict(format='cryptoqubo.root-cell-relation-audit.v1',status='invalid_zero_survives_root_family' if bad else 'exact_root_family_encodes_inverse_relation',
        source_sha256=hashlib.sha256(library.read_bytes()).hexdigest(),case=case,cells=len(data['cells']),coefficients=total,
        complete_integer_cube_audit=audit,required_source_witnesses=len(case['selected']),invalid_zero_witnesses=witnesses,
        zero_set_NOT_enumerated=True,public_catalog_mutated=False,uniform_compiler_proved=False,seconds=time.monotonic()-started)
    atomic_json(output,result);print(dict(status=result['status'],cells=len(data['cells']),invalid_examples=len(witnesses),seconds=result['seconds']),flush=True);return result


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--library',type=Path,required=True);p.add_argument('--output',type=Path,required=True)
    a=p.parse_args();run(a.library,a.output)
