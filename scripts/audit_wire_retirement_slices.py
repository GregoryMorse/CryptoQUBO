"""Rebuild literal restrictions and exhaustively verify their PARTIAL energies.

Passing means a sound partial24-state inverse relation, never a complete leaf.
Every integer assignment is checked in bounded half-cube batches. Missing
prefix witnesses are counted explicitly and cannot be hidden by this audit.
"""
from pathlib import Path
import argparse,hashlib,json,sys,time

ROOT=Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:sys.path.insert(0,str(ROOT))

from scripts.build_wire_retirement_slices import run as rebuild
from scripts.search_routed_copy_inverse_leaf import HalfCubeOracle
from scripts.polish_streaming_fixed_leaf import atomic_json


def run(source,output):
    started=time.monotonic();data=json.loads(source.read_text())
    original=Path(data['source']);reference=Path(data['reference'])
    if (hashlib.sha256(original.read_bytes()).hexdigest()!=data['source_sha256'] or
            hashlib.sha256(reference.read_bytes()).hexdigest()!=data['reference_sha256']):
        raise ValueError('partial wire sources changed')
    checked=rebuild(original,reference,output.with_name(output.stem+'_rebuild.json'))
    # JSON arrays reload as lists whereas the exact constructors use tuples.
    # Compare canonical serializations, without coercing any numerical values.
    if json.dumps(checked['slices'],sort_keys=True)!=json.dumps(data['slices'],sort_keys=True):
        raise ValueError('literal restriction coefficients or required witnesses changed')
    geometries=json.loads(original.read_text())['cases'];oracles={};audits=[]
    for i,wire in enumerate(data['slices']):
        k=wire['case_index'];case=geometries[k]['case']
        if k not in oracles:oracles[k]=HalfCubeOracle(case)
        bad,audit=oracles[k].scan(wire['partial_coefficients'],exact=True)
        if bad or audit['status']!='verified':raise ValueError('partial QUBO has a negative or invalid zero energy')
        if set(audit['all_zero_words'])!=set(wire['matched_zero_words']):raise ValueError('partial polynomial has unexpected zero witnesses')
        audits.append(dict(wire_index=i,case_index=k,axis=wire['axis'],phase=wire['phase'],
            exact_audit=audit,missing_inherited_prefix_witnesses=wire['missing_inherited_words'],
            complete_leaf=False))
    result=dict(format='cryptoqubo.wire-partial-integer-cube-replay.v1',status='sound_PARTIAL_QUBOs_verified_NOT_complete_leaves',
        source_sha256=hashlib.sha256(source.read_bytes()).hexdigest(),audits=audits,
        uniform_compiler_proved=False,public_catalog_mutated=False,seconds=time.monotonic()-started)
    atomic_json(output,result);print(dict(status=result['status'],partial_cubes=len(audits),seconds=result['seconds']),flush=True)
    return result


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for name in ('source','output'):p.add_argument('--'+name,type=Path,required=True)
    a=p.parse_args();run(a.source,a.output)
