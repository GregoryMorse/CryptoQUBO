"""Export complete Boolean-affine root recognition in a unimodular care chart.

A selected affine minor A0 has integer inverse N. Every real affine Boolean
root is therefore integer-affine: coefficients=N*b for binary minor values b.
All roots correspond exactly to b in{0,1}^d with A*N*b in{0,1}^N.
This bijection is exact; a bounded search need not enumerate all its solutions.
"""
from pathlib import Path
import argparse,hashlib,json,sys
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT)not in sys.path:sys.path.insert(0,str(ROOT))
from scripts.expand_rank_aligned_root_pool import exact_affine_minor
from scripts.polish_streaming_fixed_leaf import atomic_json


def root_problem(words,width):
    A,chosen,inverse,D=exact_affine_minor(words,width)
    if D!=1:raise ValueError('this exact all-real-root reduction requires a unimodular selected minor')
    C=A@inverse
    if not np.array_equal(C[list(chosen)],np.eye(width+1,dtype=np.int64)):
        raise ValueError('root value/coefficients bijection failed exact replay')
    return A,chosen,inverse,C


def run(source,bank,output,box):
    data=json.loads(source.read_text());words=data['input_words'];n=data['inputs'];A,chosen,inverse,C=root_problem(words,n)
    with np.load(bank,allow_pickle=False)as f:forms=f['root_forms']
    known=[]
    for form in forms:
        values=A@form
        if np.any((values!=0)&(values!=1)):raise ValueError('known root is not Boolean on complete care')
        if values[0]:values=1-values
        b=values[list(chosen)]
        if not np.array_equal(C@b,values):raise ValueError('known root lost by exact reduction')
        known.append(b)
    metadata=dict(format='cryptoqubo.unimodular-affine-root-problem.v1',source=source.as_posix(),source_sha256=hashlib.sha256(source.read_bytes()).hexdigest(),
        bank_sha256=hashlib.sha256(bank.read_bytes()).hexdigest(),width=n,rows=len(words),minor_rows=chosen,
        inverse_denominator=1,all_real_affine_Boolean_roots_are_integer_affine=True,
        complement_normalization='the first care-row value is fixed0;this is minor coordinate0',
        complete_root_enumeration_NOT_yet_claimed=True,public_modular_catalog_mutated=False)
    if chosen[0]!=0:raise ValueError('first care word must be first selected minor row')
    box.parent.mkdir(parents=True,exist_ok=True)
    if box.exists():raise ValueError('fresh immutable root problem destination required')
    np.savez_compressed(box,A=A,C=C,inverse=inverse,known=np.asarray(known,dtype=np.int8),minor_rows=np.asarray(chosen,dtype=np.int64),metadata=np.asarray(json.dumps(metadata)))
    metadata.update(problem=box.as_posix(),problem_sha256=hashlib.sha256(box.read_bytes()).hexdigest(),known_roots_replayed=len(known),
        maximum_constraint_coefficient=int(np.max(np.abs(C))))
    atomic_json(output,metadata);print(metadata,flush=True);return metadata


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for name in('source','bank','output','box'):p.add_argument('--'+name,type=Path,required=True)
    a=p.parse_args();run(a.source,a.bank,a.output,a.box)
