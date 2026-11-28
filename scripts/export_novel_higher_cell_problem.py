"""Export exact quadratic moment checks for a genuinely new higher cell.

A candidate must violate at least one dual parity check of the entire
affine-quadratic care space. This prevents rediscovering ordinary majority
functions under different integer penalties. The synthetic six-input control
has popcounts0,1,4,5 and a known valid high-count bit outside that space.
"""
from pathlib import Path
import argparse,hashlib,json,sys
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT)not in sys.path:sys.path.insert(0,str(ROOT))
from scripts.export_current_affine_root_problem import root_problem
from scripts.polish_streaming_fixed_leaf import features,atomic_json
from scripts.probe_carry_quadratic_rank import relation_coset


def run(source,problem,output,box,*,control=False,divisor=4):
    if divisor not in(3,4,5):raise ValueError('reviewed small carry divisor required')
    if control:
        n=divisor+2;words=[w for w in range(1<<n)if w.bit_count()in(0,1,divisor,divisor+1)];A,minor,inverse,C=root_problem(words,n);hint=np.asarray([0,*([1]*n)],dtype=np.int64)
        meta=dict(control=True,synthetic_control_NOT_a_modular_parent=True,inputs=n,control_divisor=divisor)
    else:
        data=json.loads(source.read_text());words=data['input_words'];n=data['inputs']
        with np.load(problem,allow_pickle=False)as f:A=f['A'];minor=f['minor_rows'];inverse=f['inverse'];C=f['C'];bound=json.loads(str(f['metadata']))
        if bound['source_sha256']!=hashlib.sha256(source.read_bytes()).hexdigest():raise ValueError('source-bound actual care required')
        hint=np.asarray([],dtype=np.int64);meta=dict(control=False,source=source.as_posix(),source_sha256=bound['source_sha256'],root_problem_sha256=hashlib.sha256(problem.read_bytes()).hexdigest(),inputs=n)
    _,F=features(words,n);packed=np.packbits(F.astype(np.uint8),axis=1,bitorder='little')
    rows=[int.from_bytes(row.tobytes(),'little')for row in packed];_,_,dual,rank=relation_coset(rows,0)
    indices=[];offsets=[0]
    for word in dual:
        indices.extend(i for i in range(len(A))if word>>i&1);offsets.append(len(indices))
    if rank+len(dual)!=len(A):raise ValueError('complete quadratic dual dimension mismatch')
    # Exact moment cancellation on a few columns plus the complete elimination
    # identity defines every dual; positive novelty is independently re-audited.
    for word in dual:
        value=0
        for i in range(len(A)):
            if word>>i&1:value^=rows[i]
        if value:raise ValueError('dual quadratic moment relation failed exact replay')
    meta.update(format='cryptoqubo.novel-higher-affine-cell-problem.v1',care_rows=len(A),full_quadratic_rank=rank,dual_checks=len(dual),
        all_quadratic_duals_integer_replayed=True,public_modular_catalog_mutated=False,uniform_linear_compiler_proved=False)
    box.parent.mkdir(parents=True,exist_ok=True)
    if box.exists():raise ValueError('fresh immutable novelty problem required')
    np.savez_compressed(box,A=A,C=C,inverse=inverse,minor_rows=np.asarray(minor,dtype=np.int64),dual_indices=np.asarray(indices,dtype=np.uint16),
        dual_offsets=np.asarray(offsets,dtype=np.uint32),hint_form=hint,metadata=np.asarray(json.dumps(meta)))
    meta.update(problem=box.as_posix(),problem_sha256=hashlib.sha256(box.read_bytes()).hexdigest(),dual_nonzero_entries=len(indices));atomic_json(output,meta)
    print(meta,flush=True);return meta


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--source',type=Path);p.add_argument('--problem',type=Path)
    p.add_argument('--output',type=Path,required=True);p.add_argument('--box',type=Path,required=True);p.add_argument('--control',action='store_true');p.add_argument('--divisor',type=int,default=4)
    a=p.parse_args();run(a.source,a.problem,a.output,a.box,control=a.control,divisor=a.divisor)
