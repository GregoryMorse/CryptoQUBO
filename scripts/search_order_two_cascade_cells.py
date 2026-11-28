"""Search two-state AND/majority cascades, not just XORs of parallel cells.

First cells include every input polarity. They are NOT identified modulo an
affine phase: affine-equivalent first states need not remain equivalent
inside a nonlinear second cell. Only exact truth/complement aliases merge.
An affine decoder remainder may use both prefix bits and the first state.
All claims concern the complete supplied care table, not a global QUBO.
"""
from pathlib import Path
from itertools import combinations
import argparse
import hashlib
import json
import random
import sys
import time
import numpy as np

ROOT=Path(__file__).resolve().parents[1]
if str(ROOT)not in sys.path:sys.path.insert(0,str(ROOT))
from scripts.synthesize_order_two_cell_syndrome import span_basis,reduce_word
from scripts.search_order_two_counter_cell import parity_checks
from scripts.polish_streaming_fixed_leaf import atomic_json


def first_cells(columns,full):
    seen={}
    for kind,arity in(('and2',2),('majority3',3)):
        for indices in combinations(range(len(columns)),arity):
            for flips in range(1<<arity):
                values=[columns[i]^(full if flips>>j&1 else 0)
                        for j,i in enumerate(indices)]
                truth=(values[0]&values[1])if arity==2 else (
                    (values[0]&values[1])^(values[0]&values[2])^(values[1]&values[2]))
                output_flip=truth>(truth^full)
                if output_flip:truth^=full
                if truth not in seen:
                    seen[truth]=dict(kind=kind,inputs=indices,input_flips=flips,
                                     output_complement=output_flip)
    return seen


def match_cascade(columns,target,rows,*,deadline=None,sample_rows=128):
    if not 2<=len(columns)<=40 or not 1<=rows<=4096:
        raise ValueError('bounded complete prefix table required')
    full=(1<<rows)-1
    if target&~full or any(v<0 or v&~full for v in columns):
        raise ValueError('literal table truth vectors required')
    began=time.monotonic();basis=span_basis(columns+[full])
    rng=random.Random(1363)
    positions=sorted(set(basis)|set(rng.sample(range(rows),min(sample_rows,rows))))
    restrict=lambda v:sum(((v>>j)&1)<<i for i,j in enumerate(positions))
    D=[restrict(v)for v in columns];T=restrict(target)
    checks=parity_checks(D+[(1<<len(positions))-1],len(positions));rng.shuffle(checks)
    first=first_cells(columns,full)
    report=dict(distinct_first_cell_truths_up_to_output_complement=len(first),
                first_input_polarities_exhaustive=True,first_affine_cosets_NOT_merged=True,
                first_cells_visited=0,second_cells_tested=0,sample_filter_hits=0,
                exhausted=False,winner=None)

    def finish(phase):
        report.update(phase=phase,seconds=time.monotonic()-began)
        return report

    def check(sample,truth_builder,cell,first_truth,first_meta,first_checks):
        report['second_cells_tested']+=1
        possible_zero=possible_one=True;difference=sample^T
        for h,fbit in zip(checks,first_checks):
            bit=(difference&h).bit_count()&1
            if bit:possible_zero=False
            if bit^fbit:possible_one=False
            if not(possible_zero or possible_one):return False
        report['sample_filter_hits']+=1
        truth=truth_builder()
        for alpha,possible in((0,possible_zero),(1,possible_one)):
            if not possible:continue
            residual,phase=reduce_word(target^truth^(first_truth if alpha else 0),basis)
            if residual:continue
            report['winner']=dict(first_cell=first_meta,second_cell=cell,
                affine_phase_prefix_bits=[i for i in range(len(columns))if phase>>i&1],
                affine_phase_constant=(phase>>len(columns))&1,first_state_decoder_phase=alpha)
            return True
        return False

    for f,meta in first.items():
        if deadline is not None and time.monotonic()>=deadline:
            return finish('cascade_search_timeout_NOT_infeasibility')
        report['first_cells_visited']+=1;sample=restrict(f)
        fchecks=[(sample&h).bit_count()&1 for h in checks]
        for i in range(len(columns)):
            if check(sample&D[i],lambda i=i:f&columns[i],
                     dict(kind='and2',prefix_inputs=[i]),f,meta,fchecks):
                return finish('exact_two_state_cascade_identity')
        for i,j in combinations(range(len(columns)),2):
            v=(sample&D[i])^(sample&D[j])^(D[i]&D[j])
            if check(v,lambda i=i,j=j:(f&columns[i])^(f&columns[j])^(columns[i]&columns[j]),
                     dict(kind='majority3',prefix_inputs=[i,j]),f,meta,fchecks):
                return finish('exact_two_state_cascade_identity')
    report['exhausted']=True
    return finish('two_state_cascade_family_exhausted')


def evaluate_cell(cell,values):
    bits=[values[i]^((cell.get('input_flips',0)>>j)&1)
          for j,i in enumerate(cell['inputs'])]
    value=int(all(bits))if cell['kind']=='and2'else int(sum(bits)>=2)
    return value^int(cell.get('output_complement',False))


def run(source,output,axes,seconds=90):
    if output.exists()or not 10<=seconds<=150:raise ValueError('fresh bounded cascade search required')
    began=time.monotonic();raw=source.read_bytes();d=json.loads(raw)
    n=d['core_bits'];axes=tuple(sorted(axes));W=d['required_core_zero_words']
    if len(set(axes))!=len(axes)or not axes or any(not 0<=i<n for i in axes):
        raise ValueError('distinct bounded source axes required')
    kept=tuple(i for i in range(n)if i not in axes)
    decoder=d['decoder'];m=decoder['modulus']
    joint=tuple(decoder[name][axes[0]]%m for name in('left_weights','right_weights'))
    if joint==(0,0)or any(2*v%m for v in joint)or any(
        tuple(decoder[name][i]%m for name in('left_weights','right_weights'))!=joint for i in axes):
        raise ValueError('equal joint order-two columns required')
    pack=lambda a:int.from_bytes(np.packbits(a,bitorder='little').tobytes(),'little')
    bits=np.asarray([[(w>>i)&1 for i in kept]for w in W],dtype=np.uint8)
    columns=[pack(bits[:,i])for i in range(len(kept))]
    target=pack(np.asarray([sum((w>>i)&1 for i in axes)&1 for w in W],dtype=np.uint8))
    search=match_cascade(columns,target,len(W),deadline=began+seconds)
    report=dict(format='cryptoqubo.order-two-two-state-cascade-search.v1',status=search['phase'],
        source_sha256=hashlib.sha256(raw).hexdigest(),retained_prefix_axes=kept,
        replaced_order_two_axes=axes,joint_order_two_column=joint,
        complete_required_rows=len(W),search=search,public_catalog_mutated=False,
        whole_arithmetic_QUBO_or_uniform_compiler_NOT_claimed=True)
    winner=search['winner']
    if winner is not None:
        for row,w in enumerate(W):
            values=[int(v)for v in bits[row]]
            first=evaluate_cell(winner['first_cell'],values)
            second_inputs=[first]+[values[i]for i in winner['second_cell']['prefix_inputs']]
            second=int(all(second_inputs))if winner['second_cell']['kind']=='and2'else int(sum(second_inputs)>=2)
            phase=winner['affine_phase_constant']^(winner['first_state_decoder_phase']&first)
            phase^=sum(values[i]for i in winner['affine_phase_prefix_bits'])&1
            if second^phase!=(sum((w>>i)&1 for i in axes)&1):
                raise ValueError('literal complete-row cascade replay failed')
        report.update(status='complete_required_cascade_identity_verified_NOT_QUBO',
                      required_rows_independently_replayed=len(W),
                      potential_native_coordinates=len(kept)+2)
    report['seconds']=time.monotonic()-began;atomic_json(output,report)
    print(report['status'],search['second_cells_tested'],report['seconds'],flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for name in('source','output'):p.add_argument('--'+name,type=Path,required=True)
    p.add_argument('--axes',type=int,nargs='+',required=True)
    p.add_argument('--seconds',type=float,default=90)
    a=p.parse_args();run(a.source,a.output,tuple(a.axes),a.seconds)
