"""Synthesize a decoder parity from reusable cells modulo an affine phase.

This proves identities on the COMPLETE required input table, not on arbitrary
prefix assignments. AND2 and MAJ3 each cost one exposed output coordinate.
The affine remainder is absorbed into order-two decoder weights, so XOR at
the decoder boundary needs no extra state. A QUBO/global proof is still owed.
"""
from pathlib import Path
from itertools import combinations
import argparse,hashlib,json,sys,time
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT)not in sys.path:sys.path.insert(0,str(ROOT))
from scripts.polish_streaming_fixed_leaf import atomic_json


def span_basis(columns):
    basis={}
    for i,word in enumerate(columns):
        representation=1<<i
        while word:
            pivot=word.bit_length()-1
            if pivot not in basis:
                basis[pivot]=(word,representation);break
            other,mask=basis[pivot];word^=other;representation^=mask
    return basis


def reduce_word(word,basis):
    representation=0
    # Eliminate EVERY affine pivot. Stopping at the first nonpivot is a
    # valid membership test but does not give a canonical coset syndrome.
    for pivot in sorted(basis,reverse=True):
        if word>>pivot&1:
            other,mask=basis[pivot];word^=other;representation^=mask
    return word,representation


def run(source,output,axes,seconds=45):
    if output.exists()or not 5<=seconds<=90:raise ValueError('fresh bounded cell synthesis required')
    start=time.monotonic();deadline=start+seconds;raw=source.read_bytes();data=json.loads(raw)
    n=data['core_bits'];axes=tuple(sorted(axes));words=data['required_core_zero_words']
    kept=tuple(i for i in range(n)if i not in axes);count=len(kept);m=len(words)
    if not 2<=len(axes)<=12 or count>40 or m>4096:raise ValueError('small complete native table required')
    old=data['decoder'];modulus=old['modulus'];column=(old['left_weights'][axes[0]]%modulus,old['right_weights'][axes[0]]%modulus)
    if column==(0,0)or any(2*v%modulus for v in column)or any((old['left_weights'][i]%modulus,old['right_weights'][i]%modulus)!=column for i in axes):
        raise ValueError('equal joint order-two decoder block required')
    bits=np.asarray([[(w>>i)&1 for i in kept]for w in words],dtype=np.uint8)
    pack=lambda values:int.from_bytes(np.packbits(values,bitorder='little').tobytes(),'little')
    full=(1<<m)-1;columns=[pack(bits[:,i])for i in range(count)]
    target=pack(np.asarray([sum((w>>i)&1 for i in axes)&1 for w in words],dtype=np.uint8))
    basis=span_basis(columns+[full]);syndrome,_=reduce_word(target,basis)
    cells={}
    def add(kind,indices,truth):
        residual,_=reduce_word(truth,basis)
        if residual and residual not in cells:cells[residual]=dict(kind=kind,inputs=indices,truth=truth)
    for i,j in combinations(range(count),2):add('and2',(i,j),columns[i]&columns[j])
    for i,j,k in combinations(range(count),3):
        add('majority3',(i,j,k),(columns[i]&columns[j])^(columns[i]&columns[k])^(columns[j]&columns[k]))
    keys=list(cells);lookup={v:i for i,v in enumerate(keys)};winner=[] if not syndrome else None
    if winner is None and syndrome in lookup:winner=[lookup[syndrome]]
    two_exhausted=False
    if winner is None:
        for i,value in enumerate(keys):
            j=lookup.get(syndrome^value)
            if j is not None and j>i:winner=[i,j];break
        else:two_exhausted=True
    pairs_checked=0;complete_three=False
    if winner is None:
        for i,value in enumerate(keys):
            if time.monotonic()>=deadline:break
            for j in range(i+1,len(keys)):
                pairs_checked+=1;k=lookup.get(syndrome^value^keys[j])
                if k is not None and k>j:winner=[i,j,k];break
            if winner is not None:break
        else:complete_three=True
    report=dict(format='cryptoqubo.order-two-decoder-cell-syndrome-synthesis.v1',
        status='small_cell_dictionary_exhausted'if complete_three else'bounded_small_cell_search_unresolved',
        source_sha256=hashlib.sha256(raw).hexdigest(),source_core_bits=n,
        retained_prefix_axes=kept,replaced_order_two_axes=axes,joint_order_two_column=column,
        complete_required_rows=m,affine_truth_rank=len(basis),distinct_nonaffine_cell_syndromes=len(cells),
        one_cell_membership_decided=True,two_cell_search_exhausted_without_hit=two_exhausted,
        three_cell_search_exhausted_without_hit=complete_three,
        three_cell_pair_checks=pairs_checked,full_native_QUBO_or_global_arithmetic_proof_NOT_claimed=True,
        public_catalog_mutated=False,uniform_linear_compiler_proved=False)
    if winner is not None:
        residual=target;chosen=[]
        for i in winner:
            cell=cells[keys[i]];residual^=cell['truth'];chosen.append({k:v for k,v in cell.items()if k!='truth'})
        remaining,phase=reduce_word(residual,basis)
        if remaining:raise ValueError('cell/phase identity failed exact truth-table replay')
        # Independently compare each of the original complete input rows.
        for row,word in enumerate(words):
            actual=sum((word>>i)&1 for i in axes)&1
            predicted=(phase>>count)&1
            predicted^=sum(int(bits[row,i])for i in range(count)if phase>>i&1)&1
            for cell in chosen:
                values=[int(bits[row,i])for i in cell['inputs']]
                predicted^=(int(all(values))if cell['kind']=='and2'else int(sum(values)>=2))
            if actual!=predicted:raise ValueError('literal row replay disagrees with packed GF2 synthesis')
        report.update(status='complete_required_table_cell_identity_verified_NOT_QUBO',cells=chosen,
            output_coordinates=len(chosen),affine_phase_prefix_bits=[i for i in range(count)if phase>>i&1],
            affine_phase_constant=(phase>>count)&1,potential_native_coordinates=count+len(chosen),
            required_rows_independently_replayed=m)
    report['seconds']=time.monotonic()-start;atomic_json(output,report)
    print(report['status'],len(cells),report.get('output_coordinates'),report['seconds'],flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for name in('source','output'):p.add_argument('--'+name,type=Path,required=True)
    p.add_argument('--axes',type=int,nargs='+',required=True);p.add_argument('--seconds',type=float,default=45)
    a=p.parse_args();run(a.source,a.output,tuple(a.axes),a.seconds)
