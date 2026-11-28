"""Bounded vectorized two-cell XOR join: one AND2 plus one MAJ3.

Index all target-XOR-AND linear hashes in sorted NumPy arrays, then scan each
majority triangle once. Exact full-space equality resolves every hash match;
any positive receives a full actual-care and integer-positivity replay before
it can be submitted for the independent complete-leaf compiler.
"""
from itertools import combinations
from pathlib import Path
import argparse,hashlib,json,sys,time
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT)not in sys.path:sys.path.insert(0,str(ROOT))
from scripts.search_enumerated_root_gate_exchange import linear_hash
from scripts.mine_conditioned_facet_carry_coordinates import bit_column
from scripts.probe_promoted_orbit_carry_cells import promoted_geometry
from scripts.compile_conditional_promoted_carry import audit_affine_root_care
from compiler.affine_root_qubo import affine_count_gate_penalty
from scripts.polish_streaming_fixed_leaf import atomic_json


def unpack(row):return sum(int(a)<<(64*i)for i,a in enumerate(row))


def exact_two_cell_join(pair,wanted,*,deadline,maximum_index_entries=60000000):
    R=len(pair);ands={}
    for i,j in combinations(range(R),2):
        value=unpack(pair[i,j])
        if value and value not in ands:ands[value]=(i,j)
    items=list(ands);A=len(items);targets=[(v,mask)for v,mask in wanted.items()if mask.bit_count()>=3]
    entries=A*len(targets)
    info=dict(roots=R,distinct_AND_cosets=A,targets=len(targets),index_entries=entries,majority_triples_examined=0,
        all_completed_hash_hits_full_space_replayed=True,complete=False,matches=[])
    if not A or not targets:info['complete']=True;return None,info
    if entries>maximum_index_entries:info['status']='index_memory_guard_NOT_infeasibility';return None,info
    ah=np.asarray([linear_hash(v)for v in items],dtype=np.uint64);th=np.asarray([linear_hash(v)for v,_ in targets],dtype=np.uint64)
    needed=(th[:,None]^ah[None,:]).ravel();order=np.argsort(needed,kind='quicksort');keys=needed[order];del needed
    H=np.empty((R,R),dtype=np.uint64)
    for i in range(R):
        for j in range(R):H[i,j]=linear_hash(unpack(pair[i,j]))
    best=None;hash_hits=0;false_hits=0
    for i in range(R-2):
        if time.monotonic()>=deadline:info['status']='deadline_NOT_infeasibility';break
        j,k=np.triu_indices(R-i-1,1);j+=i+1;k+=i+1;values=H[i,j]^H[i,k]^H[j,k]
        positions=np.searchsorted(keys,values);bounded=np.minimum(positions,len(keys)-1)
        hits=np.flatnonzero((positions<len(keys))&(keys[bounded]==values));info['majority_triples_examined']+=len(values);hash_hits+=len(hits)
        for at in hits:
            u,v=int(j[at]),int(k[at]);majority=unpack(pair[i,u])^unpack(pair[i,v])^unpack(pair[u,v]);value_hash=values[at]
            first,last=np.searchsorted(keys,value_hash,side='left'),np.searchsorted(keys,value_hash,side='right');accepted=False
            for p in range(int(first),int(last)):
                target_index,and_index=divmod(int(order[p]),A);target,mask=targets[target_index];a=items[and_index]
                if a^majority!=target:continue
                accepted=True;candidate=dict(and_indices=ands[a],majority_indices=(i,u,v),subset_mask=mask,outputs=10-mask.bit_count())
                info['matches'].append(candidate)
                if best is None or candidate['outputs']<best['outputs']:best=candidate
            if not accepted:false_hits+=1
    else:info['complete']=True;info['status']='complete_finite_AND_plus_MAJ_scan'
    info.update(hash_hits=hash_hits,false_hash_hits=false_hits,index_storage_bytes=int(order.nbytes+keys.nbytes))
    return best,info


def run(source,output,*,seconds=110,maximum_index_entries=60000000):
    if not 10<=seconds<=180 or not 1<=maximum_index_entries<=60000000:raise ValueError('bounded root join time/RAM required')
    started=time.monotonic();deadline=started+seconds
    with np.load(source,allow_pickle=False)as f:
        pair=f['pair'];forms=f['root_forms'];wanted={unpack(row):int(mask)for row,mask in zip(f['wanted'],f['subset_masks'])};meta=json.loads(str(f['metadata']))
    if(pair.ndim!=3 or pair.shape[:2]!=(len(forms),len(forms))or len(forms)>2048 or pair.shape[2]>9 or pair.dtype!=np.uint64
            or not np.array_equal(pair,pair.transpose(1,0,2))or np.any(pair[np.arange(len(forms)),np.arange(len(forms))])):
        raise ValueError('bounded literal symmetric pair bank required')
    data_path=ROOT/meta['source'];carry_path=ROOT/meta['carry']
    if hashlib.sha256(data_path.read_bytes()).hexdigest()!=meta['source_sha256']or hashlib.sha256(carry_path.read_bytes()).hexdigest()!=meta['carry_sha256']:raise ValueError('immutable parent/carry binding mismatch')
    best,info=exact_two_cell_join(pair,wanted,deadline=deadline,maximum_index_entries=maximum_index_entries)
    result=dict(format='cryptoqubo.exact-root-AND-plus-MAJ-exchange.v1',status='no_smaller_carry_in_completed_AND_plus_MAJ_scan'if info['complete']else'partial_AND_plus_MAJ_scan_NOT_infeasibility',
        pair_bank_sha256=hashlib.sha256(source.read_bytes()).hexdigest(),join=info,public_modular_catalog_mutated=False,uniform_linear_compiler_proved=False,
        scope='All one-AND2 plus one-Maj3 exchanges against old subsets of size>=3 within this pair bank,if complete. Not two-Maj exchanges or an all-root/all-QUBO lower bound.')
    if best is not None:
        data=json.loads(data_path.read_text());old=json.loads(carry_path.read_text());base=data['parent_base'];g=promoted_geometry(base);n=data['inputs'];words=data['input_words']
        B=np.asarray([[(w>>j)&1 for j in range(n)]for w in words],dtype=np.int64);roots=[(int(row[0]),tuple(map(int,row[1:])))for row in forms]
        descriptors=[cell for j,cell in enumerate(old['cells'])if not(best['subset_mask']>>j&1)]
        descriptors.extend(dict(kind=kind,forms=[roots[i]for i in indices])for kind,indices in(('and',best['and_indices']),('majority',best['majority_indices'])))
        k=len(descriptors);width=n+k;q=[0]*(width*(width+1)//2+1);parity=0
        for j,cell in enumerate(descriptors):
            values=[c+B@np.asarray(row,dtype=np.int64)for c,row in cell['forms']]
            if any(np.any((v!=0)&(v!=1))for v in values):raise ValueError('selected root not Boolean on complete actual care')
            parity^=bit_column(sum(values)==2)if cell['kind']=='and'else bit_column(sum(values)>=2)
            term=affine_count_gate_penalty(cell['forms'],n+j,width);q=[a+b for a,b in zip(q,term)]
        remainder,phase=g['span'].reduce(g['carry']^parity)
        if remainder or k>=8:raise ValueError('two-cell candidate failed full arithmetic carry identity or strict count gain')
        sparse=[(w,parity>>i&1)for i,w in enumerate(words)];audit=audit_affine_root_care(tuple(q),n,k,descriptors,sparse)
        result.update(status='verified_composed_root_carry_REQUIRES_compilation',outputs=k,cells=descriptors,parent_base=base,
            reference_sha256=old['reference_sha256'],parent_carry_sha256=old['parent_carry_sha256'],parent_proof_sha256=old['parent_proof_sha256'],
            cell_record=dict(input_axes=list(range(n)),outputs=k,affine_phase=[phase>>i&1 for i in range(n+1)],integer_cell=dict(coefficients=q),
                nonnegative_affine_root_sum=descriptors,balance_top_phase=True,parity_by_live_pattern=sparse),integer_carry_audit=audit)
    result['seconds']=time.monotonic()-started;atomic_json(output,result);print({k:result.get(k)for k in('status','outputs','seconds')},flush=True);return result


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--source',type=Path,required=True);p.add_argument('--output',type=Path,required=True)
    p.add_argument('--seconds',type=float,default=110);p.add_argument('--maximum-index-entries',type=int,default=60000000)
    a=p.parse_args();run(a.source,a.output,seconds=a.seconds,maximum_index_entries=a.maximum_index_entries)
