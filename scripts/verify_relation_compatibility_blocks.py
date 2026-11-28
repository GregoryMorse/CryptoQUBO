"""Replay compatibility blocks using full outputs,NOT shared-port projections.

Local zero sets are rebuilt from literal integer coefficients. For every
actual joint input pattern,enumerate all <=256 global output words and
check pair intersections. Thus the projection optimization and its emitted
conflict matrices are independently verified without trusting saved masks.
"""
from pathlib import Path
from itertools import combinations
import argparse,hashlib,json,sys,time
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT)not in sys.path:sys.path.insert(0,str(ROOT))
from scripts.search_sparse_care_relation_atoms import load_atlas
from scripts.polish_streaming_fixed_leaf import atomic_json


def replay(data,result,atlas):
    started=time.monotonic();k=data['outputs'];atoms=data['atoms'];limbs=((1<<k)+63)//64
    grouped={}
    for j,atom in enumerate(atoms):grouped.setdefault((atom['feature'],tuple(atom['output_axes'])),[]).append(j)
    groups=list(grouped.items());tables={};lifted={}
    def local_table(index):
        if index in tables:return tables[index]
        values=[]
        for x in range(8):
            mask=0
            for y in range(2 if index<0 else 8):
                if index<0:
                    t=x.bit_count()-2*y;energy=t*(t-1)//2
                else:
                    q=[int(a)for a in atlas['coefficients'][index]];bits=[(x+(y<<3))>>i&1 for i in range(6)]
                    energy=q[-1]+sum(a*b for a,b in zip(q[:6],bits))+sum(a*bits[i]*bits[j]for(i,j),a in zip(combinations(range(6),2),q[6:-1]))
                if energy<0:raise ValueError('literal cell has a negative Boolean energy')
                if energy==0:mask|=1<<y
            values.append(mask)
        tables[index]=values;return values
    def full_table(j):
        item=atoms[j];index=item.get('cell_id',-1);axes=tuple(item['output_axes']);key=(index,axes)
        if key not in lifted:
            masks=local_table(index);T=np.zeros((8,limbs),dtype=np.uint64)
            for pattern in range(8):
                for word in range(1<<k):
                    local=sum((word>>axis&1)<<i for i,axis in enumerate(axes))
                    if masks[pattern]>>local&1:T[pattern,word//64]|=np.uint64(1)<<np.uint64(word%64)
            lifted[key]=T
        return lifted[key]
    checked=0;edges=0;emitted_clauses=0;helpers=0
    for block in result.get('exact_pair_compatibility_blocks',[]):
        ga,gb=block['group_ids'];((fa,axes_a),A),((fb,axes_b),B)=groups[ga],groups[gb]
        if A!=block['atom_indices_A']or B!=block['atom_indices_B']:raise ValueError('source selector grouping differs')
        observed=sorted(set(zip(data['feature_groups'][fa]['patterns'],data['feature_groups'][fb]['patterns'])))
        if observed!=[tuple(v)for v in block['actual_input_pattern_pairs']]:raise ValueError('unobserved or omitted input pattern pair')
        Ta=np.asarray([full_table(j)for j in A]);Tb=np.asarray([full_table(j)for j in B]);bad=np.zeros((len(A),len(B)),dtype=bool)
        for x,y in observed:
            possible=np.zeros((len(A),len(B)),dtype=np.uint64)
            for limb in range(limbs):possible|=Ta[:,x,None,limb]&Tb[None,:,y,limb]
            bad|=possible==0
        rows=[sum(1<<int(j)for j in np.flatnonzero(row))for row in bad]
        if rows!=block['incompatible_columns_by_row']or int(np.count_nonzero(bad))!=block['incompatible_pairs']:
            raise ValueError('projected conflict matrix differs from full-output integer replay')
        row_counts={}
        for row in rows:
            if row:row_counts[row]=row_counts.get(row,0)+1
        clauses=0;nh=0
        for row,nrows in row_counts.items():
            ncols=row.bit_count()
            if nrows*ncols>nrows+ncols:clauses+=nrows+ncols;nh+=1
            else:clauses+=nrows*ncols
        if clauses!=block['SAT_clauses']or nh!=block['SAT_only_biclique_helpers']or block['additional_QUBO_variables']!=0:
            raise ValueError('biclique SAT accounting differs from exact pair graph')
        checked+=len(A)*len(B);edges+=block['incompatible_pairs'];emitted_clauses+=clauses;helpers+=nh
    return dict(status='all_pair_blocks_verified_by_full_global_outputs_and_literal_integer_coefficients',
        blocks=len(result.get('exact_pair_compatibility_blocks',[])),template_pairs_checked=checked,
        exact_conflict_edges=edges,biclique_SAT_clauses=emitted_clauses,SAT_only_helpers=helpers,
        saved_zero_masks_and_shared_projection_algorithm_NOT_used=True,
        additional_QUBO_variables=0,seconds=time.monotonic()-started)


def run(source,result_path,output,atlas_path=Path('compiler/data/six_coordinate_facets.npz')):
    data=json.loads(source.read_text());result=json.loads(result_path.read_text())
    if hashlib.sha256(source.read_bytes()).hexdigest()!=result['source_sha256']:raise ValueError('actual source digest changed')
    if hashlib.sha256(atlas_path.read_bytes()).hexdigest()!=data['atlas_sha256']:raise ValueError('literal atlas digest changed')
    checked=replay(data,result,load_atlas(atlas_path));checked.update(source_sha256=result['source_sha256'],
        result_sha256=hashlib.sha256(result_path.read_bytes()).hexdigest(),public_modular_catalog_mutated=False)
    atomic_json(output,checked);print(checked,flush=True);return checked


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for name in('source','result','output'):p.add_argument('--'+name,type=Path,required=True)
    a=p.parse_args();run(a.source,a.result,a.output)
