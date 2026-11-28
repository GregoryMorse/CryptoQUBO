"""Exact mixed primitive exchanges,not another flat coefficient/MIP search.

The old relation-cell bank contains functions missing from the larger root
bank. Search one old-only cell plus one root,then optionally two old-only
cells plus one root,against EVERY eligible subset of the eight known outputs.
All computations are exact GF(2) identities in the same native affine
quotient. A match is not a QUBO leaf until its actual cells are recompiled.
"""
from pathlib import Path
from itertools import combinations
import argparse,hashlib,json,sys,time
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:sys.path.insert(0,str(ROOT))
from compiler.sparse_coordinate_code import compact_coordinates
from scripts.derive_dyadic_quadratic_gate_lift import BinarySpan
from scripts.polish_streaming_fixed_leaf import atomic_json


def search(old_columns,root_columns,known,target,*,maximum_new=2,deadline=None):
    basis,old_codes,target_code=compact_coordinates(old_columns,target);encoder=BinarySpan(tuple(basis))
    root_lookup={};root_to_code={}
    for j,c in enumerate(root_columns):
        rem,code=encoder.reduce(c)
        if not rem:root_lookup[code]=j;root_to_code[j]=code
    root_set=set(root_columns);missing=[(j,old_codes[j]) for j,c in enumerate(old_columns) if c not in root_set]
    if len(missing)>2000:raise ValueError('bounded2000old-only primitive family required')
    known_codes=[root_to_code[j] for j in known];total=0
    for code in known_codes:total^=code
    if total!=target_code:raise ValueError('known root upper bound disagrees with old-space target')
    wanted={}
    for count in range(2,len(known)+1):
        for subset in combinations(range(len(known)),count):
            value=0
            for j in subset:value^=known_codes[j]
            if value not in wanted or len(subset)>len(wanted[value]):wanted[value]=subset
    ordered=sorted(wanted.items(),key=lambda t:-len(t[1]));checks2=0;checks3=0
    def candidate(subset,missing_ids,root_id):
        roots=[known[j] for j in range(len(known)) if j not in subset]
        if root_id is not None:
            if root_id in roots:roots.remove(root_id)
            else:roots.append(root_id)
        count=len(roots)+len(missing_ids)
        if count>=len(known):return None
        actual=0
        for j in roots:actual^=root_columns[j]
        for j in missing_ids:actual^=old_columns[j]
        if actual!=target:raise ValueError('mixed positive failed original full truth-quotient identity')
        return dict(root_bank_indices=roots,old_only_bank_indices=list(missing_ids),replaced_old_outputs=list(subset),outputs=count,
            exact_original_truth_quotient_replay=True)
    for want,subset in ordered:
        for j,code in missing:
            checks2+=1
            if code==want:
                found=candidate(subset,(j,),None)
                if found:return dict(candidate=found,two_cell_checks=checks2,three_cell_checks=0,complete=False)
            if len(subset)>=3 and want^code in root_lookup:
                found=candidate(subset,(j,),root_lookup[want^code])
                if found:return dict(candidate=found,two_cell_checks=checks2,three_cell_checks=0,complete=False)
    result=dict(candidate=None,two_cell_checks=checks2,three_cell_checks=0,two_cell_exchange_complete=True,
        old_only_functions=len(missing),root_functions_in_old_span=len(root_lookup),old_space_rank=len(basis))
    if maximum_new<3:return dict(result,complete=True)
    pairs={};pair_complete=True
    for i,(j,a) in enumerate(missing):
        if i%32==0 and deadline is not None and time.monotonic()>=deadline-2:pair_complete=False;break
        for k,b in missing[:i]:
            value=a^b
            if value not in pairs:pairs[value]=(j,k)
    result.update(pair_table_entries=len(pairs),pair_table_complete=pair_complete)
    if not pair_complete:return dict(result,complete=False)
    for want,subset in ordered:
        if len(subset)<4:continue
        for number,(pair,ids) in enumerate(pairs.items()):
            if number%4096==0 and deadline is not None and time.monotonic()>=deadline-1:return dict(result,three_cell_checks=checks3,complete=False)
            checks3+=1;root=root_lookup.get(want^pair)
            if root is None:continue
            found=candidate(subset,ids,root)
            if found:return dict(result,candidate=found,three_cell_checks=checks3,complete=False)
    return dict(result,three_cell_checks=checks3,complete=True)


def run(old_path,root_path,output,*,maximum_new=2,seconds=60):
    started=time.monotonic();old=json.loads(old_path.read_text())
    with np.load(root_path,allow_pickle=False) as f:
        if str(f['root_source_sha256'])!=hashlib.sha256(old_path.read_bytes()).hexdigest():raise ValueError('different actual care bank sources')
        roots=[int.from_bytes(row.astype('<u8').tobytes(),'little') for row in f['quotients']]
        target=int.from_bytes(f['target'].astype('<u8').tobytes(),'little');known=list(map(int,f['known_indices']))
    if target!=old['target_affine_quotient']:raise ValueError('different carry targets')
    result=search([e['quotient'] for e in old['coordinate_bank']],roots,known,target,maximum_new=maximum_new,deadline=started+seconds)
    result.update(format='cryptoqubo.exact-mixed-carry-primitive-exchange.v1',
        status='mixed_finite_code_match_REQUIRES_native_cells_and_full_leaf' if result['candidate'] else 'no_mixed_match_in_completed_finite_checks',
        old_bank_sha256=hashlib.sha256(old_path.read_bytes()).hexdigest(),root_bank_sha256=hashlib.sha256(root_path.read_bytes()).hexdigest(),
        maximum_new_cells=maximum_new,scope='one old-only plus one root;optionally two old-only plus one root,against old output subsets. Not one old-only plus two roots,not all union-bank codewords.',
        public_modular_catalog_mutated=False,uniform_linear_compiler_proved=False,seconds=time.monotonic()-started)
    atomic_json(output,result);print(result,flush=True);return result


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--old',type=Path,required=True);p.add_argument('--roots',type=Path,required=True);p.add_argument('--output',type=Path,required=True)
    p.add_argument('--maximum-new',type=int,choices=(2,3),default=2);p.add_argument('--seconds',type=float,default=60);a=p.parse_args();run(a.old,a.roots,a.output,maximum_new=a.maximum_new,seconds=a.seconds)
