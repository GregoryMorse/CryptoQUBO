"""Stage, replay, and publish only strictly improved routed valuation recipes."""

import argparse
import hashlib
import json
from pathlib import Path
import shutil
import sys

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:sys.path.insert(0,str(ROOT))

from sat_qubo.dyadic_routed_valuation import valuation_route
from sat_qubo.dyadic_valuation_leaf import (VALUATION_CATALOG, compile_catalog_valuation_leaf,
    metrics, verify_all_valuation_witnesses, verify_valuation_components, witness)
from sat_qubo.shared_inverse_leaf import SHARED_CATALOG, inverse_leaf_fingerprint
from scripts.generate_dyadic_valuation_catalog import compile_recipe, full_cube_audit, load_parent, summary
from scripts.generate_modular_feasibility_tree import atomic_text
from scripts.polish_streaming_fixed_leaf import atomic_json

NEW = ((4096,4), (8192,2), (16384,2), (32768,2), (65536,2))


def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()


def key(r):return r['modulus'],r['target']


def rank(r):
    a=r['metrics']
    return a['variables'],a['maxQ'],a['quadratic_terms'],a['max_degree']


def stage(staged, polish=False):
    if staged.exists() or staged.with_suffix('.txt').exists():raise ValueError('fresh staging location required')
    old=json.loads(VALUATION_CATALOG.read_bytes()); fingerprints=json.loads(SHARED_CATALOG.read_bytes())['entries']
    source_hash=sha(SHARED_CATALOG); old_hash=sha(VALUATION_CATALOG)
    old_entries={key(r):r for r in old['entries']}
    new_specs=() if polish else NEW
    if set(new_specs)&set(old_entries) or (polish and 'affine_routing_epoch' not in old):
        raise ValueError('unexpected starting recipe epoch')
    improved=[]; result=[]
    for m,k in (*old_entries,*new_specs):
        prior=old_entries.get((m,k));t=k.bit_length()-1;q=m.bit_length()-1-t
        if polish and (t!=1 or q>11 or prior['metrics']['maxQ']<=2):
            result.append(prior);continue
        row=dict(modulus=m,target=k,valuation=t,residual_width=q,bounded_fanout=False,
                 parent_kind='free_affine_unit_cube' if q<=6 else 'shared_unit_catalog')
        if q>6:
            row.update(parent_leaf_sha256=inverse_leaf_fingerprint(next(p for p in fingerprints if p['modulus']==1<<q)),
                       parent_catalog_sha256=source_hash)
        route,cost=valuation_route(load_parent(row,SHARED_CATALOG),t)
        row['affine_branch_route']=[list(branch) for branch in route]
        if polish:row['preserve_maxq2']=True
        leaf=compile_recipe(row,SHARED_CATALOG)
        row['metrics']=metrics(leaf)
        if prior and rank(row)>=rank(prior):
            result.append(prior);continue
        audit=verify_valuation_components(leaf)
        witnesses=verify_all_valuation_witnesses(leaf)
        if (witnesses,cost)!=(audit['valid_semantic_pairs'],audit['local_product_cells']):
            raise ValueError('routed recipe graph or all-witness count disagrees')
        row.update(component_proof=audit,every_semantic_pair_constructively_replayed=witnesses)
        if leaf['variables']<=16:row['cube_audit']=full_cube_audit(leaf)
        bounded=compile_recipe(row,SHARED_CATALOG,bounded_fanout=True)
        row['bounded_fanout_variant']=dict(metrics=metrics(bounded),component_proof=verify_valuation_components(bounded))
        result.append(row);improved.append([m,k])
        print('ROUTED_STAGE',m,k,row['metrics']['variables'],row['metrics']['maxQ'],witnesses,flush=True)
    if old_hash!=sha(VALUATION_CATALOG) or source_hash!=sha(SHARED_CATALOG):raise ValueError('staging epoch changed')
    old['entries']=result
    old['maxq2_preservation_epoch' if polish else 'affine_routing_epoch']=dict(
        base_sha256=old_hash,unit_parent_catalog_sha256=source_hash,improved=improved)
    atomic_json(staged,old);atomic_text(staged.with_suffix('.txt'),summary(old))


def changed_rows(staged,polish=False):
    before=json.loads(VALUATION_CATALOG.read_bytes());new=json.loads(staged.read_bytes())
    epoch=new['maxq2_preservation_epoch' if polish else 'affine_routing_epoch']
    if ((epoch['base_sha256'],epoch['unit_parent_catalog_sha256'])!=(sha(VALUATION_CATALOG),sha(SHARED_CATALOG))
            or summary(new)!=staged.with_suffix('.txt').read_text(encoding='utf-8')):
        raise ValueError('routed recipe input SHA or generated summary mismatch')
    old={key(r):r for r in before['entries']}; after={key(r):r for r in new['entries']}
    if [key(r) for r in new['entries']]!=[*old,*(() if polish else NEW)]:
        raise ValueError('changed reviewed routed scope or duplicate')
    changed=[r for mk,r in after.items() if old.get(mk)!=r]
    if [list(key(r)) for r in changed]!=epoch['improved'] or any('affine_branch_route' not in r
              or (key(r) in old and rank(r)>=rank(old[key(r)])) for r in changed):
        raise ValueError('not a faithful recipe improvement')
    if polish and any(r['target']!=2 or r['metrics']['maxQ']>2
           or r['metrics']['variables']!=old[key(r)]['metrics']['variables'] or not r.get('preserve_maxq2') for r in changed):
        raise ValueError('polish did not preserve the existing compact leaf width at maxQ2')
    return changed,old


def verify(staged,receipt,polish=False):
    if receipt.exists():raise ValueError('fresh receipt required')
    changed,old=changed_rows(staged,polish); result=[]
    for recipe in changed:
        m,k=key(recipe);t=recipe['valuation'];p=m//k
        canonical=compile_catalog_valuation_leaf(m,k,path=staged)
        if metrics(canonical)!=recipe['metrics'] or canonical['verification']!=recipe['component_proof']:
            raise ValueError('canonical recipe mismatch')
        c=5
        leaf=compile_catalog_valuation_leaf(m,c*k,path=staged,bounded_fanout=True)
        if (metrics(leaf)!=recipe['bounded_fanout_variant']['metrics'] or
                leaf['verification']!=recipe['bounded_fanout_variant']['component_proof']):
            raise ValueError('retargeted recipe proof or metadata mismatch')
        table={(x,y):word for x,y,word in leaf['parent_verification']['witnesses']}
        count=0
        # Direct independent decomposition, not the stage's gcd scanner.
        for i in range(t+1):
            for a in range(1,m>>i,2):
                initial=c*pow(a,-1,p)%p
                for h in range(1<<i):
                    witness(leaf,a<<i,(initial+h*p)<<(t-i),parent_index=table);count+=1
        if count!=recipe['every_semantic_pair_constructively_replayed']:
            raise ValueError('independent retarget completeness mismatch')
        result.append(dict(modulus=m,target=k,retarget=c*k%m,pairs=count,old_metrics=old.get((m,k),{}).get('metrics'),
                           new_metrics=recipe['metrics'],route=recipe['affine_branch_route']))
        print('ROUTED_REPLAY',m,k,count,flush=True)
    atomic_json(receipt,dict(status='routed_recipes_verified',records=result,
        base_sha256=sha(VALUATION_CATALOG),base_txt_sha256=sha(VALUATION_CATALOG.with_suffix('.txt')),
        unit_sha256=sha(SHARED_CATALOG),candidate_sha256=sha(staged),candidate_txt_sha256=sha(staged.with_suffix('.txt'))))


def publish(staged,receipt,publication,polish=False):
    proof=json.loads(receipt.read_bytes());changed,_=changed_rows(staged,polish)
    files=dict(base_sha256=VALUATION_CATALOG,base_txt_sha256=VALUATION_CATALOG.with_suffix('.txt'),
               unit_sha256=SHARED_CATALOG,candidate_sha256=staged,candidate_txt_sha256=staged.with_suffix('.txt'))
    if (publication.exists() or proof['status']!='routed_recipes_verified'
            or any(proof.get(name)!=sha(path) for name,path in files.items())
            or [(key(r),r['new_metrics']) for r in proof['records']]!=[(key(r),r['metrics']) for r in changed]):
        raise ValueError('routed publication changed after replay')
    for name in ('base_sha256','base_txt_sha256'):
        path=files[name]; backup=publication.parent/('valuation_before'+path.suffix)
        if backup.exists():raise ValueError('fresh recoverable backup required')
        shutil.copyfile(path,backup)
    atomic_json(VALUATION_CATALOG,json.loads(staged.read_bytes()))
    atomic_text(VALUATION_CATALOG.with_suffix('.txt'),staged.with_suffix('.txt').read_text(encoding='utf-8'))
    atomic_json(publication,dict(proof,status='routed_recipes_published',receipt_sha256=sha(receipt),
        published_JSON_sha256=sha(VALUATION_CATALOG),published_TXT_sha256=sha(VALUATION_CATALOG.with_suffix('.txt')),
        unit_inverse_catalog_changed=False,uniform_linear_unit_inverse_compiler_proved=False))


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('action',choices=('stage','verify','publish'));parser.add_argument('--staged',type=Path,required=True)
    parser.add_argument('--receipt',type=Path);parser.add_argument('--publication',type=Path)
    parser.add_argument('--preserve-maxq2',action='store_true',help='polish the verified routed valuation-one rows')
    a=parser.parse_args()
    if a.action=='stage':stage(a.staged,a.preserve_maxq2)
    elif a.action=='verify':verify(a.staged,a.receipt,a.preserve_maxq2)
    else:publish(a.staged,a.receipt,a.publication,a.preserve_maxq2)
