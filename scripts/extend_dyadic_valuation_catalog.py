"""Append audited non-unit recipes without storing expanded QUBO vectors."""
from pathlib import Path
import argparse,hashlib,json,shutil,sys

ROOT=Path(__file__).resolve().parents[1]
if str(ROOT)not in sys.path:sys.path.insert(0,str(ROOT))

from sat_qubo.dyadic_valuation_leaf import (VALUATION_CATALOG,compile_catalog_valuation_leaf,
    metrics,verify_all_valuation_witnesses,verify_valuation_components,witness)
from sat_qubo.shared_inverse_leaf import SHARED_CATALOG,inverse_leaf_fingerprint
from scripts.generate_dyadic_valuation_catalog import compile_recipe,summary
from scripts.generate_modular_feasibility_tree import atomic_text
from scripts.polish_streaming_fixed_leaf import atomic_json

EXTENSION_SPECS=((512,4),(1024,4),(2048,2),(2048,4),(4096,2))


def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()


def stage(output):
    if output.exists() or output.with_suffix('.txt').exists():raise ValueError('fresh staging destination required')
    base=json.loads(VALUATION_CATALOG.read_bytes());parents=json.loads(SHARED_CATALOG.read_bytes())
    source_hash=sha(SHARED_CATALOG);old_hash=sha(VALUATION_CATALOG)
    occupied={(r['modulus'],r['target']) for r in base['entries']}
    if occupied.intersection(EXTENSION_SPECS):raise ValueError('extension already present')
    new=[]
    for m,k in EXTENSION_SPECS:
        t=k.bit_length()-1;q=m.bit_length()-1-t
        parent=next(r for r in parents['entries'] if r['modulus']==1<<q)
        r=dict(modulus=m,target=k,residual_width=q,valuation=t,parent_kind='shared_unit_catalog',
               parent_catalog_sha256=source_hash,parent_leaf_sha256=inverse_leaf_fingerprint(parent),bounded_fanout=False)
        raw=compile_recipe(r,SHARED_CATALOG);proof=verify_valuation_components(raw)
        count=verify_all_valuation_witnesses(raw)
        if count!=proof['valid_semantic_pairs']:raise ValueError('incomplete arithmetic enumeration')
        bounded=compile_recipe(r,SHARED_CATALOG,bounded_fanout=True)
        r.update(metrics=metrics(raw),component_proof=proof,every_semantic_pair_constructively_replayed=count,
                 bounded_fanout_variant=dict(metrics=metrics(bounded),component_proof=verify_valuation_components(bounded)))
        new.append(r);print('STAGED_VALUATION',m,k,r['metrics']['variables'],r['metrics']['maxQ'],count,flush=True)
    if sha(VALUATION_CATALOG)!=old_hash or sha(SHARED_CATALOG)!=source_hash:raise ValueError('catalog changed during staging')
    base['entries'].extend(new)
    base['appended_recipe_epoch']=dict(base_json_sha256=old_hash,unit_parent_catalog_sha256=source_hash,
                                        canonical_targets=[list(t) for t in EXTENSION_SPECS])
    atomic_json(output,base);atomic_text(output.with_suffix('.txt'),summary(base))


def verify(staged,receipt):
    """Replay via the catalog loader at an odd retarget and split valuations."""
    if receipt.exists():raise ValueError('fresh replay receipt required')
    data=json.loads(staged.read_bytes());base=json.loads(VALUATION_CATALOG.read_bytes());epoch=data['appended_recipe_epoch']
    if (epoch['base_json_sha256']!=sha(VALUATION_CATALOG) or epoch['unit_parent_catalog_sha256']!=sha(SHARED_CATALOG)
            or data['entries'][:len(base['entries'])]!=base['entries']
            or staged.with_suffix('.txt').read_text(encoding='utf-8')!=summary(data)):
        raise ValueError('staged extension is not a faithful append of this catalog epoch')
    new=data['entries'][len(base['entries']):]
    if tuple((r['modulus'],r['target']) for r in new)!=EXTENSION_SPECS:raise ValueError('changed reviewed scope')
    rows=[]
    for r in new:
        m,k=r['modulus'],r['target'];t=r['valuation'];p=m//k
        canonical=compile_catalog_valuation_leaf(m,k,path=staged)
        if metrics(canonical)!=r['metrics'] or canonical['verification']!=r['component_proof']:
            raise ValueError('canonical recipe did not replay')
        counts=[]
        for bounded in (False,True):
            leaf=compile_catalog_valuation_leaf(m,3*k,path=staged,bounded_fanout=bounded)
            index={(a,b):w for a,b,w in leaf['parent_verification']['witnesses']};count=0
            for i in range(t+1):
                for u in range(1,m>>i,2):
                    v=3*pow(u,-1,p)%p
                    for hi in range(1<<i):
                        witness(leaf,u<<i,(v+hi*p)<<(t-i),parent_index=index);count+=1
            want=r['bounded_fanout_variant']['metrics'] if bounded else r['metrics']
            if (metrics(leaf)!=want or count!=r['every_semantic_pair_constructively_replayed']
                    or count!=leaf['verification']['valid_semantic_pairs']):raise ValueError('independent retarget replay differed')
            counts.append(count)
        rows.append(dict(modulus=m,target=k,retarget=3*k,independent_witnesses=counts,metrics=r['metrics']))
        print('REPLAYED_VALUATION',m,k,counts,flush=True)
    atomic_json(receipt,dict(status='verified_append_ready',rows=rows,staged_JSON_sha256=sha(staged),
                           staged_TXT_sha256=sha(staged.with_suffix('.txt')),base_JSON_sha256=sha(VALUATION_CATALOG),
                           base_TXT_sha256=sha(VALUATION_CATALOG.with_suffix('.txt')),shared_catalog_sha256=sha(SHARED_CATALOG)))


def publish(staged,receipt,publication):
    proof=json.loads(receipt.read_bytes());txt=VALUATION_CATALOG.with_suffix('.txt')
    if publication.exists() or proof['status']!='verified_append_ready' or any(proof[key]!=sha(path) for key,path in (
        ('staged_JSON_sha256',staged),('staged_TXT_sha256',staged.with_suffix('.txt')),
        ('base_JSON_sha256',VALUATION_CATALOG),('base_TXT_sha256',txt),('shared_catalog_sha256',SHARED_CATALOG))):
        raise ValueError('verified publication inputs changed')
    payload=json.loads(staged.read_bytes());old=json.loads(VALUATION_CATALOG.read_bytes())
    if (payload['entries'][:len(old['entries'])]!=old['entries'] or
            tuple((e['modulus'],e['target']) for e in payload['entries'][len(old['entries']):])!=EXTENSION_SPECS or
            tuple((e['modulus'],e['target']) for e in proof['rows'])!=EXTENSION_SPECS):
        raise ValueError('publication is not the exact verified append')
    # Keep recoverable copies in the phase directory; no other catalog is written.
    backups=[publication.parent/f'valuation_before{p.suffix}' for p in (VALUATION_CATALOG,txt)]
    if any(p.exists() for p in backups):raise ValueError('publication backups must be fresh')
    for source,backup in zip((VALUATION_CATALOG,txt),backups):shutil.copyfile(source,backup)
    atomic_json(VALUATION_CATALOG,payload);atomic_text(txt,summary(payload))
    atomic_json(publication,dict(status='five_verified_nonunit_recipes_appended',new_entries=proof['rows'],
                               JSON_sha256=sha(VALUATION_CATALOG),TXT_sha256=sha(txt),receipt_sha256=sha(receipt),
                               unit_inverse_catalog_changed=False,uniform_linear_unit_inverse_compiler_proved=False))


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('operation',choices=('stage','verify','publish'))
    p.add_argument('--staged',type=Path,required=True);p.add_argument('--receipt',type=Path);p.add_argument('--publication',type=Path)
    a=p.parse_args()
    if a.operation!='stage' and a.receipt is None:p.error('--receipt is required for verify and publish')
    if a.operation=='publish' and a.publication is None:p.error('--publication is required for publish')
    if a.operation=='stage':stage(a.staged)
    elif a.operation=='verify':verify(a.staged,a.receipt)
    else:publish(a.staged,a.receipt,a.publication)
