"""Publish a deterministic tree refresh, never inventing search completeness."""
from pathlib import Path
import argparse,hashlib,json,shutil,sys
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT)not in sys.path:sys.path.insert(0,str(ROOT))
from scripts.refresh_verified_feasibility_tree import refresh
from scripts.generate_modular_feasibility_tree import summary
from scripts.polish_streaming_fixed_leaf import atomic_json


def logical_tree(data):
    result=json.loads(json.dumps(data));result.pop('source',None)
    provenance=result.get('scope',{}).get('source_scope',{}).get('current_catalog_refresh',{})
    provenance.pop('resumed_exact_source_bound_audit_checkpoints',None)
    return result


def run(proposal,leaves,source,catalog,target,output,expected_tree,expected_catalog):
    sha=lambda p:hashlib.sha256(p.read_bytes()).hexdigest()
    if output.exists()or sha(target)!=expected_tree or sha(source)!=expected_tree or sha(catalog)!=expected_catalog:
        raise ValueError('fresh outputs and exact source/current catalog snapshots required')
    data=json.loads(proposal.read_bytes());provenance=data['scope']['source_scope']['current_catalog_refresh']
    moduli=list(map(int,provenance['moduli']))
    if provenance['source_sha256']!=expected_catalog or provenance['root_ancestry_invented']:
        raise ValueError('proposal has stale catalog provenance or invented ancestry')
    output.parent.mkdir(exist_ok=True)
    recomputed=output.parent/'independent_recomputed_tree.json'
    if recomputed.exists():raise ValueError('immutable recomputation output already exists')
    refresh(source,recomputed,moduli,catalog,resume_leaf_directory=leaves)
    actual=json.loads(recomputed.read_bytes())
    if logical_tree(data)!=logical_tree(actual):raise ValueError('proposal differs from deterministic source-bound recomputation')
    if data['status']!='partial' or data['scope']['chart_counts_are_population_censuses']:
        raise ValueError('this refresh cannot upgrade search completeness')
    original=json.loads(target.read_bytes());oldrows={r['modulus']:r for r in original['moduli']}
    updates=[]
    for row in data['moduli']:
        if row!=oldrows.get(row['modulus']):updates.append(dict(modulus=row['modulus'],before=oldrows.get(row['modulus']),after=row))
    archive=output.parent/'tree_before_refresh';archive.mkdir(exist_ok=True)
    for p in(target,target.with_suffix('.txt')):
        if(archive/p.name).exists():raise ValueError('immutable tree backup already exists')
        shutil.copy2(p,archive/p.name)
    if sha(target)!=expected_tree or sha(catalog)!=expected_catalog:raise ValueError('concurrent source edit before tree publication')
    shutil.copy2(proposal,target)
    # Generated text is reconstructed from the verified JSON, not copied blind.
    from scripts.generate_modular_feasibility_tree import atomic_text
    atomic_text(target.with_suffix('.txt'),summary(data))
    if sha(catalog)!=expected_catalog:raise ValueError('main cache changed during tree refresh')
    atomic_json(output,dict(status='verified_master_feasibility_tree_refresh_published',
        old_tree_sha256=expected_tree,new_tree_sha256=sha(target),source_catalog_sha256=expected_catalog,
        independently_bound_audit_moduli=moduli,changed_modulus_rows=updates,
        old_nodes=original['node_count'],new_nodes=data['node_count'],new_main_catalog_solutions=0,
        search_status_remains_partial=True,no_exhaustive_chart_population_or_root_ancestry_claim=True,
        original_tree_archived=archive.as_posix(),goal_status='active'))
    print(json.dumps(dict(status='published',nodes=data['node_count'],updated_rows=len(updates),moduli=moduli)),flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for name in('proposal','leaves','source','catalog','target','output'):p.add_argument('--'+name,type=Path,required=True)
    p.add_argument('--expected-tree-sha256',required=True);p.add_argument('--expected-catalog-sha256',required=True)
    a=p.parse_args();run(a.proposal,a.leaves,a.source,a.catalog,a.target,a.output,a.expected_tree_sha256,a.expected_catalog_sha256)
