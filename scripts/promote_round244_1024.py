"""Publish the independently checked finite1024 parent-lift coefficient gains."""
from pathlib import Path
import sys
import json
import hashlib
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:sys.path.insert(0,str(ROOT))
from scripts.disjoint_shared_inverse_leaf import compile_copy_compositional_leaf
from scripts.polish_streaming_fixed_leaf import atomic_json,features
from scripts.generate_qubo_mod_cache import cache_entry,cache_entry_score
from sat_qubo.modular_cache import DEFAULT_MODULAR_CACHE,load_modular_cache,save_modular_cache,_zero_auxiliary_terms
from sat_qubo.modular_qubo import ExistentialModularMultiplicationProblem,qubo_energy
from sat_qubo.shared_inverse_leaf import metrics,restrict_coefficients,verify_shared_leaf,SHARED_CATALOG
from scripts.generate_modular_feasibility_tree import atomic_text,normalize_tree,summary
from scripts.construct_minimum_modular_feasibility_tree import pair_id,radix_id
from scripts.construct_leaf_gap_tree import _permute_zero_auxiliary_coefficients


def gauge(leaf,word):
    n=leaf['variables'];bits=tuple((word>>i)&1 for i in range(n));updated=dict(leaf)
    updated['coefficients']=restrict_coefficients(leaf['coefficients'],tuple((i,b,1-2*b) for i,b in enumerate(bits)),n)
    updated['selected_complement_gauge_word']=word
    updated['cell_chart_is_before_complement']=True
    for side in ('left','right'):
        old=leaf[side+'_weights'];updated[side+'_offset']=(leaf[side+'_offset']+sum(w*b for w,b in zip(old,bits)))%leaf['modulus']
        updated[side+'_weights']=tuple(((1-2*b)*w)%leaf['modulus'] for w,b in zip(old,bits))
    return updated


def shared_summary(payload):
    """Render without writes, allowing publication to preflight all metadata."""
    lines=['# Verified shared-decoder inverse leaf cores (generated; do not edit)',
        '# NOT the legacy disjoint L/R radix interface. Both linear decoders may use the SAME physical bit.',
        '# Counts exclude binary modulo adapters, factor-range constraints and minor embeddings.',
        '# No uniform linear compiler or global minimum is claimed. unit k can scale the right decoder without changing Q.',
        '# Fields: n k source_vars physical_vars aux maxQ maxh maxJ nnz edges max_degree shared_ports; two offsets and decoder weights.']
    for leaf in payload['entries']:
        m=leaf['metrics'];lines.append(
            f"n={leaf['modulus']} k=1 source_vars={leaf['source_variables']} physical_vars={leaf['variables']} aux=0 "
            f"maxQ={m['maxQ']} maxh={m['maxh']:g} maxJ={m['maxJ']:g} nnz={m['nnz']} edges={m['quadratic_terms']} "
            f"max_degree={m['max_degree']} shared_ports={m['shared_decoder_ports']} "
            f"Loffset={leaf['left_offset']} L={tuple(leaf['left_weights'])} "
            f"Roffset={leaf['right_offset']} R={tuple(leaf['right_weights'])}")
    for leaf in payload.get('binary_controller_variants',[]):
        m=metrics(leaf)
        lines.append(f"variant=binary-controller n={leaf['modulus']} k=1 physical_vars={leaf['variables']} aux=0 "
            f"maxQ={m['maxQ']} maxh={m['maxh']:g} maxJ={m['maxJ']:g} nnz={m['nnz']} "
            f"edges={m['quadratic_terms']} max_degree={m['max_degree']} "
            f"Loffset={leaf['left_offset']} L={tuple(leaf['left_weights'])} "
            f"Roffset={leaf['right_offset']} R={tuple(leaf['right_weights'])}")
    for leaf in payload.get('coefficient_frontier_variants',[]):
        m=metrics(leaf)
        tied=(f" forced_copies={leaf['forced_coordinate_copies']}"
              if 'forced_coordinate_copies' in leaf else '')
        lines.append(f"variant=coefficient-frontier n={leaf['modulus']} k=1 physical_vars={leaf['variables']} aux=0 "
            f"maxQ={m['maxQ']} maxh={m['maxh']:g} maxJ={m['maxJ']:g} nnz={m['nnz']} "
            f"edges={m['quadratic_terms']} max_degree={m['max_degree']}{tied} "
            f"Loffset={leaf['left_offset']} L={tuple(leaf['left_weights'])} "
            f"Roffset={leaf['right_offset']} R={tuple(leaf['right_weights'])}")
    for leaf in payload.get('adapter_frontier_variants',[]):
        m=metrics(leaf)
        lines.append(f"variant=adapter-frontier n={leaf['modulus']} k=1 physical_vars={leaf['variables']} aux=0 "
            f"maxQ={m['maxQ']} maxh={m['maxh']:g} maxJ={m['maxJ']:g} nnz={m['nnz']} "
            f"edges={m['quadratic_terms']} max_degree={m['max_degree']} "
            f"Loffset={leaf['left_offset']} L={tuple(leaf['left_weights'])} "
            f"Roffset={leaf['right_offset']} R={tuple(leaf['right_weights'])}")
    return '\n'.join(lines)+'\n'


def write_shared_summary(payload):
    atomic_text(SHARED_CATALOG.with_suffix('.txt'),shared_summary(payload))


def main():
    directory=ROOT/'research_results/compact_campaign_20261001/round244'
    source_path=directory/'parent_r9_common_pair.json';data=json.loads(source_path.read_text())
    choices=data['certificates']
    if data['status']!='complete' or len(choices)!=4:raise ValueError('expected completed verified controls')
    second=choices[1];n=second['variables']
    if n!=15 or second['modulus']!=1024:raise ValueError('finite1024 fifteen-port guard')
    verify_shared_leaf(second)
    c,l,pairs=_zero_auxiliary_terms(second['coefficients'],n)
    words=np.arange(1<<n,dtype=np.uint64);bits=((words[:,None]>>np.arange(n,dtype=np.uint64))&1).astype(np.int64)
    matrix=np.zeros((n,n),dtype=np.int64)
    for (i,j),v in pairs.items():matrix[i,j]=matrix[j,i]=v
    linear=(1-2*bits)*(bits@matrix+np.asarray(l))
    _,a=features(words,n);energy=a@np.asarray(second['coefficients'])
    radius=np.maximum(np.max(np.abs(linear),axis=1),np.maximum(energy,max(map(abs,pairs.values()))))
    candidates=[gauge(second,int(w)) for w in np.flatnonzero(radius==radius.min())]
    shared=min(candidates,key=lambda x:(metrics(x)['maxQ'],metrics(x)['nnz'],metrics(x)['L1']))
    shared['verification']=verify_shared_leaf(shared);shared['metrics']=metrics(shared)
    shared.update(source_variables=26,construction_type='verified two-state parent lift and exact exhaustive complement gauge',
        source_campaign=source_path.relative_to(ROOT).as_posix(),
        source_campaign_sha256=hashlib.sha256(source_path.read_bytes()).hexdigest(),
        complement_gauge_census_assignments=1<<n,global_minimality_proved=False)
    shared_payload=json.loads(SHARED_CATALOG.read_text());old_shared=next(e for e in shared_payload['entries'] if e['modulus']==1024)
    shared_score=lambda x:(x['variables'],x['auxiliary_bits'],metrics(x)['maxQ'],metrics(x)['nnz'],metrics(x)['L1'])
    shared_selected=shared_score(shared)<shared_score(old_shared)
    # Publish the better uncomplemented legacy COPY lift separately. Constant
    # offset ports make the strict2 shared gauge a DIFFERENT interface record.
    legacy_source=choices[0];compiled=compile_copy_compositional_leaf(legacy_source)
    p=ExistentialModularMultiplicationProblem(1024,1,tuple(compiled['left_basis']),tuple(compiled['right_basis']),_coverage_proved=True)
    witnesses=[]
    for word in compiled['verification']['all_zero_words']:
        b=tuple((word>>i)&1 for i in range(compiled['existing_variables']))
        if qubo_energy(compiled['coefficients'],b)!=0:raise AssertionError('compositional wrapper lost a zero')
        witnesses.append((p.residues(b),b,()))
    entries=load_modular_cache();old=entries[(1024,1,False)]
    candidate=cache_entry(p,compiled['coefficients'],witnesses);legacy_selected=cache_entry_score(candidate)<cache_entry_score(old)
    report=dict(shared_selected=shared_selected,shared_previous=metrics(old_shared),shared_current=metrics(shared),
        shared_variables=15,strict_shared_maxQ=int(radius.min()),gauge_minimum_count=int((radius==radius.min()).sum()),
        global_minimality_not_proved=True,legacy_selected=legacy_selected,
        legacy_before_score=cache_entry_score(old),legacy_candidate_score=cache_entry_score(candidate),
        shared_cube_assignments_verified=1<<15,legacy_cube_assignments_proved=1<<26,unit_pairs=512,
        source_sha256=hashlib.sha256(source_path.read_bytes()).hexdigest(),
        no_uniform_linear_family_proved=True,no_hardware_embedding_or_success_claim=True)
    if legacy_selected:
        entries[(1024,1,False)]=candidate;save_modular_cache(DEFAULT_MODULAR_CACHE,entries)
    shared_metadata_refresh=(not shared_selected and tuple(shared['coefficients'])==tuple(old_shared['coefficients'])
                             and 'selected_complement_gauge_word' not in old_shared)
    if shared_selected or shared_metadata_refresh:
        shared_payload['entries']=[shared if e['modulus']==1024 else e for e in shared_payload['entries']]
        if shared_selected:
            shared_payload.setdefault('subsequent_verified_promotions',[]).append(dict(modulus=1024,source=shared['source_campaign'],
                source_sha256=shared['source_campaign_sha256'],full_shared_cube_verified=True))
        atomic_json(SHARED_CATALOG,shared_payload);write_shared_summary(shared_payload)
    # Keep the minimum-width feasibility catalog synchronized, with an honest
    # unlinked supplement rather than fabricated global-tree ancestry.
    if cache_entry_score(entries[(1024,1,False)])==cache_entry_score(candidate):
        l=len(p.left_basis);r=len(p.right_basis)
        order=(*sorted(range(l),key=lambda i:(p.left_basis[i],i)),
               *(l+i for i in sorted(range(r),key=lambda i:(p.right_basis[i],i))))
        left=tuple(p.left_basis[i] for i in order[:l]);right=tuple(p.right_basis[i-l] for i in order[l:])
        q=_permute_zero_auxiliary_coefficients(compiled['coefficients'],order)
        renamed=ExistentialModularMultiplicationProblem(1024,1,left,right,_coverage_proved=True)
        renamed_zeros=[]
        for semantic,b,_ in witnesses:
            new_bits=tuple(b[i] for i in order)
            if renamed.residues(new_bits)!=semantic or qubo_energy(q,new_bits)!=0:raise AssertionError('canonical zero changed')
            renamed_zeros.append((semantic,new_bits,()))
        node=dict(id=pair_id(1024,left,right),modulus=1024,target=1,left_basis=left,right_basis=right,
            left_radix=radix_id(1024,left),right_radix=radix_id(1024,right),total_variables=26,
            auxiliary_bits=0,max_abs_coefficient=max(map(abs,q)),nnz=sum(v!=0 for v in q),
            l1=sum(map(abs,q)),coefficients=q,selected_rows=[],zero_witnesses=renamed_zeros,
            coordinate_canonical=True,method='verified finite1024 parent technology chart and COPY composition',
            parent=None,depth=0,provenance='verified-known-catalog-supplement',
            verification=dict(shared_assignments=1<<15,global_assignments_proved=1<<26,
                covered_semantics=512,compositional_integer_proof=True),uniform_width_recurrence_proved=False)
        tree=ROOT/'sat_qubo/data/qubo_mod_n_eq_k_feasibility_tree.json'
        tree_payload=json.loads(tree.read_text());tree_payload['nodes'].append(node)
        tree_payload=normalize_tree(tree_payload,str(tree))
        atomic_text(tree,json.dumps(tree_payload,indent=2)+'\n');atomic_text(tree.with_suffix('.txt'),summary(tree_payload))
        report.update(tree_nodes=tree_payload['node_count'],tree_status=tree_payload['status'],root_ancestry_invented=False)
    atomic_json(directory/'1024_shared_maxQ2_certificate.json',shared)
    atomic_json(directory/'1024_legacy_copy_certificate.json',compiled)
    report.update(main_sha256=hashlib.sha256(DEFAULT_MODULAR_CACHE.read_bytes()).hexdigest(),
                  shared_sha256=hashlib.sha256(SHARED_CATALOG.read_bytes()).hexdigest())
    report['shared_metadata_refresh']=shared_metadata_refresh
    promotion_path=directory/'1024_catalog_promotion.json'
    # Do not erase the historical before/after measurement on an idempotent
    # verifier rerun. Store that rerun's status separately.
    if promotion_path.exists() and not(shared_selected or legacy_selected):
        atomic_json(directory/'1024_catalog_reverification.json',report)
    else:atomic_json(promotion_path,report)
    print(json.dumps(report,indent=2))


if __name__=='__main__':main()
