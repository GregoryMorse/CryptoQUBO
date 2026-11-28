#!/usr/bin/env python3
"""Promote ONLY the independently verified finite4096 folded-cell constructor.

This is not a generic trust flag for large flat research certificates. The
library sparse20-bit oracle, COPY composition, complete unit coverage and
exact four-port wrapper identities run before cache or tree mutation.
"""
from __future__ import annotations
import argparse
import hashlib
import json
from pathlib import Path
import sys

ROOT=Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:sys.path.insert(0,str(ROOT))
from sat_qubo.dyadic_terminal_fold_qubo import CELL_FILE,compile_zero_offset,verify_cell
from sat_qubo.modular_cache import DEFAULT_MODULAR_CACHE,load_modular_cache,save_modular_cache
from scripts.generate_qubo_mod_cache import cache_entry,cache_entry_score,reject_inefficient_entries
from scripts.construct_minimum_modular_feasibility_tree import pair_id,radix_id
from scripts.construct_leaf_gap_tree import _permute_zero_auxiliary_coefficients
from scripts.generate_modular_feasibility_tree import normalize_tree,summary,atomic_text
from scripts.summarize_integer_rechart_progress import metrics


def promote(cache=DEFAULT_MODULAR_CACHE,tree=ROOT/'sat_qubo/data/qubo_mod_n_eq_k_feasibility_tree.json'):
    data=json.loads(CELL_FILE.read_text());cell=tuple(data['entries'][0]['coefficients'])
    audit=verify_cell(cell);p,e=compile_zero_offset(cell)
    entries=load_modular_cache(cache);before_hash=hashlib.sha256(cache.read_bytes()).hexdigest()
    key=(4096,1,False);old=entries.get(key);candidate=cache_entry(p,e.coefficients,e.zero_witnesses)
    selected=old is None or cache_entry_score(candidate)<cache_entry_score(old)
    if selected:entries[key]=candidate
    reject_inefficient_entries(entries);save_modular_cache(cache,entries)
    # The generic tree helper re-enumerates its cube while canonicalizing.
    # DO NOT call it at width36: the complete proof above is compositional.
    # Rename coordinates coefficientwise, and independently check every
    # transformed witness. This does not introduce a generic trust flag.
    left_order=tuple(sorted(range(24),key=lambda i:(p.left_basis[i],i)))
    right_order=tuple(sorted(range(12),key=lambda i:(p.right_basis[i],i)))
    permutation=(*left_order,*(24+i for i in right_order))
    left=tuple(p.left_basis[i] for i in left_order);right=tuple(p.right_basis[i] for i in right_order)
    q=_permute_zero_auxiliary_coefficients(e.coefficients,permutation)
    from sat_qubo.modular_qubo import ExistentialModularMultiplicationProblem,qubo_energy
    renamed=ExistentialModularMultiplicationProblem(4096,1,left,right,_coverage_proved=True)
    witnesses=[]
    for semantic,bits,_ in e.zero_witnesses:
        new_bits=tuple(bits[i] for i in permutation)
        if renamed.residues(new_bits)!=semantic or qubo_energy(q,new_bits)!=0:
            raise AssertionError('coordinate permutation changed a certified zero')
        witnesses.append((semantic,new_bits,()))
    node=dict(id=pair_id(4096,left,right),modulus=4096,target=1,left_basis=left,right_basis=right,
        left_radix=radix_id(4096,left),right_radix=radix_id(4096,right),total_variables=36,
        auxiliary_bits=0,max_abs_coefficient=max(map(abs,q)),nnz=sum(v!=0 for v in q),l1=sum(map(abs,q)),
        coefficients=q,selected_rows=[],zero_witnesses=witnesses,coordinate_canonical=True,
        method='verified finite collective terminal-fold cell with exact coordinate permutation')
    node.update(parent=None,depth=0,provenance='verified-known-catalog-supplement',
        verification=dict(cell_assignments=audit['assignments'],cell_invalid_gap=audit['invalid_gap'],
            covered_semantics=2048,global_assignments_proved=1<<36,
            compositional_integer_proof=True,full36_bit_feature_matrix_allocated=False),
        uniform_width_recurrence_proved=False)
    source=json.loads(tree.read_text(encoding='utf-8'));source['nodes'].append(node)
    source['scope']['finite_terminal_fold4096']=dict(
        root_ancestry_invented=False,complete_population_proved=False,
        proof='complete20-bit integer cell,11 COPYs,4 coefficientwise wrapper restrictions,2048 unit pairs')
    payload=normalize_tree(source,str(tree))
    atomic_text(tree,json.dumps(payload,indent=2)+'\n');atomic_text(tree.with_suffix('.txt'),summary(payload))
    return dict(format='cryptoqubo.finite-terminal-fold-promotion.v1',selected=selected,
        previous=None if old is None else metrics(old),current=metrics(entries[key]),
        source_cell=CELL_FILE.as_posix(),source_cell_sha256=hashlib.sha256(CELL_FILE.read_bytes()).hexdigest(),
        before_main_sha256=before_hash,after_main_sha256=hashlib.sha256(cache.read_bytes()).hexdigest(),
        tree_status=payload['status'],tree_nodes=payload['node_count'],root_ancestry_invented=False,
        exact_integer_cell_assignments=audit['assignments'],semantic_unit_pairs=2048,
        global_variables=36,auxiliary_bits=0,uniform_linear_recurrence_proved=False,
        no_hardware_embedding_or_success_claim=True)


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__);parser.add_argument('--cache',type=Path,default=DEFAULT_MODULAR_CACHE)
    parser.add_argument('--tree',type=Path,default=ROOT/'sat_qubo/data/qubo_mod_n_eq_k_feasibility_tree.json')
    parser.add_argument('--report',type=Path,required=True);args=parser.parse_args()
    result=promote(args.cache,args.tree);atomic_text(args.report,json.dumps(result,indent=2)+'\n')
    print(json.dumps(result,indent=2))
