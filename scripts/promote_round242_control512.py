"""Publish the finite 512 control only after independent COPY/wrapper audits."""
from pathlib import Path
import sys
import json
import hashlib
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:sys.path.insert(0,str(ROOT))
from scripts.disjoint_shared_inverse_leaf import compile_finite_disjoint_leaf
from scripts.generate_qubo_mod_cache import cache_entry,cache_entry_score
from scripts.polish_streaming_fixed_leaf import atomic_json
from sat_qubo.modular_cache import DEFAULT_MODULAR_CACHE,load_modular_cache,save_modular_cache
from sat_qubo.modular_qubo import ExistentialModularMultiplicationProblem,qubo_energy
from scripts.construct_minimum_modular_feasibility_tree import pair_id,radix_id
from scripts.construct_leaf_gap_tree import _permute_zero_auxiliary_coefficients
from scripts.generate_modular_feasibility_tree import normalize_tree,summary,atomic_text


def main():
    directory=ROOT/'research_results/compact_campaign_20261001/round242'
    source_path=directory/'control512.json'
    source=json.loads(source_path.read_text())
    leaf=source['best_certificate']
    if source['status']!='verified_sat' or leaf['modulus']!=512 or leaf['variables']!=12:
        raise ValueError('only the independently reproduced finite512 control is supported')
    result=compile_finite_disjoint_leaf(leaf,independent_source_oracle=True)
    p=ExistentialModularMultiplicationProblem(512,1,tuple(result['left_basis']),
                                            tuple(result['right_basis']),_coverage_proved=True)
    witnesses=[]
    for word in result['verification']['all_zero_words']:
        bits=tuple((word>>i)&1 for i in range(result['existing_variables']))
        if qubo_energy(result['coefficients'],bits)!=0:raise AssertionError('wrapped zero energy changed')
        witnesses.append((p.residues(bits),bits,()))
    candidate=cache_entry(p,result['coefficients'],witnesses)
    entries=load_modular_cache();old=entries[(512,1,False)]
    before_hash=hashlib.sha256(DEFAULT_MODULAR_CACHE.read_bytes()).hexdigest()
    selected=cache_entry_score(candidate)<cache_entry_score(old)
    report=dict(selected=selected,before_score=cache_entry_score(old),candidate_score=cache_entry_score(candidate),
        source_sha256=hashlib.sha256(source_path.read_bytes()).hexdigest(),
        source_shared_variables=12,legacy_variables=22,unit_inverse_pairs=256,
        affine_source_assignments_verified=1<<20,global_assignments_compositionally_proved=1<<22,
        no_uniform_linear_recurrence_proved=True,no_hardware_success_claim=True,
        before_main_sha256=before_hash)
    if selected:
        entries[(512,1,False)]=candidate;save_modular_cache(DEFAULT_MODULAR_CACHE,entries)
        # Coordinate renaming is exact; never allocate a full22-bit feature matrix.
        l=len(p.left_basis);r=len(p.right_basis)
        order=(*sorted(range(l),key=lambda i:(p.left_basis[i],i)),
               *(l+i for i in sorted(range(r),key=lambda i:(p.right_basis[i],i))))
        left=tuple(p.left_basis[i] for i in order[:l]);right=tuple(p.right_basis[i-l] for i in order[l:])
        q=_permute_zero_auxiliary_coefficients(result['coefficients'],order)
        canonical=ExistentialModularMultiplicationProblem(512,1,left,right,_coverage_proved=True)
        renamed=[]
        for semantic,bits,_ in witnesses:
            new_bits=tuple(bits[i] for i in order)
            if canonical.residues(new_bits)!=semantic or qubo_energy(q,new_bits)!=0:
                raise AssertionError('canonical coordinate permutation changed a witness')
            renamed.append((semantic,new_bits,()))
        node=dict(id=pair_id(512,left,right),modulus=512,target=1,left_basis=left,right_basis=right,
            left_radix=radix_id(512,left),right_radix=radix_id(512,right),total_variables=22,
            auxiliary_bits=0,max_abs_coefficient=max(map(abs,q)),nnz=sum(v!=0 for v in q),
            l1=sum(map(abs,q)),coefficients=q,selected_rows=[],zero_witnesses=renamed,
            coordinate_canonical=True,method='verified finite512 whole-residual control and nonnegative COPY bridge',
            parent=None,depth=0,provenance='verified-known-catalog-supplement',
            verification=dict(shared_assignments=1<<12,affine_assignments=1<<20,
                global_assignments_proved=1<<22,covered_semantics=256,
                independent_source_oracles_agree=True,compositional_integer_proof=True),
            uniform_width_recurrence_proved=False)
        tree=ROOT/'sat_qubo/data/qubo_mod_n_eq_k_feasibility_tree.json'
        payload=json.loads(tree.read_text());payload['nodes'].append(node)
        payload=normalize_tree(payload,str(tree))
        atomic_text(tree,json.dumps(payload,indent=2)+'\n');atomic_text(tree.with_suffix('.txt'),summary(payload))
        report.update(tree_nodes=payload['node_count'],tree_status=payload['status'],root_ancestry_invented=False)
    report['after_main_sha256']=hashlib.sha256(DEFAULT_MODULAR_CACHE.read_bytes()).hexdigest()
    atomic_json(directory/'control512_promotion.json',report)
    print(json.dumps(report,indent=2))


if __name__=='__main__':main()
