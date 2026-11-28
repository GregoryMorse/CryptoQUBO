"""Publish a fully replayed new precision rung, never an unaudited receipt."""
from pathlib import Path
import argparse
import copy
import json
import shutil
import sys
import xml.etree.ElementTree as ET
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0,str(ROOT))
from compiler.affine_port_lift_certificate import attach
from sat_qubo.shared_inverse_leaf import (SHARED_CATALOG,SHARED_MAXQ2_CATALOG,
    verify_shared_leaf_certificate,compile_shared_inverse_leaf,metrics,inverse_leaf_fingerprint)
from scripts.publish_signed_trit_circuit_gain import sha
from scripts.promote_round244_1024 import shared_summary
from scripts.generate_modular_feasibility_tree import atomic_text
from scripts.polish_streaming_fixed_leaf import atomic_json


def run(output,controls):
    output=output.resolve()
    if output.exists():
        raise ValueError('fresh immutable typed-lift publication receipt required')
    root=ET.parse(controls).getroot();suites=list(root.iter('testsuite'))
    if (not suites or any(int(s.get('errors',0)) or int(s.get('failures',0)) for s in suites)
            or sum('test_affine_port_lift_certificate' in t.get('classname','') for t in root.iter('testcase'))<6):
        raise ValueError('full passing panel including typed lift tamper controls required')
    expected_shared='b29057ad4e429c323575ace07075d53ee98b04c0704176e84be4937360a65c33'
    if sha(SHARED_CATALOG)!=expected_shared:
        raise ValueError('reviewed prepublication shared catalog changed')
    source=ROOT/'research_results/compact_campaign_20261001/round1938/gurobi16384.json'
    if sha(source)!='a3c806751a9406ad1a2278860454445ea679b73e8502bc366a82ae4d77cf9405':
        raise ValueError('reviewed exact discovery source changed')
    original=json.loads(source.read_bytes())
    if original['status']!='exact_sparse_cell_lift_positive':
        raise ValueError('source-bound exact positive required')
    point=attach(original['parent'],original['candidate'])
    point['verification']=verify_shared_leaf_certificate(point);point['metrics']=metrics(point)
    met=point['metrics'];proof=point['verification']
    if ((point['modulus'],point['variables'],point['auxiliary_bits'],met['maxQ'],met['quadratic_terms'],met['nnz'],met['L1'])
            !=(16384,36,0,9,140,172,455) or proof['unit_pairs']!=8192 or proof['invalid_semantic_gap']!=1):
        raise ValueError('reviewed finite16384 result or exact arithmetic proof changed')
    point.update(source_variables=point['variables'],immediate_parent_variables=original['parent']['variables'],
        source_variables_explanation='physical compiled leaf size before external adapters; not disjoint input blocks',
        source_campaign=source.relative_to(ROOT).as_posix(),source_campaign_sha256=sha(source),
        independent_replay_receipt=output.relative_to(ROOT).as_posix(),
        source_parent_unit_pairs=4096,new_count_states=6,new_free_unit_input_bits=1,
        discovery_solver='Gurobi fixed-cell selection, no QUBO coefficient search',
        reconstruction_uses_no_solver=True,uniform_linear_recurrence_proved=False,global_minimality_proved=False,
        five_cell_search='65sec timeout without incumbent; NOT infeasible',
        adapter_range_COPY_and_embedding_costs_excluded=True)
    # Test the ACTUAL catalog API before mutating the public file.
    staged=output.parent/'staged_single_leaf_catalog.json'
    atomic_json(staged,dict(format='cryptoqubo.shared-inverse-leaf-catalog.v1',entries=[point]))
    loaded=compile_shared_inverse_leaf(16384,path=staged)
    if inverse_leaf_fingerprint(loaded)!=inverse_leaf_fingerprint(point) or loaded['verification']['unit_pairs']!=8192:
        raise ValueError('staged finite leaf API or certificate failed')
    scaled=compile_shared_inverse_leaf(16384,target=3,path=staged)
    for word in loaded['verification']['all_zero_words']:
        x,y=((scaled[s+'_offset']+sum(v*(word>>i&1) for i,v in enumerate(scaled[s+'_weights'])))%16384
             for s in ('left','right'))
        if x*y%16384!=3:
            raise ValueError('staged target scaling loses an arithmetic witness')
    payload=json.loads(SHARED_CATALOG.read_bytes());old_entries=copy.deepcopy(payload['entries'])
    if any(p['modulus']==16384 for p in payload['entries']):
        raise ValueError('new modulus already present; a new review is required')
    protected_names=('qubo_mod_n_eq_k.json','qubo_mod_n_eq_k.txt',
        'qubo_mod_n_eq_k_maxQ2.json','qubo_mod_n_eq_k_maxQ2.txt',
        'qubo_mod_n_eq_k_valuation_recipes.json','qubo_mod_n_eq_k_valuation_recipes.txt',
        SHARED_MAXQ2_CATALOG.name,SHARED_MAXQ2_CATALOG.with_suffix('.txt').name)
    protected={name:sha(SHARED_CATALOG.with_name(name)) for name in protected_names}
    payload['entries']=sorted([*payload['entries'],point],key=lambda p:p['modulus'])
    payload.setdefault('subsequent_verified_promotions',[]).append(dict(
        new_shared_moduli=[16384],construction='typed_parent_plus_integer_affine_virtual_cell_lift',
        existing_entries_changed=[],maxQ2_changed=[],receipt=output.relative_to(ROOT).as_posix(),
        uniform_linear_recurrence_proved=False))
    rendered=shared_summary(payload)
    backup=output.parent/'catalog_before_16384_lift';backup.mkdir(parents=True,exist_ok=False)
    for path in (SHARED_CATALOG,SHARED_CATALOG.with_suffix('.txt')):
        shutil.copy2(path,backup/path.name)
    if sha(SHARED_CATALOG)!=expected_shared:
        raise ValueError('concurrent catalog mutation detected')
    atomic_json(SHARED_CATALOG,payload);atomic_text(SHARED_CATALOG.with_suffix('.txt'),rendered)
    compiled=compile_shared_inverse_leaf(16384,coefficient_cap=9)
    if inverse_leaf_fingerprint(compiled)!=inverse_leaf_fingerprint(point):
        raise ValueError('published cap9 API changed material')
    current=json.loads(SHARED_CATALOG.read_bytes())
    if [p for p in current['entries'] if p['modulus']!=16384]!=old_entries:
        raise ValueError('existing primary entries changed')
    if protected!={name:sha(SHARED_CATALOG.with_name(name)) for name in protected_names}:
        raise ValueError('protected disjoint/valuation/Q2 catalogs changed')
    atomic_json(output,dict(status='verified_typed16384_cell_lift_published',
        modulus=16384,modulus_bits=14,variables=36,auxiliary_bits=0,metrics=met,
        unit_pairs=8192,invalid_semantic_gap=1,
        independent_quadratic_basis_identity_points=proof['independent_quadratic_basis_identity_points'],
        API_canonical_cap9_and_target3_passed=True,reconstruction_solver_free=True,
        old_shared_sha256=expected_shared,new_shared_sha256=sha(SHARED_CATALOG),
        new_shared_txt_sha256=sha(SHARED_CATALOG.with_suffix('.txt')),
        protected_catalog_hashes_unchanged=protected,all_previous_primary_entries_unchanged=True,
        source_sha256=sha(source),uniform_linear_recurrence_proved=False,
        NOT_16384_bit_factoring=True,adapter_range_COPY_and_embedding_costs_excluded=True))
    print('PUBLISHED_TYPED16384',met,'unit_pairs',8192,flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--output',type=Path,required=True)
    p.add_argument('--controls',type=Path,required=True);a=p.parse_args();run(a.output,a.controls)
