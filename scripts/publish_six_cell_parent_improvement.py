"""Reviewed same-variable coefficient improvement from the parent portfolio."""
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
from sat_qubo.shared_inverse_leaf import (SHARED_CATALOG,SHARED_MAXQ2_CATALOG,metrics,
    shared_leaf_rank,verify_shared_leaf_certificate,compile_shared_inverse_leaf,inverse_leaf_fingerprint,residues)
from scripts.publish_signed_trit_circuit_gain import sha
from scripts.promote_round244_1024 import shared_summary
from scripts.generate_modular_feasibility_tree import atomic_text
from scripts.polish_streaming_fixed_leaf import atomic_json


def run(output,controls):
    output=output.resolve()
    if output.exists():
        raise ValueError('fresh immutable six-cell improvement receipt required')
    suites=ET.parse(controls).getroot();cases=list(suites.iter('testcase'))
    if (any(int(s.get('errors',0)) or int(s.get('failures',0)) for s in suites.iter('testsuite'))
            or sum('test_fixed_cell_portfolio' in t.get('classname','') for t in cases)<2
            or sum('test_affine_port_lift_certificate' in t.get('classname','') for t in cases)<7):
        raise ValueError('full passing current portfolio and typed-certificate tests required')
    expected='3f36c587b6c122bffa42ea30e78937945cd715ea1ced4caabbfdd01c58b2b7cc'
    if sha(SHARED_CATALOG)!=expected:
        raise ValueError('reviewed catalog baseline changed')
    source=ROOT/'research_results/compact_campaign_20261001/round1950/parents16384.json'
    if sha(source)!='3836f8c32d89dc46d854d094ee49e01e8794034a18397db1307319e2a12de210':
        raise ValueError('reviewed source portfolio changed')
    report=json.loads(source.read_bytes())
    if report['status']!='six_cell_parent_portfolio_independently_verified':
        raise ValueError('verified parent portfolio required')
    point=copy.deepcopy(min((r['candidate'] for r in report['records']),key=shared_leaf_rank))
    point['verification']=verify_shared_leaf_certificate(point);point['metrics']=metrics(point)
    met=point['metrics'];proof=point['verification']
    if ((point['modulus'],point['variables'],point['auxiliary_bits'],met['maxQ'],met['quadratic_terms'],met['nnz'],met['L1'])
            !=(16384,36,0,7,134,165,384) or proof['unit_pairs']!=8192 or proof['invalid_semantic_gap']!=1):
        raise ValueError('reviewed36/Q7 arithmetic point changed')
    payload=json.loads(SHARED_CATALOG.read_bytes())
    old=next(p for p in payload['entries'] if p['modulus']==16384)
    if old['variables']!=36 or metrics(old)['maxQ']!=9 or not shared_leaf_rank(point)<shared_leaf_rank(old):
        raise ValueError('candidate does not strictly improve the reviewed same-size primary')
    point.update(source_variables=36,immediate_parent_variables=29,
        source_variables_explanation='physical compiled leaf before adapters; NOT disjoint source inputs',
        source_campaign=source.relative_to(ROOT).as_posix(),source_campaign_sha256=sha(source),
        independent_replay_receipt=output.relative_to(ROOT).as_posix(),
        reconstruction_uses_no_solver=True,uniform_linear_recurrence_proved=False,
        global_minimality_proved=False,coefficient_optimality_proved=False,
        new_count_states=6,new_free_unit_input_bits=1,
        adapter_range_COPY_and_embedding_costs_excluded=True)
    staged=output.parent/'staged_improved_catalog.json'
    atomic_json(staged,dict(format='cryptoqubo.shared-inverse-leaf-catalog.v1',entries=[point]))
    loaded=compile_shared_inverse_leaf(16384,path=staged,coefficient_cap=7)
    if inverse_leaf_fingerprint(loaded)!=inverse_leaf_fingerprint(point):
        raise ValueError('staged cap7 API changed material')
    scaled=compile_shared_inverse_leaf(16384,target=3,path=staged)
    if any(residues(scaled,[(w>>i)&1 for i in range(36)])[0]*residues(scaled,[(w>>i)&1 for i in range(36)])[1]%16384!=3
           for w in loaded['verification']['all_zero_words']):
        raise ValueError('staged scaled-target API lost a witness')
    protected_names=('qubo_mod_n_eq_k.json','qubo_mod_n_eq_k.txt','qubo_mod_n_eq_k_maxQ2.json','qubo_mod_n_eq_k_maxQ2.txt',
        'qubo_mod_n_eq_k_valuation_recipes.json','qubo_mod_n_eq_k_valuation_recipes.txt',
        SHARED_MAXQ2_CATALOG.name,SHARED_MAXQ2_CATALOG.with_suffix('.txt').name)
    protected={n:sha(SHARED_CATALOG.with_name(n)) for n in protected_names}
    unrelated={k:copy.deepcopy(v) for k,v in payload.items() if k not in ('entries','subsequent_verified_promotions')}
    old_other=[p for p in payload['entries'] if p['modulus']!=16384]
    payload['entries']=[point if p['modulus']==16384 else p for p in payload['entries']]
    payload.setdefault('subsequent_verified_promotions',[]).append(dict(
        changed_shared_moduli=[16384],old_variables=36,new_variables=36,old_maxQ=9,new_maxQ=7,
        construction='fixed_cardinality_parent_diversity',receipt=output.relative_to(ROOT).as_posix(),
        uniform_linear_recurrence_proved=False))
    rendered=shared_summary(payload);backup=output.parent/'catalog_before36Q7'
    backup.mkdir(parents=True,exist_ok=False)
    for path in (SHARED_CATALOG,SHARED_CATALOG.with_suffix('.txt')):
        shutil.copy2(path,backup/path.name)
    if sha(SHARED_CATALOG)!=expected:
        raise ValueError('concurrent catalog mutation')
    atomic_json(SHARED_CATALOG,payload);atomic_text(SHARED_CATALOG.with_suffix('.txt'),rendered)
    for cap in (None,7,9):
        compiled=compile_shared_inverse_leaf(16384,coefficient_cap=cap)
        if inverse_leaf_fingerprint(compiled)!=inverse_leaf_fingerprint(point):
            raise ValueError('published coefficient selection changed material')
    current=json.loads(SHARED_CATALOG.read_bytes())
    if ([p for p in current['entries'] if p['modulus']!=16384]!=old_other
            or {k:v for k,v in current.items() if k not in ('entries','subsequent_verified_promotions')}!=unrelated
            or protected!={n:sha(SHARED_CATALOG.with_name(n)) for n in protected_names}):
        raise ValueError('unrelated or protected catalog content changed')
    atomic_json(output,dict(status='verified36Q7_parent_improvement_published',modulus=16384,modulus_bits=14,
        variables=36,auxiliary_bits=0,old_metrics=metrics(old),new_metrics=met,
        unit_pairs=8192,exact_invalid_gap=1,API_default_cap7_cap9_target3_passed=True,
        old_shared_sha256=expected,new_shared_sha256=sha(SHARED_CATALOG),new_shared_txt_sha256=sha(SHARED_CATALOG.with_suffix('.txt')),
        protected_catalog_hashes_unchanged=protected,all_other_entries_and_frontiers_unchanged=True,
        uniform_linear_recurrence_proved=False,adapter_range_COPY_and_embedding_costs_excluded=True))
    print('PUBLISHED_36Q7',met,flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--output',type=Path,required=True)
    p.add_argument('--controls',type=Path,required=True);a=p.parse_args();run(a.output,a.controls)
