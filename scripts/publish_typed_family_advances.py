"""Reviewed transaction:36/Q6 at16384 and the new45/Q10 cascaded32768 leaf."""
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
from compiler.certified_cell_gauge import gauged_lift
from sat_qubo.shared_inverse_leaf import (SHARED_CATALOG,SHARED_MAXQ2_CATALOG,metrics,shared_leaf_rank,
    verify_shared_leaf_certificate,compile_shared_inverse_leaf,inverse_leaf_fingerprint,residues)
from scripts.publish_signed_trit_circuit_gain import sha
from scripts.promote_round244_1024 import shared_summary
from scripts.generate_modular_feasibility_tree import atomic_text
from scripts.polish_streaming_fixed_leaf import atomic_json


def run(output,controls):
    output=output.resolve()
    if output.exists():raise ValueError('fresh immutable combined publication receipt required')
    tree=ET.parse(controls).getroot();cases=list(tree.iter('testcase'))
    if (not cases or any(int(s.get('failures',0)) or int(s.get('errors',0)) for s in tree.iter('testsuite'))
            or sum('test_certified_cell_gauge' in t.get('classname','') for t in cases)<2
            or sum('test_cascaded_port_dyadic_lift' in t.get('classname','') for t in cases)<4):
        raise ValueError('passing current gauge/cascade/full regression controls required')
    expected='6a15c1300fc688abdf9a76819a898c92c1689ead58b746d36bc06652f87ae395'
    if sha(SHARED_CATALOG)!=expected:raise ValueError('reviewed shared catalog baseline changed')
    base=ROOT/'research_results/compact_campaign_20261001'
    gauge_path=base/'round1958/oriented16384.json';cascade_path=base/'round1956/cascade32768.json'
    if (sha(gauge_path)!='f0d336c5b641b7d9583d55858e904e8a1300847bf8252d41445d99b9d2090ba8'
            or sha(cascade_path)!='814843bf789dbcffb35e67db070ecf413f2e8efb0f5aeccfc929824e2cf41d06'):
        raise ValueError('reviewed arithmetic discovery source changed')
    gauge=json.loads(gauge_path.read_bytes());cascade=json.loads(cascade_path.read_bytes())
    if gauge['status']!='exact_zero_gauge_typed_lift_verified':raise ValueError('verified gauge source required')
    payload=json.loads(SHARED_CATALOG.read_bytes());old=next(p for p in payload['entries'] if p['modulus']==16384)
    if any(p['modulus']==32768 for p in payload['entries']):raise ValueError('new modulus already present')
    if inverse_leaf_fingerprint(old)!=gauge['source_fingerprint']:raise ValueError('gauge source differs from current primary')
    p14=copy.deepcopy(gauge['candidate']);replayed=gauged_lift(old,gauge['gauge_word'])
    if (inverse_leaf_fingerprint(replayed)!=inverse_leaf_fingerprint(p14)
            or replayed['certified_cell_program']!=p14['certified_cell_program']):
        raise ValueError('source-bound coordinate gauge reconstruction changed')
    positives=[r for r in cascade['records'] if r.get('candidate')]
    if len(positives)!=1:raise ValueError('one explicitly reviewed new cascaded point required')
    p15=copy.deepcopy(positives[0]['candidate'])
    profiles=[(p14,(16384,36,6,134,165,386),8192),(p15,(32768,45,10,208,249,728),16384)]
    for point,wanted,count in profiles:
        point['verification']=verify_shared_leaf_certificate(point);point['metrics']=metrics(point);m=point['metrics']
        if ((point['modulus'],point['variables'],m['maxQ'],m['quadratic_terms'],m['nnz'],m['L1'])!=wanted
                or point['auxiliary_bits'] or point['verification']['unit_pairs']!=count
                or point['verification']['invalid_semantic_gap']!=1):
            raise ValueError('reviewed combined arithmetic profile changed')
        point.update(source_variables=point['variables'],source_variables_explanation='physical leaf only; NOT disjoint original inputs',
            independent_replay_receipt=output.relative_to(ROOT).as_posix(),
            reconstruction_uses_no_solver=True,global_minimality_proved=False,uniform_linear_recurrence_proved=False,
            adapter_range_COPY_and_embedding_costs_excluded=True)
    if not shared_leaf_rank(p14)<shared_leaf_rank(old):raise ValueError('36/Q6 does not improve36/Q7')
    p14.update(source_campaign=gauge_path.relative_to(ROOT).as_posix(),source_campaign_sha256=sha(gauge_path),
        coefficient_cap_optimal_only_for_fixed_complement_class=True,
        invariant_pair_coefficient_lower_bound=6,global_encoding_coefficient_optimality_proved=False)
    p15.update(source_campaign=cascade_path.relative_to(ROOT).as_posix(),source_campaign_sha256=sha(cascade_path),
        immediate_parent_variables=36,parent_modulus=16384,parent_branch_maxQ=9,
        parent_is_archived_verified_branch_NOT_current_primary=True,
        borrowed_prefix_states=1,active_continuation_states=7,new_free_unit_input_bits=1,
        all45_physical_ports_included=True,coefficient_optimality_proved=False)
    staged=output.parent/'staged_family_catalog.json'
    atomic_json(staged,dict(format='cryptoqubo.shared-inverse-leaf-catalog.v1',entries=[p14,p15]))
    API=[]
    for point,cap,count in ((p14,6,8192),(p15,10,16384)):
        modulus=point['modulus'];loaded=compile_shared_inverse_leaf(modulus,path=staged,coefficient_cap=cap)
        if inverse_leaf_fingerprint(loaded)!=inverse_leaf_fingerprint(point):raise ValueError('staged canonical API material changed')
        scaled=compile_shared_inverse_leaf(modulus,target=3,path=staged)
        for word in loaded['verification']['all_zero_words']:
            x,y=residues(scaled,[(word>>i)&1 for i in range(point['variables'])])
            if x*y%modulus!=3:raise ValueError('scaled-target API changed a valid witness')
        API.append(dict(modulus=modulus,cap=cap,variables=point['variables'],unit_pairs=count,target3_passed=True))
    names=('qubo_mod_n_eq_k.json','qubo_mod_n_eq_k.txt','qubo_mod_n_eq_k_maxQ2.json','qubo_mod_n_eq_k_maxQ2.txt',
        'qubo_mod_n_eq_k_valuation_recipes.json','qubo_mod_n_eq_k_valuation_recipes.txt',
        SHARED_MAXQ2_CATALOG.name,SHARED_MAXQ2_CATALOG.with_suffix('.txt').name)
    protected={name:sha(SHARED_CATALOG.with_name(name)) for name in names}
    old_other=[p for p in payload['entries'] if p['modulus']!=16384]
    unchanged={k:copy.deepcopy(v) for k,v in payload.items() if k not in ('entries','subsequent_verified_promotions')}
    payload['entries']=sorted([*[p14 if p['modulus']==16384 else p for p in payload['entries']],p15],key=lambda p:p['modulus'])
    payload.setdefault('subsequent_verified_promotions',[]).append(dict(
        changed_shared_moduli=[16384],new_shared_moduli=[32768],
        construction='proof_carrying_gauge_and_borrowed_branch_cascade',
        receipt=output.relative_to(ROOT).as_posix(),uniform_linear_recurrence_proved=False))
    rendered=shared_summary(payload);backup=output.parent/'catalog_before_family_advances';backup.mkdir(parents=True,exist_ok=False)
    for path in (SHARED_CATALOG,SHARED_CATALOG.with_suffix('.txt')):shutil.copy2(path,backup/path.name)
    if sha(SHARED_CATALOG)!=expected:raise ValueError('concurrent catalog mutation')
    atomic_json(SHARED_CATALOG,payload);atomic_text(SHARED_CATALOG.with_suffix('.txt'),rendered)
    for point,cap,_ in ((p14,6,8192),(p15,10,16384)):
        loaded=compile_shared_inverse_leaf(point['modulus'],coefficient_cap=cap)
        if inverse_leaf_fingerprint(loaded)!=inverse_leaf_fingerprint(point):raise ValueError('published API changed material')
    current=json.loads(SHARED_CATALOG.read_bytes())
    if ([p for p in current['entries'] if p['modulus'] not in (16384,32768)]!=old_other
            or {k:v for k,v in current.items() if k not in ('entries','subsequent_verified_promotions')}!=unchanged
            or protected!={n:sha(SHARED_CATALOG.with_name(n)) for n in names}):
        raise ValueError('unrelated catalog entries/frontiers changed')
    atomic_json(output,dict(status='verified_typed_family_advances_published',
        points=[dict(modulus=p['modulus'],modulus_bits=p['modulus'].bit_length()-1,variables=p['variables'],auxiliary_bits=0,
                     metrics=p['metrics'],unit_pairs=p['verification']['unit_pairs'],exact_invalid_gap=1) for p in (p14,p15)],
        API_checks=API,old_shared_sha256=expected,new_shared_sha256=sha(SHARED_CATALOG),
        new_shared_txt_sha256=sha(SHARED_CATALOG.with_suffix('.txt')),protected_catalog_hashes_unchanged=protected,
        unrelated_primary_entries_and_frontiers_unchanged=True,uniform_linear_recurrence_proved=False,
        factor_range_binary_adapter_COPY_embedding_costs_excluded=True))
    print('PUBLISHED_FAMILY_ADVANCES',[(p['modulus'],p['variables'],p['metrics']) for p in (p14,p15)],flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--output',type=Path,required=True)
    p.add_argument('--controls',type=Path,required=True);a=p.parse_args();run(a.output,a.controls)
