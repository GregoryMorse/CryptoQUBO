"""Publish the source-pinned44-port32768 gain after exact zero-gauge polish."""
from pathlib import Path
import argparse
import copy
import json
import shutil
import sys
import xml.etree.ElementTree as ET
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT)not in sys.path:sys.path.insert(0,str(ROOT))
from compiler.certified_cell_gauge import best_zero_word_gauge
from sat_qubo.shared_inverse_leaf import (SHARED_CATALOG,verify_shared_leaf_certificate,metrics,
    inverse_leaf_fingerprint,shared_leaf_rank,compile_shared_inverse_leaf,residues)
from scripts.publish_signed_trit_circuit_gain import sha
from scripts.promote_round244_1024 import shared_summary
from scripts.generate_modular_feasibility_tree import atomic_text
from scripts.polish_streaming_fixed_leaf import atomic_json


def run(output,controls):
    output=output.resolve()
    if output.exists():raise ValueError('fresh immutable interval compaction publication required')
    tree=ET.parse(controls).getroot();cases=list(tree.iter('testcase'))
    if (len(cases)<635 or any(int(s.get('failures',0))or int(s.get('errors',0))for s in tree.iter('testsuite'))
            or sum('test_majority_polarity_ports'in c.get('classname','')for c in cases)<3
            or sum('test_certified_cell_gauge'in c.get('classname','')for c in cases)<3):
        raise ValueError('passing current exact polarity/gauge/full regression required')
    before='a3b4b3f7f7f742e37b8bb5b008a10b4742fa16f07a9f968cbac7dc1d1ee7e030'
    if sha(SHARED_CATALOG)!=before:raise ValueError('reviewed shared baseline changed')
    source=ROOT/'research_results/compact_campaign_20261001/round1964/compact.json'
    if sha(source)!='ca2a4416ae2893fb2b25a7fa0d26f090472d70a98423d21ede781d404a79cf23':
        raise ValueError('reviewed finite compaction source changed')
    discovery=json.loads(source.read_bytes());row=next(r for r in discovery['records']if r['label']=='reduce32768')
    raw=row['candidate'];raw['verification']=verify_shared_leaf_certificate(raw);m=metrics(raw)
    if ((raw['modulus'],raw['variables'],m['maxQ'],m['quadratic_terms'],m['nnz'],m['L1'])!=(32768,44,10,215,255,763)
            or raw['auxiliary_bits']or raw['verification']['unit_pairs']!=16384
            or raw['verification']['invalid_semantic_gap']!=1):
        raise ValueError('reviewed44-port arithmetic profile changed')
    payload=json.loads(SHARED_CATALOG.read_bytes());old=next(p for p in payload['entries']if p['modulus']==32768)
    if old['variables']!=45:raise ValueError('reviewed45-port predecessor changed')
    point,polish=best_zero_word_gauge(raw)
    if not shared_leaf_rank(point)<shared_leaf_rank(old)or point['metrics']['maxQ']>10:
        raise ValueError('new typed point does not improve the current entry')
    point.update(source_variables=44,source_variables_explanation='all physical shared-decoder leaf states counted',
        source_campaign=source.relative_to(ROOT).as_posix(),source_campaign_sha256=sha(source),
        source_campaign_selection='seven cells from zero-cost signed interval-wire enrichment',
        source_variable_count_before_compaction=45,zero_word_coordinate_polish=polish,
        independent_replay_receipt=output.relative_to(ROOT).as_posix(),reconstruction_uses_no_solver=True,
        discovery_was_finite_Gurobi_search=True,adapter_range_COPY_and_embedding_costs_excluded=True,
        global_minimality_proved=False,uniform_linear_recurrence_proved=False)
    stage=output.parent/'staged44_catalog.json'
    atomic_json(stage,dict(format='cryptoqubo.shared-inverse-leaf-catalog.v1',entries=[point]))
    loaded=compile_shared_inverse_leaf(32768,path=stage,coefficient_cap=10)
    if inverse_leaf_fingerprint(loaded)!=inverse_leaf_fingerprint(point):raise ValueError('staged API material changed')
    scaled=compile_shared_inverse_leaf(32768,target=3,path=stage)
    for word in loaded['verification']['all_zero_words']:
        x,y=residues(scaled,[(word>>i)&1 for i in range(44)])
        if x*y%32768!=3:raise ValueError('target3 transport changed a zero witness')
    names=('qubo_mod_n_eq_k.json','qubo_mod_n_eq_k.txt','qubo_mod_n_eq_k_maxQ2.json','qubo_mod_n_eq_k_maxQ2.txt',
        'qubo_mod_n_eq_k_valuation_recipes.json','qubo_mod_n_eq_k_valuation_recipes.txt',
        'qubo_mod_n_eq_k_shared_maxQ2.json','qubo_mod_n_eq_k_shared_maxQ2.txt')
    protected={name:sha(SHARED_CATALOG.with_name(name))for name in names}
    other=[p for p in payload['entries']if p['modulus']!=32768]
    metadata={k:copy.deepcopy(v)for k,v in payload.items()if k not in('entries','subsequent_verified_promotions')}
    payload['entries']=[point if p['modulus']==32768 else p for p in payload['entries']]
    payload.setdefault('subsequent_verified_promotions',[]).append(dict(modulus=32768,
        previous_variables=45,new_variables=44,receipt=output.relative_to(ROOT).as_posix(),
        construction='signed_interval_wire_seven_cell_lift',uniform_linear_recurrence_proved=False))
    rendered=shared_summary(payload);backup=output.parent/'catalog_before44';backup.mkdir(parents=True,exist_ok=False)
    for path in(SHARED_CATALOG,SHARED_CATALOG.with_suffix('.txt')):shutil.copy2(path,backup/path.name)
    if sha(SHARED_CATALOG)!=before:raise ValueError('concurrent catalog mutation')
    atomic_json(SHARED_CATALOG,payload);atomic_text(SHARED_CATALOG.with_suffix('.txt'),rendered)
    live=compile_shared_inverse_leaf(32768,coefficient_cap=10)
    if inverse_leaf_fingerprint(live)!=inverse_leaf_fingerprint(point):raise ValueError('published API material changed')
    current=json.loads(SHARED_CATALOG.read_bytes())
    if ([p for p in current['entries']if p['modulus']!=32768]!=other
            or {k:v for k,v in current.items()if k not in('entries','subsequent_verified_promotions')}!=metadata
            or protected!={name:sha(SHARED_CATALOG.with_name(name))for name in names}):
        raise ValueError('unrelated catalog entries/frontiers changed')
    atomic_json(output,dict(status='verified44_port32768_published',variables=44,previous_variables=45,
        metrics=point['metrics'],unit_pairs=16384,exact_invalid_semantic_gap=1,coordinate_polish=polish,
        source_sha256=sha(source),old_shared_sha256=before,new_shared_sha256=sha(SHARED_CATALOG),
        new_shared_TXT_sha256=sha(SHARED_CATALOG.with_suffix('.txt')),protected_catalog_hashes=protected,
        staged_and_live_API_and_target3_passed=True,uniform_linear_recurrence_proved=False,
        interface='shared affine decoder core; binary/range/COPY/embedding costs excluded'))
    print('PUBLISHED44',point['metrics'],polish,flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--output',type=Path,required=True)
    p.add_argument('--controls',type=Path,required=True);a=p.parse_args();run(a.output,a.controls)
