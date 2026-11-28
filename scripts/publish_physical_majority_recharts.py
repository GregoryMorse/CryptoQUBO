"""Publish solver-free physical-majority rechart gains with portable proofs."""
from pathlib import Path
import argparse
import copy
import json
import shutil
import sys
import xml.etree.ElementTree as ET
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT)not in sys.path:sys.path.insert(0,str(ROOT))
from sat_qubo.shared_inverse_leaf import (SHARED_CATALOG,verify_shared_leaf_certificate,metrics,
    inverse_leaf_fingerprint,shared_leaf_rank,compile_shared_inverse_leaf,residues)
from scripts.publish_signed_trit_circuit_gain import sha
from scripts.promote_round244_1024 import shared_summary
from scripts.generate_modular_feasibility_tree import atomic_text
from scripts.polish_streaming_fixed_leaf import atomic_json


def run(output,controls):
    output=output.resolve()
    if output.exists():raise ValueError('fresh immutable physical-rechart publication required')
    tree=ET.parse(controls).getroot();cases=list(tree.iter('testcase'))
    if (len(cases)<651 or any(int(s.get('failures',0))or int(s.get('errors',0))for s in tree.iter('testsuite'))
            or sum('test_majority_state_rechart'in c.get('classname','')for c in cases)<9):
        raise ValueError('passing current rechart/threshold/full compiler controls required')
    before='7a1981f959296683c41dca3e12f51bd34e1d05f017e007ab59b1a5f841ed425d'
    if sha(SHARED_CATALOG)!=before:raise ValueError('reviewed shared baseline changed')
    path=ROOT/'research_results/compact_campaign_20261001/round1974/recharts.json'
    if sha(path)!='e0ad84fdebb65dee4be9ffa3778bd43868cc4e97581a3fb646f4d1b78fcc5ee0':
        raise ValueError('reviewed physical-majority rechart source changed')
    discovery=json.loads(path.read_bytes());payload=json.loads(SHARED_CATALOG.read_bytes())
    if discovery['status']!='physical_majority_rechart_search_complete':raise ValueError('completed rechart source required')
    points=[];profiles={16384:(36,6,161,129,358,8192),32768:(44,8,244,205,642,16384)}
    for row in discovery['records']:
        modulus=row['modulus'];point=copy.deepcopy(row['candidate'])
        if row['status']!='exact_physical_majority_rechart_verified'or modulus not in profiles:
            raise ValueError('one reviewed exact source per modulus required')
        old=next(p for p in payload['entries']if p['modulus']==modulus)
        if inverse_leaf_fingerprint(old)!=row['source_fingerprint']:raise ValueError('rechart source differs from current primary')
        point['verification']=verify_shared_leaf_certificate(point);point['metrics']=metrics(point);m=point['metrics']
        if ((point['variables'],m['maxQ'],m['nnz'],m['quadratic_terms'],m['L1'],point['verification']['unit_pairs'])!=profiles[modulus]
                or point['auxiliary_bits']or point['verification']['invalid_semantic_gap']!=1
                or not shared_leaf_rank(point)<shared_leaf_rank(old)):
            raise ValueError('reviewed exact physical-rechart profile changed or fails to improve')
        point.update(source_variables=point['variables'],source_variables_explanation='all shared-decoder leaf physical states',
            source_campaign=path.relative_to(ROOT).as_posix(),source_campaign_sha256=sha(path),
            transformation_search='exact solver-free greedy physical majority polarity and zero-gauge search',
            transformation_discovery_uses_no_solver=True,reconstruction_uses_no_solver=True,
            underlying_finite_inverse_leaf_was_NOT_synthesized_solver_free=True,
            independent_replay_receipt=output.relative_to(ROOT).as_posix(),
            global_minimality_proved=False,coefficient_optimality_proved=False,
            uniform_linear_recurrence_proved=False,adapter_range_COPY_and_embedding_costs_excluded=True)
        points.append(point)
    if {p['modulus']for p in points}!={16384,32768}:raise ValueError('both reviewed points required')
    stage=output.parent/'staged_recharted_catalog.json'
    atomic_json(stage,dict(format='cryptoqubo.shared-inverse-leaf-catalog.v1',entries=points))
    API=[]
    for point in points:
        modulus=point['modulus'];cap=point['metrics']['maxQ']
        loaded=compile_shared_inverse_leaf(modulus,path=stage,coefficient_cap=cap)
        if inverse_leaf_fingerprint(loaded)!=inverse_leaf_fingerprint(point):raise ValueError('staged canonical API material changed')
        scaled=compile_shared_inverse_leaf(modulus,target=3,path=stage,coefficient_cap=cap)
        for word in loaded['verification']['all_zero_words']:
            x,y=residues(scaled,[word>>i&1 for i in range(point['variables'])])
            if x*y%modulus!=3:raise ValueError('scaled target transport changed a verified unit')
        API.append(dict(modulus=modulus,variables=point['variables'],cap=cap,target3_verified=True))
    protected_names=('qubo_mod_n_eq_k.json','qubo_mod_n_eq_k.txt','qubo_mod_n_eq_k_maxQ2.json','qubo_mod_n_eq_k_maxQ2.txt',
        'qubo_mod_n_eq_k_valuation_recipes.json','qubo_mod_n_eq_k_valuation_recipes.txt',
        'qubo_mod_n_eq_k_shared_maxQ2.json','qubo_mod_n_eq_k_shared_maxQ2.txt')
    protected={name:sha(SHARED_CATALOG.with_name(name))for name in protected_names}
    by_modulus={p['modulus']:p for p in points}
    other=[p for p in payload['entries']if p['modulus']not in by_modulus]
    metadata={k:copy.deepcopy(v)for k,v in payload.items()if k not in('entries','subsequent_verified_promotions')}
    payload['entries']=[by_modulus.get(p['modulus'],p)for p in payload['entries']]
    payload.setdefault('subsequent_verified_promotions',[]).append(dict(moduli=[16384,32768],
        construction='physical_majority_polarity_rechart',receipt=output.relative_to(ROOT).as_posix(),
        total_physical_counts_unchanged=True,uniform_linear_recurrence_proved=False))
    rendered=shared_summary(payload);backup=output.parent/'catalog_before_physical_recharts';backup.mkdir(parents=True,exist_ok=False)
    for filename in(SHARED_CATALOG,SHARED_CATALOG.with_suffix('.txt')):shutil.copy2(filename,backup/filename.name)
    if sha(SHARED_CATALOG)!=before:raise ValueError('concurrent catalog mutation')
    atomic_json(SHARED_CATALOG,payload);atomic_text(SHARED_CATALOG.with_suffix('.txt'),rendered)
    for point in points:
        loaded=compile_shared_inverse_leaf(point['modulus'],coefficient_cap=point['metrics']['maxQ'])
        if inverse_leaf_fingerprint(loaded)!=inverse_leaf_fingerprint(point):raise ValueError('published API material changed')
    current=json.loads(SHARED_CATALOG.read_bytes())
    if ([p for p in current['entries']if p['modulus']not in by_modulus]!=other
            or {k:v for k,v in current.items()if k not in('entries','subsequent_verified_promotions')}!=metadata
            or protected!={name:sha(SHARED_CATALOG.with_name(name))for name in protected_names}):
        raise ValueError('unrelated catalog entries/frontiers changed')
    atomic_json(output,dict(status='verified_physical_majority_recharts_published',
        points=[dict(modulus=p['modulus'],variables=p['variables'],hidden_auxiliaries=p['auxiliary_bits'],
            metrics=p['metrics'],unit_pairs=p['verification']['unit_pairs'],exact_invalid_gap=1)for p in points],
        API_checks=API,source_sha256=sha(path),old_shared_sha256=before,new_shared_sha256=sha(SHARED_CATALOG),
        new_shared_TXT_sha256=sha(SHARED_CATALOG.with_suffix('.txt')),protected_catalog_hashes=protected,
        unrelated_primary_entries_and_frontiers_preserved=True,uniform_linear_recurrence_proved=False))
    print('PUBLISHED_PHYSICAL_RECHARTS',[(p['modulus'],p['variables'],p['metrics'])for p in points],flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--output',type=Path,required=True)
    p.add_argument('--controls',type=Path,required=True);a=p.parse_args();run(a.output,a.controls)
