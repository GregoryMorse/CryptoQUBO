"""Independently promote the finite nineteen-port2048 shared-core improvement.

Preserve every unrelated record, the disjoint/strict-Q2 catalogs, and the direct
binary controller interface. This is not an arbitrary-width inverse compiler.
"""
from pathlib import Path
import argparse
import hashlib
import json
import sys
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:sys.path.insert(0,str(ROOT))
from sat_qubo.shared_inverse_leaf import (SHARED_CATALOG,metrics,verify_shared_leaf,
    canonicalize_free_high_binary_decoder,compile_shared_inverse_leaf,binary_unit_decoder_ports)
from scripts.promote_round244_1024 import write_shared_summary
from scripts.polish_streaming_fixed_leaf import atomic_json
from scripts.search_free_orbit_fiber_rechart import copied_quality


def score(leaf):
    m=metrics(leaf)
    return leaf['variables'],leaf['auxiliary_bits'],m['maxQ'],m['nnz'],m['L1']


def promote(sources,report_path):
    before=SHARED_CATALOG.read_bytes();payload=json.loads(before)
    old=next(e for e in payload['entries'] if e['modulus']==2048)
    untouched={e['modulus']:e for e in payload['entries'] if e['modulus']!=2048}
    read_only=[ROOT/'sat_qubo/data/qubo_mod_n_eq_k.json',ROOT/'sat_qubo/data/qubo_mod_n_eq_k_maxQ2.json']
    hashes={str(p):hashlib.sha256(p.read_bytes()).hexdigest() for p in read_only}
    choices=[]
    for path in sources:
        path=path.resolve()
        if ROOT not in path.parents:raise ValueError('campaign source must stay within the workspace')
        data=json.loads(path.read_text(encoding='utf-8'))
        candidate=data.get('best_certificate',data.get('best_variable_first_certificate'))
        if not candidate:continue
        if candidate['modulus']!=2048 or candidate['target']!=1 or candidate['variables']!=19 or candidate['auxiliary_bits']:
            raise ValueError('only the independently audited canonical nineteen-port2048 relation is accepted')
        leaf=canonicalize_free_high_binary_decoder(candidate)
        leaf['verification']=verify_shared_leaf(leaf);leaf['metrics']=metrics(leaf)
        leaf['COPY_quality']=copied_quality(leaf)
        if leaf['verification']['complete_cube_assignments']!=1<<19 or leaf['verification']['unit_pairs']!=1024:
            raise AssertionError('incomplete2048 full cube or unit coverage')
        if len(binary_unit_decoder_ports(leaf))!=10:raise AssertionError('lost the direct binary controller')
        if leaf['COPY_quality'][0]!=31:raise AssertionError('disjoint wrapper count changed during decoder transport')
        leaf.update(source_variables=31,equivalent_disjoint_wrapper_variables=31,
            source_campaign=path.relative_to(ROOT).as_posix(),
            source_campaign_sha256=hashlib.sha256(path.read_bytes()).hexdigest(),
            source_variable_count_meaning='fully counted disjoint wrapper of this finite shared chart',
            legacy_disjoint_radix_entry=False,uniform_linear_recurrence_proved=False,
            global_minimality_proved=False,primary_legacy_catalog_mutated=False)
        choices.append(leaf)
    if not choices:raise ValueError('no finite candidate certificate available')
    best=min(choices,key=score);selected=score(best)<score(old)
    backup=report_path.parent/'catalog_before_shared_polish';backup.mkdir(parents=True,exist_ok=True)
    for path in (SHARED_CATALOG,SHARED_CATALOG.with_suffix('.txt')):
        target=backup/path.name
        if not target.exists():target.write_bytes(path.read_bytes())
    if selected:
        payload['entries']=[best if e['modulus']==2048 else e for e in payload['entries']]
        payload.setdefault('subsequent_verified_promotions',[]).append(dict(modulus=2048,
            source=best['source_campaign'],source_sha256=best['source_campaign_sha256'],
            shared_variables=19,maxQ=best['metrics']['maxQ'],complete_cube_assignments=1<<19,
            unit_pairs=1024,direct_binary_decoder_preserved=True,extra_decoder_transport_variables=0,
            primary_legacy_catalog_mutated=False,strict_maxQ2_catalog_mutated=False))
        atomic_json(SHARED_CATALOG,payload);write_shared_summary(payload)
    published=json.loads(SHARED_CATALOG.read_text(encoding='utf-8'))
    if {e['modulus']:e for e in published['entries'] if e['modulus']!=2048}!=untouched:
        raise AssertionError('unrelated shared catalog entry changed')
    loaded=compile_shared_inverse_leaf(2048)
    binary_unit_decoder_ports(loaded)
    if score(loaded)!=score(best if selected else old):raise AssertionError('compiler/catalog mismatch')
    if {str(p):hashlib.sha256(p.read_bytes()).hexdigest() for p in read_only}!=hashes:
        raise AssertionError('a read-only main or strict-Q2 catalog changed')
    report=dict(format='cryptoqubo.shared2048-trace-promotion.v1',selected=selected,
        before_score=score(old),after_score=score(loaded),candidate_scores=[score(c) for c in choices],
        metrics=metrics(loaded),shared_variables=19,auxiliary_bits=0,
        unit_pairs=1024,complete_cube_assignments=1<<19,direct_binary_controller_ports=10,
        decoder_transport_extra_variables=0,main_and_strict_Q2_catalogs_unchanged=True,
        unchanged_other_shared_moduli=sorted(untouched),
        before_sha256=hashlib.sha256(before).hexdigest(),after_sha256=hashlib.sha256(SHARED_CATALOG.read_bytes()).hexdigest(),
        uniform_linear_recurrence_proved=False,complete_factorization_or_embedding_count=False)
    # Preserve the historical improvement if the verifier is rerun idempotently.
    if report_path.exists() and not selected:
        report_path=report_path.with_name(report_path.stem+'_reverification.json')
    atomic_json(report_path,report)
    print(json.dumps(report,indent=2),flush=True)
    return report


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--sources',type=Path,nargs='+',required=True)
    p.add_argument('--report',type=Path,required=True)
    a=p.parse_args();promote(a.sources,a.report)
