"""Publish a quality-tied128 chart with a direct binary factor-controller side."""
from pathlib import Path
import sys
import json
import hashlib
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:sys.path.insert(0,str(ROOT))
from sat_qubo.shared_inverse_leaf import SHARED_CATALOG,verify_shared_leaf,metrics,binary_unit_decoder_ports,compile_shared_binary_controller_leaf
from scripts.compile_shared_ternary243_leaf import best_gauge,score
from scripts.promote_round244_1024 import write_shared_summary
from scripts.polish_streaming_fixed_leaf import atomic_json


def main():
    source=ROOT/'research_results/compact_campaign_20261001/round255/128.json'
    candidate=best_gauge(json.loads(source.read_text())['best_certificate'])
    candidate['verification']=verify_shared_leaf(candidate);candidate['metrics']=metrics(candidate)
    if candidate['variables']!=7 or candidate['auxiliary_bits'] or candidate['metrics']['maxQ']!=2:
        raise ValueError('seven-port zero-auxiliary strictQ2variant required')
    ports=binary_unit_decoder_ports(candidate,'right')
    before=SHARED_CATALOG.read_bytes();payload=json.loads(before)
    original=next(e for e in payload['entries'] if e['modulus']==128)
    if score(candidate)>score(original):raise ValueError('interface variant must not degrade catalog quality')
    candidate.update(source_campaign=source.relative_to(ROOT).as_posix(),
        source_campaign_sha256=hashlib.sha256(source.read_bytes()).hexdigest(),
        source_variables=15,variant_role='direct_binary_factor_controller',
        binary_controller_side='right',controller_modulo_adapter_variables=0,
        source_lift_chart_is_before_complement_gauge=True,
        other_decoder_adapter_compiled=False,factor_range_constraints_included=False,
        minor_embedding_measured=False,unit_targets_only=True,
        global_minimality_proved=False,uniform_linear_recurrence_proved=False)
    current=[e for e in payload.get('binary_controller_variants',[]) if e['modulus']==128]
    selected=not current or score(candidate)<score(current[0])
    if selected:
        payload['binary_controller_variants']=[e for e in payload.get('binary_controller_variants',[]) if e['modulus']!=128]+[candidate]
        payload['binary_controller_variants'].sort(key=lambda e:e['modulus'])
        atomic_json(SHARED_CATALOG,payload);write_shared_summary(payload)
    loaded=compile_shared_binary_controller_leaf(128)
    if score(loaded)>score(candidate):raise AssertionError('binary-controller selector failed')
    report=dict(format='cryptoqubo.shared-binary-controller-promotion.v1',selected=selected,
        modulus=128,physical_variables=7,metrics=metrics(loaded),unit_pairs=64,
        complete_assignments_verified=128,binary_controller_ports=ports,
        ordinary_main_chart_unchanged=True,primary_legacy_catalog_mutated=False,
        strict_maxQ2_radix_catalog_mutated=False,quality_tied_interface_improvement=True,
        before_sha256=hashlib.sha256(before).hexdigest(),after_sha256=hashlib.sha256(SHARED_CATALOG.read_bytes()).hexdigest(),
        no_full_factorization_size_or_allwidth_claim=True)
    atomic_json(source.parent/'128_binary_controller_promotion.json',report)
    print(json.dumps(report,indent=2))


if __name__=='__main__':main()
