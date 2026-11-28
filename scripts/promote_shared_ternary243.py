"""Publish the independently verified fourteen-port243 shared inverse leaf."""
from pathlib import Path
import sys
import json
import hashlib
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:sys.path.insert(0,str(ROOT))
from sat_qubo.shared_inverse_leaf import SHARED_CATALOG,verify_shared_leaf,metrics,compile_shared_inverse_leaf
from scripts.compile_shared_ternary243_leaf import score
from scripts.promote_round244_1024 import write_shared_summary
from scripts.polish_streaming_fixed_leaf import atomic_json


def main():
    directory=ROOT/'research_results/compact_campaign_20261001/round249'
    candidates=[]
    for path in sorted(directory.glob('*.json')):
        data=json.loads(path.read_text())
        leaf=data.get('best_certificate',data)
        if leaf.get('modulus')!=243 or 'coefficients' not in leaf:continue
        leaf=dict(leaf)
        if leaf['target']!=1 or leaf['auxiliary_bits'] or leaf['variables']>14:
            raise ValueError('compact canonical zero-auxiliary243certificate required')
        leaf['verification']=verify_shared_leaf(leaf);leaf['metrics']=metrics(leaf)
        leaf.update(source_campaign=path.relative_to(ROOT).as_posix(),
            source_campaign_sha256=hashlib.sha256(path.read_bytes()).hexdigest(),
            primary_zero_offset_catalog_eligible=False,equivalent_zero_offset_wrapper_variables=25,
            unit_targets_only=True,uniform_linear_recurrence_proved=False,global_minimality_proved=False)
        candidates.append(leaf)
    if not candidates:raise ValueError('no independently verified243candidate found')
    best=min(candidates,key=score);before=SHARED_CATALOG.read_bytes();payload=json.loads(before)
    existing=[e for e in payload['entries'] if e['modulus']==243]
    if len(existing)>1:raise ValueError('duplicate existing modulus243')
    selected=not existing or score(best)<score(existing[0])
    chosen=best if selected else existing[0]
    if selected:
        payload['entries']=[e for e in payload['entries'] if e['modulus']!=243]+[best]
        payload['entries'].sort(key=lambda e:e['modulus'])
        payload.setdefault('subsequent_verified_promotions',[]).append(dict(modulus=243,
            source=best['source_campaign'],source_sha256=best['source_campaign_sha256'],
            shared_physical_variables=best['variables'],shared_complete_cube_verified=True,
            unit_pairs=162,primary_legacy_catalog_mutated=False))
        atomic_json(SHARED_CATALOG,payload);write_shared_summary(payload)
    loaded=compile_shared_inverse_leaf(243)
    if score(loaded)!=score(chosen):raise AssertionError('compiler did not load the selected verified243 point')
    summary_line=next(line for line in SHARED_CATALOG.with_suffix('.txt').read_text().splitlines() if line.startswith('n=243 '))
    report=dict(format='cryptoqubo.shared243-catalog-promotion.v1',selected=selected,
        entry_count=len(payload['entries']),score=score(loaded),metrics=metrics(loaded),
        physical_variables=loaded['variables'],auxiliary_bits=0,
        cube_assignments_verified=loaded['verification']['complete_cube_assignments'],unit_pairs=162,
        candidate_scores=[score(c) for c in candidates],candidate_source_paths=[c['source_campaign'] for c in candidates],
        text_summary_line=summary_line,
        before_sha256=hashlib.sha256(before).hexdigest(),after_sha256=hashlib.sha256(SHARED_CATALOG.read_bytes()).hexdigest(),
        primary_legacy_catalog_mutated=False,strict_maxQ2_catalog_mutated=False,
        source_affine_variables=23,zero_offset_wrapper_variables=25,primary_density_ceiling=24,
        adapters_factor_ranges_and_embeddings_excluded=True,
        no_global_or_uniform_allwidth_minimality_claim=True)
    promotion_path=directory/'243_catalog_promotion.json'
    if promotion_path.exists() and not selected:
        atomic_json(directory/'243_catalog_reverification.json',report)
    else:atomic_json(promotion_path,report)
    print(json.dumps(report,indent=2))


if __name__=='__main__':main()
