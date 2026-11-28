"""Apply the fixed signed rewrite across verified widths and coordinate families."""
from pathlib import Path
import argparse
import json
import sys
ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))
from compiler.affine_count_circuit import verify as verify_count
from compiler.butterfly_rewriter import contract, apply, replay
from compiler.majority_butterfly_cell import compile_rewrite
from sat_qubo.shared_inverse_leaf import (inverse_leaf_fingerprint, metrics,
    verify_shared_leaf_certificate, SHARED_CATALOG, shared_leaf_rank)
from scripts.polish_streaming_fixed_leaf import atomic_json


def run(output):
    if output.exists():
        raise ValueError('fresh immutable structural portfolio report required')
    base = ROOT / 'research_results/compact_campaign_20261001'
    population = []
    profile = json.loads((base/'round1902/specialization8192.json').read_bytes())
    for row in profile['records']:
        population.append(('specialized_r'+str(row['exponent']), row['candidate']))
    alternatives = json.loads((base/'round1894/oriented8192.json').read_bytes())
    for j,row in enumerate(alternatives['records']):
        population.append(('alternate8192_'+str(j), row['candidate']))
    known = json.loads((base/'round1898/independent8192.json').read_bytes())['records'][0]['candidate']
    population.append(('known8192',known))
    catalog = json.loads(SHARED_CATALOG.read_bytes()); old = {p['modulus']:p for p in catalog['entries']}
    report = dict(status='finite_automatic_butterfly_portfolio_in_progress', cases=[], records=[],
        solver_invoked=False, public_catalog_mutated=False, uniform_linear_recurrence_proved=False)
    seen = set()
    for name,parent in population:
        identity = inverse_leaf_fingerprint(parent)
        if identity in seen:
            continue
        seen.add(identity); source_audit = verify_count(parent)
        if identity == inverse_leaf_fingerprint(known):
            roles=dict(a=2,b=6,c=7,d=8,t=5,u=4,e=14,f=22,p=25,q=26,U=28,V=29)
            if inverse_leaf_fingerprint(apply(parent,roles)) != inverse_leaf_fingerprint(compile_rewrite(parent,roles)):
                raise ValueError('real8192 structural rewrite disagrees with independent reference')
            report['real8192_reference_reconstruction_passed'] = True
        result = contract(parent,seconds=12,maximum_steps=16)
        case = dict(name=name,modulus=parent['modulus'],source_variables=parent['variables'],
            final_variables=result['final_variables'],steps=len(result['records']),scans=result['scans'],
            source_unit_pairs=source_audit['unit_pairs'])
        if result['records']:
            point = result['final_candidate']
            for step in result['records']:
                replay(step['parent'],step['candidate'])
            point['verification'] = verify_shared_leaf_certificate(point)
            point['metrics'] = metrics(point)
            case.update(metrics=point['metrics'],independent_unit_pairs=point['verification']['unit_pairs'],
                improves_primary=shared_leaf_rank(point)<shared_leaf_rank(old[parent['modulus']]))
            report['records'].append(dict(candidate=point,source_name=name,
                verified_parent=parent,source_bound_steps=result['records']))
        report['cases'].append(case); atomic_json(output,report)
        print('AUTOMATIC_BUTTERFLY',case,flush=True)
    report['status']='finite_automatic_butterfly_portfolio_verified'
    atomic_json(output,report)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--output',type=Path,required=True)
    a=p.parse_args();run(a.output)
