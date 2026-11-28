"""Test ALL witness choices for two promising counted dyadic decoder charts.

Unbounded LP first. Exact Farkas cuts only, independently scalar-replayed;
negative master decisions additionally require RUP. A timeout is not an
exclusion. Native groups are recomputed by an independent scalar traversal.
"""
from pathlib import Path
import argparse
import copy
import json
import sys
import time
ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))
from compiler.lazy_any_chart import solve_chart
from compiler.arithmetic_lineage_certificate import replay
from compiler.inverse_witness_groups import census
from scripts.arithmetic_lineage_refresh_source import EXPECTED, PRIOR_EPOCH, validate_current_catalog
from scripts.admit_real_coordinate_gains import audit
from scripts.audit_mandatory_ANY_exclusions import scalar_groups
from scripts.audit_real_coordinate_conflicts import replay as scalar_conflict
from scripts.probe_small_NAE_merge_charts import canonical_medium_chart, chart_key
from scripts.search_dyadic_sat_lp_any import selection_cnf, verify_rup_proof
from scripts.polish_streaming_fixed_leaf import atomic_json
from scripts.publish_signed_trit_circuit_gain import sha
from sat_qubo.shared_inverse_leaf import compile_shared_inverse_leaf, inverse_leaf_fingerprint, metrics, shared_leaf_rank


def run(output,continuation=None):
    import gurobipy as gp
    validate_current_catalog()
    if output.exists(): raise ValueError('fresh exact counted-dyadic ANY experiment required')
    source = ROOT/'research_results/compact_campaign_20261001/round2476/counts.json'
    saved = json.loads(source.read_bytes())
    if saved['source_catalog_sha256'] != PRIOR_EPOCH or not saved['all_declared_final_charts_tested']:
        raise ValueError('pinned preceding-epoch counted proposals required')
    parents = {r['modulus']:r['parent'] for r in saved['source_parents']}
    seeds = {r['id']:r['chart'] for r in saved['seeds']}
    old = json.loads((ROOT/'research_results/compact_campaign_20261001/round2458/ANY.json').read_bytes())
    excluded = {r['result']['group_census']['exact_partition_key'] for r in old['mandatory_records']
                if r['result']['status'] == 'ANY_decoder_excluded_by_mandatory_zero_conflict'}
    report = dict(status='counted_dyadic_ANY_running', source_catalog_sha256=EXPECTED,
                  counted_source_sha256=sha(source), records=[], verified_candidates=[], catalog_mutated=False,
                  scope='FixeddecoderchartsONLY;ALLnativezerowitnesschoices. NoSidonproxy,nocoefficientcap. '
                        'Timeoutisunresolved. ThisdoesNOTexcluderelabelled/newradixfamilies.')
    previous=None
    if continuation is not None:
        previous=json.loads(continuation.read_bytes())
        if (previous['source_catalog_sha256']!=EXPECTED or previous['counted_source_sha256']!=sha(source)
                or previous['status']!='counted_dyadic_ANY_finite_probes_complete'):
            raise ValueError('completed same-epoch exact ANY continuation required')
        report['prior_ANY_source']=continuation.relative_to(ROOT).as_posix()
        report['prior_ANY_sha256']=sha(continuation)
    started = time.monotonic()
    with gp.Env(params={'OutputFlag':0,'ThreadLimit':1}) as env:
        for m in (2048,1024):
            rows = [r for r in saved['proposals'] if r['proposal']['modulus'] == m]
            if len(rows) != 1: raise ValueError('one explicitly reviewed count chart per dyadic modulus required')
            item = rows[0]; chart = canonical_medium_chart(item['proposal'])
            chart.update(arithmetic_coordinate_lineage=item['lineage'], arithmetic_coordinate_seed_id=item['seed_id'],
                         arithmetic_coordinate_lineage_source=source.relative_to(ROOT).as_posix())
            parent = copy.deepcopy(parents[m]); current = compile_shared_inverse_leaf(m)
            if inverse_leaf_fingerprint(current) != inverse_leaf_fingerprint(parent):
                raise ValueError('counted source parent differs from current published dyadic')
            parent['verification'], parent['independent_scalar_audit'] = audit(parent)
            ancestry = replay(chart,seeds[item['seed_id']],parent)
            groups = census(chart); scalar = scalar_groups(chart)
            if groups['groups'] != scalar['groups'] or groups['exact_partition_key'] != scalar['exact_partition_key']:
                raise ValueError('independent entire-native scalar/vector group censuses disagree')
            row = dict(modulus=m,variables=chart['variables'],chart_id=chart_key(chart),chart=chart,
                arithmetic_ancestry=ancestry,unit_groups=groups['unit_groups'],valid_words=groups['valid_native_words'],
                group_size_histogram=groups['group_size_histogram'],exact_partition_key=scalar['exact_partition_key'],
                independent_scalar_assignments=scalar['assignments'])
            report['records'].append(row)
            if scalar['exact_partition_key'] in excluded:
                row['status']='already_excluded_exact_ANY_partition_NOT_researched'
                atomic_json(output,report); continue
            fixed = next(r['result'] for r in saved['records'] if r['chart_id']==item['chart_id'])
            proofs = [fixed['exact_farkas']] if fixed.get('exact_farkas') is not None else []
            if previous is not None:
                prior=next(r for r in previous['records']if r['modulus']==m)
                if prior['chart_id']!=row['chart_id']or prior['exact_partition_key']!=row['exact_partition_key']:
                    raise ValueError('continuation changed the native decoder or semantic partition')
                proofs=[cut['proof']for cut in prior['result']['learned_conflicts']]
                row['continued_exact_cuts']=len(proofs)
            result = solve_chart(chart,env,seconds=60,seed_proofs=proofs,exact_vertex=True,
                active_row_limit=16384 if previous is not None else 8192,
                max_iterations=512 if previous is not None else 64)
            row['result'] = result
            row['independent_scalar_conflict_audits'] = [scalar_conflict(dict(chart=chart,
                care_words=cut['proof']['zero_rows'],exact_farkas=cut['proof'])) for cut in result['learned_conflicts']]
            if result['status']=='THIS_fixed_decoder_chart_ANY_exactly_infeasible':
                variables,base=selection_cnf(scalar['groups'])
                expected=[sorted(-variables[w] for w in cut['proof']['zero_rows']) for cut in result['learned_conflicts']]
                if expected != [cut['clause'] for cut in result['learned_conflicts']]:
                    raise ValueError('exact cuts are not bound to scalar native group variables')
                row['independent_scalar_master_RUP']=verify_rup_proof([*base,*expected],result['proof_lines'])
            point = result.get('candidate')
            if point is not None:
                point['verification'],point['independent_scalar_audit']=audit(point)
                point.update(ancestral_zero_chart_NOT_required=True,source_polynomial_restriction_claimed=False)
                if shared_leaf_rank(point)<shared_leaf_rank(current):
                    path=output.parent/f'private{m}.json';atomic_json(path,point)
                    report['verified_candidates'].append(dict(path=path.relative_to(ROOT).as_posix(),modulus=m,
                        variables=point['variables'],metrics=metrics(point),fingerprint=inverse_leaf_fingerprint(point),
                        independent_admission_STILL_required=True))
            atomic_json(output,report)
            print('COUNTED_DYADIC_ANY',m,chart['variables'],result['status'],result['iterations_completed'],flush=True)
    report.update(status='counted_dyadic_ANY_private_gains_NEED_admission' if report['verified_candidates'] else
                  'counted_dyadic_ANY_finite_probes_complete',seconds=time.monotonic()-started)
    validate_current_catalog();atomic_json(output,report)


if __name__ == '__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--output',type=Path,required=True)
    p.add_argument('--continue-from',type=Path);a=p.parse_args()
    run(a.output.resolve(),a.continue_from.resolve()if a.continue_from else None)
