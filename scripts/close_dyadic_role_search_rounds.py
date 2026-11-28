"""Audit terminal role-search rounds, preserve partial faces, update the ledger.

No catalog promotion from partial coverage, floating-point margins, timeouts,
or numerical optimality. Independently replay all positive control leaves.
"""
from pathlib import Path
import hashlib
import json
import sys
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:sys.path.insert(0,str(ROOT))
from scripts.polish_streaming_fixed_leaf import atomic_json
from scripts.probe_dyadic_repeated_input_lift import make_case
from scripts.refine_dyadic_partial_zero_faces import validate_seed
from sat_qubo.shared_inverse_leaf import verify_shared_leaf


def run():
    base=ROOT/'research_results/compact_campaign_20261001'
    portfolio=json.loads((base/'round264/parent512_portfolio.json').read_text())
    campaigns={};results={};controls={}
    for number in (265,266,267):
        folder=base/f'round{number}'
        summary=json.loads((folder/'campaign_summary.json').read_text())
        if summary['status']!='complete' or any(j['returncode'] for j in summary['jobs']):
            raise ValueError('fully retrieved successful terminal jobs required')
        if 'oom 0' not in summary['final_memory_events'] or 'oom_kill 0' not in summary['final_memory_events']:
            raise ValueError('unexpected owned OOM event')
        campaigns[str(number)]=summary
        control=json.loads((folder/'positive_control.json').read_text())
        if control['status']!='verified_finite_lift':raise ValueError('positive control failed')
        audit=verify_shared_leaf(control['best_certificate'])
        controls[str(number)]=dict(independent_integer_replay=True,unit_pairs=audit['unit_pairs'])
        rows=[]
        for path in sorted(folder.glob('class_*.json')):
            record=json.loads(path.read_text())
            if 'best_certificate' in record:
                verify_shared_leaf(record['best_certificate'])
                raise ValueError('new complete leaf needs separate ranking/promotion; do not silently close it')
            row=dict(file=path.name,status=record['status'])
            if number==265:
                row['stages']=record['stages']
            else:
                point=record['best_numeric_candidate']
                index=int(path.name.split('_')[1]);d=int(path.stem[-1])
                case=make_case(portfolio['representatives'][index]['certificate'],d)
                validate_seed(case,dict(best_numeric_candidate=point))
                row.update(numeric_covered_groups=point['covered_groups'],total_groups=point['total_groups'],
                    partial_numeric_cone_point_rechecked=True,not_a_complete_leaf=True)
                if number==266:row['LPs_solved']=record['LPs_solved']
                else:
                    row.update(initial_numeric_covered_groups=record['initial_numeric_covered_groups'],
                        numeric_status=record['numeric_status'],nodes=record['nodes'],
                        numeric_coverage_bound=record['numeric_coverage_bound'])
            rows.append(row)
        results[str(number)]=rows
    catalog_names=('qubo_mod_n_eq_k.json','qubo_mod_n_eq_k_maxQ2.json','qubo_mod_n_eq_k_shared_decoders.json')
    sha={name:hashlib.sha256((ROOT/'sat_qubo/data'/name).read_bytes()).hexdigest() for name in catalog_names}
    before=json.loads((base/'catalog_progress_round264.json').read_text())['public_catalog_SHA256']
    if sha!=before:raise ValueError('catalog changed externally: preserve it and reconcile explicitly')
    next_priority=(
        'Replace coefficient/indicator MIP branching with an exact fixed-phase SAT-LP ANY master. '
        'Use one selector per valid representative, exactly one per input group; each SAT model '
        'gets the unbounded real separator LP. On infeasibility, rationalize/check the Farkas ray '
        'including signed zero-equality multipliers and nonnegative gap-inequality multipliers. '
        'The selected zero rows with nonzero equality multipliers form a forbidden witness '
        'combination; add that exact clause to the SAT master. Start from the53/64 face; LP '
        'positives require integer recovery/domain repair/full-cube audit. If all fixed-phase '
        'selectors close exact UNSAT, that excludes only that phase/domain, not global radices. '
        'Do not repeat the unchanged95second unseeded native masters or over-read Sidon proxies.')
    report=dict(format='cryptoqubo.dyadic-role-search-closeout.v1',goal_status='active',
        new_catalog_entries=0,public_catalog_SHA256=sha,public_catalogs_unchanged=True,
        all_owned_campaigns_terminal=True,complete_results_and_logs_retrieved=True,
        campaigns=campaigns,results=results,positive_controls=controls,
        exact_previous_fixed_chart_portfolio_rejection='round264:32classes,131072affine phase instances; integer Farkas and independent paired-bit GF2 proofs',
        uniform_arithmetic_rule=dict(minimum_r=7,parent_modulus='m=2^r',new_input_weight='w=m/8',
            new_output_weight='-w+m*d',d='0or1',
            lower_congruence_preserved=True,next_carry_effect='bit1(Y) XOR bit2(Y) XORd',
            proof='Delta/m=(X-Y)/8-m/64+d*Y+d*w. Odd inverse pairs have X=Ymod8 '
                  'and (X-Y)/8=bit1(Y)XORbit2(Y)mod2 by inverse congruence mod16. '
                  'm/64 and w are even forr>=7.',
            uniform_quadratic_separator_proved=False),
        LP_guided_ANY_checks=sum(r['LPs_solved'] for r in results['266']),
        best_partial_group_coverage=max(r['numeric_covered_groups'] for r in results['267']),
        required_complete_group_coverage=64,partial_faces_are_not_catalog_entries=True,
        maximum_sampled_owned_memory_bytes=max(r['peak_cgroup_bytes'] for r in campaigns.values()),
        minimum_system_available_bytes=min(r['minimum_system_available_bytes'] for r in campaigns.values()),
        enforced_campaign_memory_bytes=16*(1<<30),enforced_high_memory_bytes=12*(1<<30),
        owned_campaign_swap_max=0,affinity_cores=6,execution_server='157.181.172.78',
        forbidden_server_never_contacted='157.181.172.80',allwidth_linear_QUBO_compiler_proved=False,
        next_priority=next_priority)
    atomic_json(base/'catalog_progress_round265_267.json',report)
    ledger_path=base/'campaign_ledger.json';ledger=json.loads(ledger_path.read_text())
    ledger['round265_to267_closeout']=report
    ledger['next_priority_after267']=next_priority
    ledger['latest_state_compression_campaign_manifest']='round267_manifest.json'
    ledger['goal_status']='active'
    atomic_json(ledger_path,ledger)
    print(dict(new_catalog_entries=0,LP_guided_checks=report['LP_guided_ANY_checks'],
        best_partial_coverage=report['best_partial_group_coverage'],required_coverage=64,
        peak_owned_memory_bytes=report['maximum_sampled_owned_memory_bytes'],all_campaigns_terminal=True),flush=True)


if __name__=='__main__':run()
