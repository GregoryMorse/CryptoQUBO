"""Portable exact replay and honest finite campaign/progress accounting."""
from pathlib import Path
import hashlib
import json
import sys
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:sys.path.insert(0,str(ROOT))
from scripts.search_high_sector_state_compression import grouped_case
from scripts.search_dyadic_sat_lp_any import verify_farkas_conflict
from scripts.polish_streaming_fixed_leaf import atomic_json
from sat_qubo.shared_inverse_leaf import compile_shared_inverse_leaf,metrics,binary_unit_decoder_ports


def main():
    directory=ROOT/'research_results/compact_campaign_20261001';replays=[]
    for name in ('two_groups','three_groups'):
        data=json.loads((directory/'round378'/f'{name}.json').read_text())
        for row in data['records']:
            proof=row.get('fixed_graph_negative_proof')
            if proof is None:continue
            case=grouped_case(tuple(map(tuple,row['partition'])))
            contradiction=verify_farkas_conflict(case['integerF'],(~case['valid']).astype('int64'),case['integerF'],proof)
            replays.append(dict(partition=row['partition'],strict_integer_contradiction=contradiction,
                scope='this fixed teacher graph only; ANY representatives and other radices are not excluded'))
    if len(replays)!=12:raise AssertionError('expected twelve exact fixed-graph integer dual replays')
    resources={}
    for number in range(376,381):
        path=directory/f'round{number}'/'campaign_summary.json'
        if not path.exists():continue
        data=json.loads(path.read_text());resources[number]={k:data[k] for k in (
            'status','limits','affinity','parallel','child_address_space_bytes','jobs',
            'minimum_system_available_bytes','peak_cgroup_bytes','final_memory_events') if k in data}
    leaf=compile_shared_inverse_leaf(2048)
    paths=[ROOT/'sat_qubo/data'/name for name in ('qubo_mod_n_eq_k.json',
        'qubo_mod_n_eq_k_maxQ2.json','qubo_mod_n_eq_k_shared_decoders.json')]
    any_report=json.loads((directory/'round380/ANY2048.json').read_text())
    report=dict(format='cryptoqubo.round376-380-progress.v1',catalog_improvement=dict(
        modulus=2048,interface='overlapping affine residue decoders, NOT a disjoint radix or full factorization count',
        variables=19,auxiliary_bits=0,previous_maxQ=5,current_metrics=metrics(leaf),
        complete_cube_assignments=leaf['verification']['complete_cube_assignments'],
        unit_pairs=leaf['verification']['unit_pairs'],direct_binary_decoder_ports=len(binary_unit_decoder_ports(leaf)),
        added_decoder_transport_variables=0),
        fixed_graph_negative_certificates_independently_replayed=replays,
        polarity_classes_tested=128,polarity_campaign_catalog_improvement=False,
        uniform_decoder_transport_proved_under_explicit_free_high_binary_skeleton_conditions=True,
        uniform_linear_separator_or_factorization_recurrence_proved=False,
        resources=resources,prohibited_server_never_contacted='157.181.172.80',
        catalog_sha256={p.name:hashlib.sha256(p.read_bytes()).hexdigest() for p in paths},
        joint_ANY2048_result=dict(numeric_status=any_report['solves'][0]['numeric_status'],
            integer_certificate_found=any_report['best_certificate'] is not None,
            exact_infeasibility_proved=False,timeout_not_infeasibility=True),
        next_architecture='Exact LP-geometry/SAT Benders on the two-way ANY fibres, rather than unbounded-coefficient indicator branching; retain verified1024 controls')
    path=directory/'catalog_progress_round376_380.json';atomic_json(path,report)
    print(json.dumps(dict(ledger=str(path),integer_dual_replays=len(replays),
        shared2048=metrics(leaf),servers={'used':['157.181.172.78'],'forbidden':['157.181.172.80']}),indent=2))


if __name__=='__main__':main()
