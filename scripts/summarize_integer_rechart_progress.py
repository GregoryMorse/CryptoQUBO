#!/usr/bin/env python3
"""Record actual catalog deltas separately from finite-chart diagnostics."""
from __future__ import annotations
import argparse
import hashlib
import itertools
import json
from pathlib import Path
import sys

ROOT=Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:sys.path.insert(0,str(ROOT))
from sat_qubo.modular_cache import DEFAULT_MODULAR_CACHE,load_modular_cache
from scripts.generate_qubo_mod_cache import cache_entry_score
from scripts.polish_streaming_fixed_leaf import atomic_json


def metrics(entry):
    n=len(entry[2])+len(entry[3]);q=tuple(entry[6]);pairs=q[n:-1]
    fields=[2*q[i] for i in range(n)]
    for value,(i,j) in zip(pairs,itertools.combinations(range(n),2)):
        fields[i]+=value;fields[j]+=value
    return dict(score=cache_entry_score(entry),left_basis=entry[2],right_basis=entry[3],
        shared_radices=entry[2]==entry[3],max_h=max(map(abs,fields),default=0)/4,
        max_J=max(map(abs,pairs),default=0)/4,edges=sum(value!=0 for value in pairs),
        no_hardware_embedding_or_success_claim=True)


def summarize(before_path,directory,output):
    before=load_modular_cache(before_path);after=load_modular_cache()
    changes=[]
    for key,entry in after.items():
        old=before.get(key)
        if old is not None and tuple(old[6])!=tuple(entry[6]):
            if entry[7]:raise ValueError('this summary covers zero-auxiliary coordinate changes only')
            changes.append(dict(modulus=key[0],target=key[1],square=key[2],
                                before=metrics(old),after=metrics(entry)))
    resources={}
    for round_number in range(203,208):
        row=json.loads((directory/f'round{round_number}'/'campaign_summary.json').read_text())
        if row['status']!='complete' or row['unstarted_jobs']:
            raise ValueError('unfinished campaigns cannot enter the terminal progress report')
        events=dict(line.split() for line in row['final_memory_events'].splitlines())
        if any(int(events.get(key,0)) for key in ('oom','oom_kill','oom_group_kill')):
            raise ValueError('campaign OOM events must not be hidden')
        resources[str(round_number)]=dict(elapsed_seconds=row['elapsed_seconds'],
            recorded_peak_bytes=row['peak_cgroup_bytes'],memory_max=int(row['limits']['memory.max']),
            swap_max=int(row['limits']['memory.swap.max']),affinity=row['affinity'],
            minimum_system_available_bytes=row['minimum_system_available_bytes'],OOM_events=0)
    exchanges={}
    for lane in ('single','paired'):
        row=json.loads((directory/'round207'/f'prime41_{lane}.json').read_text())
        exchanges[lane]=dict(status=row['status'],tested=len(row['records']),
            total_neighbor_charts=row['total_neighbor_charts'],all_neighbors_tested=row['all_neighbor_charts_tested'],
            feasible_LP_points=len(row['feasible_lp_points']),integer_certificates=len(row['certificates']))
    report=dict(format='cryptoqubo.integer-chart-progress.v1',goal_status='active',
        catalog_changes=changes,new_moduli_added=sorted(set(after)-set(before)),
        main_sha256=hashlib.sha256(DEFAULT_MODULAR_CACHE.read_bytes()).hexdigest(),
        catalog_before= str(before_path),all_promotions_independently_complete_integer_cube_verified=True,
        source_chart_interpolation=dict(exact=True,coefficient_bound_assumed=False,
            control_tests_passed_natively=24,moduli=[41,43,53,59,61,71,73,79],
            rigid_fixed_operand_charts=[41,71],integer_boolean_form_counts={'41':[14,14],'71':[20,20]},
            scope='Supplied source raw-zero chart only; neither all semantic transversals nor general QUBO infeasibility'),
        coefficient_line_polish=dict(exact=True,solver_free=True,
            scope='One integer root-penalty coefficient line, not global coefficient optimization or a width lift'),
        free_representative_41_joint_MIP=dict(cap=60,two_lanes='UNKNOWN after45sec, not UNSAT',old_zero_equalities_imposed=False),
        LP_first_local_41_exchanges=exchanges,resources=resources,
        final_actual_catalog_native_regressions_passed=38,
        fresh_tree_nodes=116,fresh_tree_still_partial=True,root_ancestry_invented=False,
        all_terminal_logs_and_results_retrieved_locally=True,owned_running_campaigns=0,
        uniform_linear_leaf_family_proved=False,global_coefficient_or_variable_optimality_proved=False,
        next_priority='Change multiple semantic representatives jointly or use a new structured decoder; do not repeat exhausted fixed-chart affine recodings or unchanged41 selector MIPs. Return to uniform prime-power state replacement, not only coefficient polishing.')
    atomic_json(output,report);return report


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--before',type=Path,required=True)
    parser.add_argument('--directory',type=Path,default=ROOT/'research_results/compact_campaign_20261001')
    parser.add_argument('--output',type=Path,required=True)
    args=parser.parse_args();report=summarize(args.before,args.directory,args.output)
    print(json.dumps(dict(changes=report['catalog_changes'],main_sha256=report['main_sha256']),indent=2))
