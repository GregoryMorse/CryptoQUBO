#!/usr/bin/env python3
"""Record real catalog progress, restricted diagnostics and bounded resources."""
from __future__ import annotations
import argparse
import hashlib
import json
from pathlib import Path
import sys

ROOT=Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:sys.path.insert(0,str(ROOT))
from sat_qubo.modular_cache import DEFAULT_MODULAR_CACHE,load_modular_cache
from scripts.polish_streaming_fixed_leaf import atomic_json
from scripts.summarize_integer_rechart_progress import metrics


def summarize(directory,output,through=219):
    resources={}
    for number in range(208,through+1):
        row=json.loads((directory/f'round{number}'/'campaign_summary.json').read_text())
        if row['status'] not in ('complete','complete_with_failed_jobs') or row['unstarted_jobs']:
            raise ValueError('every declared job must have terminated before reporting completion')
        events=dict(line.split() for line in row['final_memory_events'].splitlines())
        if any(int(events.get(key,0)) for key in ('oom','oom_kill','oom_group_kill')):
            raise ValueError('resource failures must not be hidden')
        resources[str(number)]=dict(status=row['status'],elapsed_seconds=row['elapsed_seconds'],
            recorded_peak_bytes=row['peak_cgroup_bytes'],hard_RAM_cap_bytes=int(row['limits']['memory.max']),
            swap_max=int(row['limits']['memory.swap.max']),CPU_affinity=row['affinity'],
            minimum_system_available_bytes=row['minimum_system_available_bytes'],OOM_events=0,
            failed_jobs=[j['name'] for j in row['jobs'] if j['returncode']])
    entry=load_modular_cache()[4096,1,False]
    polished=json.loads((directory/'round216'/'cell_polish.json').read_text())
    ternary=[dict(round=r,new_public_certificates=0) for r in range(208,213)]
    tree_path=ROOT/'sat_qubo/data/qubo_mod_n_eq_k_feasibility_tree.json'
    tree=json.loads(tree_path.read_text());entries=load_modular_cache()
    report=dict(format='cryptoqubo.functional-cell-progress.v1',goal_status='active',
        stage_rounds=[208,through],catalog_before_SHA256='3dae82fddae7c572b59626adeaf38c7621a48be0dfc31c495e743c330e29f930',
        catalog_after_SHA256=hashlib.sha256(DEFAULT_MODULAR_CACHE.read_bytes()).hexdigest(),
        new_moduli_added=[4096],new_target_classes=[[4096,1,False]],new_entry=metrics(entry),
        main_entries=len(entries),fixed_product_entries=sum(not k[2] for k in entries),
        square_entries=sum(k[2] for k in entries),zero_auxiliary_entries=sum(not e[7] for e in entries.values()),
        strict_maxQ2_formulas_changed=False,strict_maxQ2_coverage_metadata_refreshed=True,
        strict_maxQ2_SHA256=hashlib.sha256((ROOT/'sat_qubo/data/qubo_mod_n_eq_k_maxQ2.json').read_bytes()).hexdigest(),
        ternary_diagnostics=ternary,
        constructive_step=dict(
            identity='F=Maj(a,b,c)+D-Maj(a,b,D), 2048(Mc+Md)+3072D=2048F+1024D mod4096',
            parent_domain='sum of existing nonnegative majority penalties; F initially free',
            feasibility_rows=512,feasibility_coefficients=211,artificial_coefficient_box=False,
            first_integer34_variable_certificate_seconds=2.1024538669735193,
            initial_maxQ=196,polished_maxQ=8,polish_seconds=polished['seconds'],
            exact_independent_cell_assignments=1<<20,affine_variables=34,wrapped_variables=36,
            affine_maxh=0,affine_maxJ=2,affine_edges=128,
            global_cube_proof='complete integer20-bit cell +11 nonnegative COPY equalities +4 coefficientwise wrapper restrictions',
            all_unit_pairs_verified=2048,complete_modulus_gcd_class_coverage=False,
            target_transport='all odd targets by unit scaling of the right affine interface'),
        smaller_half_state_probes=dict(status='no certificate',groups=[[9,10,11],[9,11],[10,11]],
            candidate_affine_variables=[32,33,33],scope='fixed retained functional parent charts only',
            exact_Farkas_infeasibility_certificate=False,not_a_global_variable_lower_bound=True),
        bugs_fixed=dict(copy_shared_zero_radix_ports=True,numeric_pair_lookup_dtype=True,
            integer_deficit_sentinel=True,large_tree_metadata_uses_compositional_proof_not_generic_cube=True),
        local_validation='38 passed and234 subtests in main/cache/folded-cell suite;11 functional row/parity/threshold tests passed',
        native_validation='Round218 passes38 main/maxQ2 tests plus12 functional controls. Round219 checks the one corrected stale4096 coverage assertion;51 distinct checks covered across both batches.',
        tree_nodes=tree['node_count'],tree_status=tree['status'],root_ancestry_invented=False,
        resources=resources,server='157.181.172.78',forbidden_server_never_contacted=True,
        owned_running_campaigns=0,all_terminal_results_retrieved=True,
        uniform_linear_family_proved=False,variable_optimality_proved=False,global_maxQ_optimality_proved=False,
        new_hardware_embedding_or_QPU_success_claim=False,
        next_priority='Use functional parent-domain feasibility before standalone cells; seek other collective coordinates or parent charts. Do not repeat the three rejected fixed half-state parity charts unchanged. The finite34-variable cell is not yet a uniform O(r) compiler.')
    atomic_json(output,report);return report


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--directory',type=Path,default=ROOT/'research_results/compact_campaign_20261001')
    parser.add_argument('--output',type=Path,required=True);parser.add_argument('--through',type=int,default=219)
    args=parser.parse_args();r=summarize(args.directory,args.output,args.through)
    print(json.dumps(dict(new_moduli=r['new_moduli_added'],new_entry=r['new_entry'],main_SHA256=r['catalog_after_SHA256']),indent=2))
