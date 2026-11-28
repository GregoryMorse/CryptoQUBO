"""Replay complete semantic witness selection and finite retained-child proofs.

Solver statuses are recorded as numerical observations, not exact general
infeasibility certificates. Only integer formulas and XOR contradictions
receive exact proof claims. No catalog is read implicitly or changed.
"""
from itertools import product
from pathlib import Path
import argparse
import json
import sys

ROOT=Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:sys.path.insert(0,str(ROOT))
from scripts.compile_conditional_promoted_carry import compile_record
from scripts.probe_promoted_orbit_parent_band import audited_active_core
from scripts.probe_promoted_orbit_carry_cells import promoted_geometry
from scripts.construct_semantic_witness_scalar_chain import semantic_selections
from scripts.polish_streaming_fixed_leaf import atomic_json

D=ROOT/'research_results/compact_campaign_20261001'


def normalized(x):return json.loads(json.dumps(x))


def replay(cell,stored):
    fresh=compile_record(cell,exact_local_minimum=True)
    for side in ('shared_leaf','disjoint_leaf'):
        # Newly added accounting fields do not alter historical polynomials.
        if normalized(fresh[side])!=stored[side]:raise ValueError('integer formula or complete zero proof changed')
    for key in ('phase','parent_penalty_multiplier','all_high_orbit_unit_pairs','all_local_zero_codes_composed'):
        if normalized(fresh[key])!=stored[key]:raise ValueError('retained-domain arithmetic proof changed')
    a=fresh['port_accounting']
    if a['child_disjoint_ports']!=fresh['disjoint_leaf']['existing_variables']:
        raise ValueError('physical-port recurrence is not the actual emitted count')
    return fresh


def run(output):
    root_record=json.loads((D/'round516/parent128.json').read_text())
    root=compile_record(root_record['cell'],exact_local_minimum=True)
    historical=root_record['compiled']
    if root['disjoint_leaf']['verification']['all_zero_words']!=historical['disjoint_leaf']['verification']['all_zero_words']:
        raise ValueError('tighter domain bound changed zero semantics')
    base=audited_active_core(root['shared_leaf']);g=promoted_geometry(base)
    selections,group_count=semantic_selections(base);groups={}
    for w in base['selected']:
        y=(base['right_offset']+sum(v*(w>>i&1) for i,v in enumerate(base['right_weights'])))%(base['modulus']//8)
        groups.setdefault(y,[]).append(w)
    complete={tuple(sorted(v)) for v in product(*(groups[k] for k in sorted(groups)))}
    if complete!={v for _,v in selections}:raise ValueError('paired witness tree was not actually complete')
    census=json.loads((D/'round523/chain.json').read_text());step=census['steps'][0]
    if step['LPs'] or step['numeric_points'] or len(step['selection_diagnostics'])!=len(selections):
        raise ValueError('unresolved selection or an unreplayed feasible point')
    index={w:i for i,w in enumerate(base['selected'])};certificates=0
    for (name,words),diagnostic in zip(selections,step['selection_diagnostics']):
        if name!=diagnostic['rule']:raise ValueError('witness selection identifier mismatch')
        for c in diagnostic['necessary_phase_cases']:
            if c['status']!='exact_affine_phase_contradiction':raise ValueError('not an exact finite exclusion')
            s=0;t=0
            for j in c['old_zero_row_support']:
                w=words[j];i=index[w];f=g['carry']>>(2*i)&1;d=f^(g['carry']>>(2*i+1)&1)
                if not d^c['promoted_input_phase']:raise ValueError('row is outside the flipping sector')
                s^=1|(w<<1);t^=f
            if s or t!=1:raise ValueError('XOR contradiction failed independent replay')
            certificates+=1
    point=json.loads((D/'round527/pair512.json').read_text());built=replay(point['cell'],point['compiled'])
    if point['source']!=normalized(root['shared_leaf']) or built['port_accounting']['increment']!=4:
        raise ValueError('actual retained parent or physical increment changed')
    chain_reports=[]
    for mode in ('unbounded','normalized'):
        d=json.loads((D/f'round528/{mode}_chain.json').read_text())
        previous=replay(point['cell'],d['root_recompiled'])['shared_leaf']
        for s in d['steps']:
            if s.get('source')!=normalized(previous):raise ValueError('foreign catalog leaf substituted into a chain')
            if s.get('compiled'):previous=replay(s['cell'],s['compiled'])['shared_leaf']
        chain_reports.append(dict(mode=mode,status=d['status'],steps=[dict(
            parent=s['parent_modulus'],target=s.get('modulus'),status=s['status'],
            numeric_status=s.get('numeric_status'),solutions=s.get('solutions')) for s in d['steps']],
            all_successful_formulas_integer_replayed=True,external_catalog_substitutions=0))
    safety=[]
    for name in ('round521_controls','round522','round523','round524_controls','round525','round526_controls','round527','round528'):
        d=json.loads((D/name/'campaign_summary.json').read_text())
        if d['status']!='complete' or d['unstarted_jobs'] or any(j['returncode'] for j in d['jobs']):
            raise ValueError('producer unfinished or failed')
        if int(d['limits']['memory.max'])>8*(1<<30) or d['limits']['memory.swap.max']!='0' or len(d['affinity'])>4:
            raise ValueError('declared small process budget not enforced')
        if any(int(line.split()[1]) for line in d['final_memory_events'].splitlines()):
            raise ValueError('resource events require manual review')
        safety.append(dict(campaign=name,peak_sampled_RAM=d['peak_cgroup_bytes'],
            minimum_host_available_RAM=d['minimum_system_available_bytes'],
            aggregate_owned_hard_caps=sum(map(int,d['concurrent_owned_memory_caps'].values())),
            all_processes_terminal=True,all_memory_events_zero=True))
    scalar=json.loads((D/'round525/unbounded512.json').read_text())
    frontier=json.loads((D/'round527/pair8192.json').read_text())
    report=dict(format='cryptoqubo.semantic-group-lift-independent-replay.v1',
        complete_paired_semantic_witness_selections=len(selections),exact_XOR_certificates_replayed=certificates,
        paired_representative_negative_NOT_general_ANY_model_bound=True,
        scalar_ANY_model_numerical_status=scalar['status'],numeric_infeasibility_NOT_exact_global_bound=True,
        root_control=dict(modulus=256,variables=root['disjoint_leaf']['existing_variables'],
            maxQ=root['disjoint_leaf']['max_abs_coefficient'],parent_multiplier=root['parent_penalty_multiplier'],
            historical_conservative_parent_multiplier=historical['parent_penalty_multiplier'],
            complete_zero_sets_identical=True,not_catalog_improvement=True),
        verified_retained512_lift=dict(variables=built['disjoint_leaf']['existing_variables'],
            maxQ=built['disjoint_leaf']['max_abs_coefficient'],NNZ=built['disjoint_leaf']['nonzero_coefficients'],
            complete_unit_pairs=built['all_high_orbit_unit_pairs'],port_accounting=built['port_accounting'],
            not_catalog_improvement=True),retained_child_chains=chain_reports,
        frontier8192=dict(status=frontier['status'],numeric_status=frontier['numeric_status'],solutions=frontier['solutions'],
            exact_infeasibility_NOT_claimed=True),safety=safety,
        new_catalog_entries=0,uniform_linear_compiler_proved=False,
        public_catalog_mutated=False,forbidden_server_used=False)
    atomic_json(output,report)
    print(dict(paired_selections=len(selections),exact_XOR_certificates=certificates,
        retained_child=built['disjoint_leaf']['modulus'],new_catalog_entries=0),flush=True)
    return report


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--output',type=Path,required=True)
    a=p.parse_args();run(a.output)
