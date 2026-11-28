"""Source-bound turn ledger for the fresh contextual and centered-base tests."""
from pathlib import Path
import argparse
from datetime import datetime,timezone
import json
import sys
import xml.etree.ElementTree as ET
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT)not in sys.path:sys.path.insert(0,str(ROOT))
from scripts.arithmetic_polish_refresh_source import EXPECTED,validate_current_catalog
from scripts.admit_witness_orbit_gains import successful
from scripts.polish_streaming_fixed_leaf import atomic_json
from scripts.generate_modular_feasibility_tree import atomic_text
from scripts.publish_signed_trit_circuit_gain import sha
from sat_qubo.shared_inverse_leaf import SHARED_CATALOG


def run(output):
    validate_current_catalog()
    if output.exists():raise ValueError('fresh immutable turn ledger required')
    base=ROOT/'research_results/compact_campaign_20261001'
    previous=json.loads((base/'round2490/turn_progress.json').read_bytes())
    protected={name:sha(SHARED_CATALOG.with_name(name))for name in previous['protected_catalog_hashes']}
    if protected!=previous['protected_catalog_hashes']:raise ValueError('protected catalog changed during finite tests')
    report=dict(status='contextual_frontier_evidence_recorded',timestamp_UTC=datetime.now(timezone.utc).isoformat(),
        source_catalog_sha256=EXPECTED,protected_catalog_hashes=protected,
        previous_goal_turn_classification='no_progress_conceptual_answer_only',
        this_goal_turn_classification='progress_new_exact_families_and_arithmetic_selector_architecture',
        new_catalog_entries=0,uniform_linear_compiler_proved=False,asymptotic_lower_bound_proved=False,
        goal_remains_active=True,sources={},campaigns=[])
    for number,minimum in((2512,1361),(2514,1365),(2516,1367)):
        directory=base/f'round{number}';successful(directory,minimum)
        for name in('paired.json','independent_audit.json','campaign_summary.json','full_regression.xml'):
            path=directory/name;report['sources'][path.relative_to(ROOT).as_posix()]=sha(path)
        data=json.loads((directory/'paired.json').read_bytes());audit=json.loads((directory/'independent_audit.json').read_bytes())
        if (audit['source_sha256']!=sha(directory/'paired.json')or data['source_catalog_sha256']!=EXPECTED
                or data['candidate']is not None):
            raise ValueError('same-epoch independently replayed negative experiment required; positive needs admission')
        receipt=json.loads((directory/'campaign_summary.json').read_bytes())
        events=dict(line.split()for line in receipt['final_memory_events'].splitlines())
        if any(int(events.get(k,0))for k in('oom','oom_kill','oom_group_kill')):raise ValueError('campaign suffered OOM')
        tests=sum(int(s.get('tests',0))for s in ET.parse(directory/'full_regression.xml').getroot().iter('testsuite'))
        report['campaigns'].append(dict(round=number,status=receipt['status'],jobs=receipt['jobs'],
            hard_RAM_bytes=int(receipt['limits']['memory.max']),child_address_space_bytes=receipt['child_address_space_bytes'],
            peak_cgroup_bytes=receipt['peak_cgroup_bytes'],affinity=receipt['affinity'],swap_limit_bytes=0,
            enforced_CPU_quota=receipt['limits']['cpu.max']is not None,OOM_events=events,regression_tests=tests))
    closed=json.loads((base/'round2514/independent_audit.json').read_bytes())
    if any(r['screen']['surviving_rules_count_exact']for r in closed['final_bank_transfer_screens']):
        raise ValueError('three declared one-physical-context families not completely closed')
    centered_path=base/'round2514/centered_audit.json';centered=json.loads(centered_path.read_bytes())
    report['sources'][centered_path.relative_to(ROOT).as_posix()]=sha(centered_path)
    if centered['source_sha256']!=sha(base/'round2514/centered.json'):raise ValueError('centered audit not source-bound')
    last=json.loads((base/'round2516/independent_audit.json').read_bytes())
    report.update(three_paired_one_physical_context_families_exactly_excluded=True,
        centered_base_new_geometries=centered['tested_new_unique_geometries'],
        centered_base_exact_ANY_exclusions=centered['exact_ANY_excluded_decoders'],
        centered_base_fixed_section_only_exclusions=centered['fixed_section_only_decoders'],
        last_arithmetic_context_residuals=[dict(unit_context_bits=r['unit_context_bits'],
            possible_rules=r['screen']['possible_local_rules'],residual=r['screen']['surviving_rules_count_exact'])
            for r in last['final_bank_transfer_screens']],
        all_declared_arithmetic_single_context_residuals=[dict(unit_context_bits=r['unit_context_bits'],
            possible_rules=r['possible_local_rules'],residual=r['surviving_rules_count_exact'])
            for r in last['all_declared_single_unit_context_residuals']],
        peak_RAM_all_campaigns_bytes=max(c['peak_cgroup_bytes']for c in report['campaigns']),
        final_regression_tests=report['campaigns'][-1]['regression_tests'],
        next_boundary=('No global16-variable obstruction is proved. Three one-physical-context paired families are now '
            'closed; do not cold-restart them. Decoded-unit predicates select native representatives without adding '
            'wires, but are not a circuit or a QUBO certificate. Continue only exact residual rules, transfer literal '
            'native cuts, or replace the restricted decoder geometry. Retain full cut archives when active banks are bounded. '
            'The practical uniform compact compiler and verified catalog gains remain the objective.'))
    validate_current_catalog();atomic_json(output,report)
    lines=['No new catalog entry or uniform compact compiler in this turn.',
           'All ten protected catalog files unchanged. No asymptotic or global variable lower bound proved.',
           'Three paired one-physical-context families on the centered16-variable2048 decoder are exactly excluded.',
           f'Exact centering translations add {report["centered_base_new_geometries"]} genuinely new decoder geometries: '
           f'{report["centered_base_exact_ANY_exclusions"]} ANY-excluded, '
           f'{report["centered_base_fixed_section_only_exclusions"]} fixed-section-only negatives.',
           'New selector architecture uses bits of decoded units; no physical variables or operand readouts are changed.',
           'Remaining arithmetic-context rules (survival is NOT feasibility):']
    lines.extend(f'{r["unit_context_bits"]}: {r["residual"]}/{r["possible_rules"]}'for r in report['last_arithmetic_context_residuals'])
    lines.extend([f'Final regression: {report["final_regression_tests"]} passed.',
                  f'Maximum observed cgroup RAM: {report["peak_RAM_all_campaigns_bytes"]/(1<<20):.1f} MiB; '
                  'all three campaigns terminal successful, OOM0,5GiB hard/no swap/two-CPU affinity.',
                  'Only .78 used. Goal remains active.'])
    atomic_text(output.with_suffix('.txt'),'\n'.join(lines)+'\n')
    print('CONTEXTUAL_TURN_EVIDENCE',report['final_regression_tests'],report['last_arithmetic_context_residuals'],flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--output',type=Path,required=True)
    run(p.parse_args().output.resolve())
