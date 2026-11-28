"""Use existing symplectic/care-kernel primitives on current typed parents."""
from pathlib import Path
import argparse
import copy
import json
import sys
import time
import xml.etree.ElementTree as ET
import numpy as np
ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))
from compiler.current_care_technology import search
from compiler.zero_chart_dyadic_lift import chart
from compiler.butterfly_rewriter import program_for
from compiler.general_count_dyadic_lift import construct, attach, verify
from compiler.certified_cell_gauge import zero_word_gauge_choice, gauged_lift
from scripts.current_cell_source import EXPECTED
from scripts.polish_streaming_fixed_leaf import atomic_json
from scripts.publish_signed_trit_circuit_gain import sha
from sat_qubo.shared_inverse_leaf import (SHARED_CATALOG, compile_shared_inverse_leaf,
    verify_shared_leaf_certificate, inverse_leaf_fingerprint, metrics, shared_leaf_rank)


def run(which, output, *, modulus=32768, count_seed_source=None):
    if (output.exists() or sha(SHARED_CATALOG) != EXPECTED or which not in ('primary', 'alternate')
            or modulus not in (16384, 32768) or (which == 'alternate' and modulus != 32768)):
        raise ValueError('fresh source-bound current-parent technology search required')
    suites = list(ET.parse(output.parent/'controls.xml').getroot().iter('testsuite'))
    if (sum(int(s.get('tests', 0)) for s in suites) < 15
            or any(int(s.get(k, 0)) for s in suites for k in ('errors', 'failures', 'skipped'))):
        raise ValueError('all15 anchor/nonunimodular/constant/counter/flattening/seed controls required')
    started = time.monotonic(); current = compile_shared_inverse_leaf(modulus)
    parent = (compile_shared_inverse_leaf(modulus//2) if which == 'primary'
              else copy.deepcopy(current['affine_port_lift']['parent']))
    parent['verification'] = verify_shared_leaf_certificate(parent)
    words, physical, carry = chart(parent); n = parent['variables']
    bits = np.asarray(words, dtype=np.uint64)
    B = ((bits[:, None] >> np.arange(n, dtype=np.uint64)) & 1).astype(np.int64)
    forms = [[0]+[int(i == j) for j in range(n)] for i in range(n)]
    has_positive_program = 'certified_cell_program' in parent or 'affine_count_dag' in parent
    parent_atoms = program_for(parent)['atoms'] if has_positive_program else []
    for atom in parent_atoms:
        if atom['kind'] == 'integer_root':
            f = [atom['form']['constant']]+[0]*n
            for i, value in atom['form']['terms']:
                f[i+1] += value
            forms.append(f)
    source_hashes = {}
    if which == 'alternate':
        if inverse_leaf_fingerprint(parent) != '383293f1b9806c4eaefc579fb51d67c1cd770a26fbdd4d1f1bf1d30e8e2698f6':
            raise ValueError('actual alternate35-port source changed')
        for name, key in (('round2086/cosets.json', 'wires'), ('round2152/bank32768.json', 'new_forms')):
            path = ROOT/'research_results/compact_campaign_20261001'/name; saved = json.loads(path.read_bytes())
            if saved['parent_fingerprint'] != inverse_leaf_fingerprint(parent):
                raise ValueError('known readout source uses another actual parent')
            source_hashes[name] = sha(path)
            forms += [w['form'] for w in saved['wires']] if key == 'wires' else saved['result']['new_forms']
    path = ROOT/'research_results/compact_campaign_20261001/round2174/parent_carries.json'
    saved = json.loads(path.read_bytes()); source_hashes['round2174/parent_carries.json'] = sha(path)
    for case in saved['cases']:
        if case['fingerprint'] == inverse_leaf_fingerprint(parent):
            for factor in case['analysis'].get('factors', []):
                if factor.get('targeted_anchor', {}).get('input_forms') is not None:
                    forms += factor['targeted_anchor']['input_forms']
    report = dict(status='current_parent_technology_running', parent_kind=which,
        parent_modulus=parent['modulus'], target_modulus=modulus,
        parent_has_flat_positive_program=has_positive_program,
        parent_arithmetic_proof_kind=next(k for k in ('affine_port_lift', 'affine_count_dag', 'free_high_orbit') if k in parent),
        source_catalog_sha256=EXPECTED, source_fingerprint=inverse_leaf_fingerprint(parent),
        target_fingerprint=inverse_leaf_fingerprint(current), source_files_sha256=source_hashes,
        complete_parent_rows=len(B), parent_variables=n, current_target_variables=current['variables'],
        catalog_mutated=False, uniform_linear_compiler_proved=False,
        scope='Existing rank/care-kernel and symplectic counter functions reused on this NEW current chart. '
              'Physical inputs,integer-root residuals and matching source-verified extra Boolean readouts. '
              'Five/seven-input counters,exact care relations and honest helper costs. '
              'High reuse checks literal polarities unless an antipodal-care lemma excludes it. '
              'General even count flattening can remove a helper WITHOUT a free high bit; '
              'otherwise a GENUINE helper is charged. Bounded search,not a general exclusion.')
    atomic_json(output, report)
    teacher_seeds = []
    teacher = current.get('affine_port_lift', {})
    if ('forms' in teacher and inverse_leaf_fingerprint(teacher['parent']) == inverse_leaf_fingerprint(parent)):
        pairs = [(i, j) for i in range(n) for j in range(i+1, n)]; code = 0
        for f in teacher['forms']:
            code ^= sum(((f[i+1] & 1)*(f[j+1] & 1)) << k for k, (i, j) in enumerate(pairs))
        teacher_seeds.append(code)
    count_seeds = []
    if count_seed_source is not None:
        recovered = json.loads(count_seed_source.read_bytes())
        if (recovered['source_catalog_sha256'] != EXPECTED
                or recovered['source_fingerprint'] != inverse_leaf_fingerprint(parent)):
            raise ValueError('recovered count seeds belong to another source frame')
        count_seeds = recovered['verified_count_forms']
        report['count_seed_source_sha256'] = sha(count_seed_source)
        if not count_seeds:
            report.update(status='no_new_verified_count_seed_NOT_infeasibility',
                          identical_search_NOT_repeated=True, seconds=time.monotonic()-started)
            atomic_json(output, report)
            print('CURRENT_TECH', which, modulus, report['status'], flush=True)
            return report
    result = search(B, carry, forms, seconds=50, maximum_outputs=current['variables']-n-2,
                    seed=2176 if which == 'primary' else 2177, seed_codes=teacher_seeds,
                    count_form_seeds=count_seeds)
    report['search'] = result
    if result['witness'] is not None:
        found = result['witness']; report['predicted_variables'] = n+found['physical_output_cost']+1
        report['predicted_auxiliary_outputs'] = found['genuine_auxiliary_outputs']
        if not has_positive_program or any(b['weights'] != [2] or b['decoder_mask'] != [1] for b in found['blocks']):
            report['status'] = 'FULL_CARE_mixed_counter_identity_NEEDS_honest_portable_helper_certificate'
            report['opaque_parent_count_composition_required'] = not has_positive_program
            report['MUST_NOT_promote_as_aux0_or_use_stale_general_count_proof'] = True
        else:
            raw = attach(parent, construct(parent, [b['form'] for b in found['blocks']], found['phase']))
            independent = verify(parent, raw)
            gauge, _ = zero_word_gauge_choice(raw, independent['all_zero_words'])
            point = gauged_lift(raw, gauge); point['metrics'] = metrics(point)
            public = verify_shared_leaf_certificate(point)
            report.update(status='PUBLIC_API_VERIFIED_current_parent_technology_gain', point=point,
                public_verification=public, genuine_improvement=shared_leaf_rank(point) < shared_leaf_rank(current))
    else:
        report['status'] = 'bounded_current_parent_technology_unresolved_NOT_infeasibility'
    report['seconds'] = time.monotonic()-started; atomic_json(output, report)
    print('CURRENT_TECH', which, modulus, report['status'], 'nodes', result['nodes'],
          'counter_planes', result['counter_planes'], 'new_vars', report.get('predicted_variables'), flush=True)


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__); p.add_argument('--parent', choices=('primary', 'alternate'), required=True)
    p.add_argument('--output', type=Path, required=True); p.add_argument('--modulus', type=int, default=32768)
    p.add_argument('--count-seeds', type=Path)
    a = p.parse_args(); run(a.parent, a.output.resolve(), modulus=a.modulus, count_seed_source=a.count_seeds)
