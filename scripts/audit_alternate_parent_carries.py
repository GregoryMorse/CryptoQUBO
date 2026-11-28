"""Compare arithmetic carry geometry on VERIFIED alternate parent charts."""
from pathlib import Path
import argparse
import copy
import sys
import time
import xml.etree.ElementTree as ET
import numpy as np
ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))
from compiler.quadratic_carry_chart import analyze, pack
from compiler.zero_chart_dyadic_lift import energy
from compiler.general_count_dyadic_lift import construct, attach, verify
from compiler.certified_cell_gauge import zero_word_gauge_choice, gauged_lift
from scripts.current_cell_source import EXPECTED
from scripts.polish_streaming_fixed_leaf import atomic_json
from scripts.publish_signed_trit_circuit_gain import sha
from sat_qubo.shared_inverse_leaf import (SHARED_CATALOG, compile_shared_inverse_leaf,
    verify_shared_leaf_certificate, inverse_leaf_fingerprint, metrics)


def run(output):
    if output.exists() or sha(SHARED_CATALOG) != EXPECTED:
        raise ValueError('fresh audit of the reviewed unchanged catalog required')
    suites = list(ET.parse(output.parent/'controls.xml').getroot().iter('testsuite'))
    if (sum(int(s.get('tests', 0)) for s in suites) < 5
            or any(int(s.get(k, 0)) for s in suites for k in ('errors', 'failures', 'skipped'))):
        raise ValueError('all exact dual/factor/anchor controls required')
    started = time.monotonic()
    sources = [(f'primary_{m}', compile_shared_inverse_leaf(m)) for m in (4096, 8192, 16384, 32768)]
    alternate = copy.deepcopy(sources[-1][1]['affine_port_lift']['parent'])
    if inverse_leaf_fingerprint(alternate) != '383293f1b9806c4eaefc579fb51d67c1cd770a26fbdd4d1f1bf1d30e8e2698f6':
        raise ValueError('actual alternate16384parent changed')
    sources.insert(3, ('actual_alternate_16384', alternate))
    earlier_alternate = copy.deepcopy(sources[2][1]['affine_port_lift']['parent'])
    sources.insert(2, ('actual_alternate_8192', earlier_alternate))
    report = dict(status='alternate_parent_carry_audit_running', source_catalog_sha256=EXPECTED,
        cases=[], proposals=[], catalog_mutated=False, uniform_linear_compiler_proved=False,
        scope='Complete typed-verified parent zero charts,not projections of another parent. '
              'Exact quadratic-span membership with dual controls. Formal polar rank is for ONE representative,not a global minimum. '
              'Anchor-based MAJ technology map replays INTEGER Boolean inputs;virtual XORs are never assumed free.')
    atomic_json(output, report)
    for name, parent in sources:
        begin = time.monotonic(); n, m = parent['variables'], parent['modulus']
        if not 1 <= n <= 44 or not 4 <= m <= 32768:
            raise ValueError('bounded read-only chart audit guard exceeded')
        proof = verify_shared_leaf_certificate(parent); words = list(map(int, proof['all_zero_words']))
        if not words or len(words) > 16384 or len(set(words)) != len(words):
            raise ValueError('complete bounded distinct source zero chart required')
        covered = set(); carry = []
        for word in words:
            if energy(parent['coefficients'], n, word) != 0:
                raise ValueError('typed source word changed energy')
            x, y = (parent[s+'_offset']+sum(v*(word >> i & 1) for i, v in enumerate(parent[s+'_weights']))
                    for s in ('left', 'right'))
            if x*y % m != 1:
                raise ValueError('source zero changed inverse arithmetic')
            covered.add((x % m, y % m)); carry.append(((x*y-1)//m) % 2)
        if covered != {(x, pow(x, -1, m)) for x in range(1, m, 2)}:
            raise ValueError('source typed zero chart misses a unit inverse pair')
        bits = np.asarray(words, dtype=np.uint64)
        B = ((bits[:, None] >> np.arange(n, dtype=np.uint64)) & 1).astype(np.int64)
        audit = analyze(B, pack(carry), anchor_seconds=1); case = dict(name=name, modulus=m, next_modulus=2*m,
            fingerprint=inverse_leaf_fingerprint(parent), variables=n, complete_unit_pairs=len(covered), analysis=audit)
        forms = audit.get('anchored_count_forms')
        if forms is not None:
            case['predicted_next_variables'] = n+len(forms)+1
            current = compile_shared_inverse_leaf(2*m) if 2*m <= 32768 else None
            useful = current is None or case['predicted_next_variables'] <= current['variables']
            if useful and forms and n <= 40 and 2*m <= 32768 and n+len(forms)+1 <= 48:
                raw = attach(parent, construct(parent, forms, audit['anchored_lift_phase']))
                independent = verify(parent, raw); gauge, _ = zero_word_gauge_choice(raw, independent['all_zero_words'])
                point = gauged_lift(raw, gauge); point['metrics'] = metrics(point)
                public = verify_shared_leaf_certificate(point)
                candidate_score = (point['variables'], point['metrics']['maxQ'], point['metrics']['nnz'], point['metrics']['L1'])
                old_metrics = metrics(current)
                old_score = (current['variables'], old_metrics['maxQ'], old_metrics['nnz'], old_metrics['L1'])
                case['candidate_score'] = candidate_score
                if candidate_score < old_score:
                    report['proposals'].append(dict(source=name, point=point, verification=public,
                        source_polynomial_and_carry_verified=True))
            elif useful:
                case['constructor_scope_pending_NOT_published'] = True
        case['seconds'] = time.monotonic()-begin; report['cases'].append(case); atomic_json(output, report)
        print('PARENT_CARRY', name, 'vars', n, 'quadratic', audit['carry_in_quadratic_span'],
              'rank', audit.get('formal_polar_rank'), 'anchored', audit.get('anchored_MAJ_mapping_all_factors_free'), flush=True)
    report.update(status='alternate_parent_carry_audit_completed', seconds=time.monotonic()-started)
    atomic_json(output, report)


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__); p.add_argument('--output', type=Path, required=True)
    a = p.parse_args(); run(a.output.resolve())
