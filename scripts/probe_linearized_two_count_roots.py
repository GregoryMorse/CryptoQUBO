"""Condition two-clique geometry on mask differences; solve each by GF2.

Try actual parent-cell differences and their one/two-coordinate shells,
then small-support differences. Within each difference every possible
retired-state selector is decided exactly. Integer labelability is a
separate finite scout, never inferred from geometric feasibility alone.
"""
from itertools import combinations
from pathlib import Path
import argparse
import json
import sys
import time
import numpy as np
ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))
from compiler.integer_count_range import prepare, fit, verify
from compiler.affine_count_circuit import literal
from compiler.majority_polarity_ports import orbit_wires
from compiler.two_count_clique_linearization import pair_rows, clique, fixed_difference_geometry
from scripts.probe_lazy_count_band import count_columns
from scripts.derive_dyadic_quadratic_gate_lift import BinarySpan
from scripts.mine_conditioned_facet_carry_coordinates import bit_column
from scripts.publish_signed_trit_circuit_gain import sha
from scripts.polish_streaming_fixed_leaf import atomic_json
from sat_qubo.shared_inverse_leaf import verify_shared_leaf_certificate, SHARED_CATALOG, inverse_leaf_fingerprint


def differences(n, known, wire_masks=()):
    anchors = sorted({a ^ b for a, b in combinations(known, 2)})
    for c in anchors:
        yield c, 'known_pair_difference'
    for c in anchors:
        for i in range(n):
            yield c ^ (1 << i), 'known_difference_radius1'
    for order in range(1, 5):
        for group in combinations(wire_masks, order):
            value = 0
            for mask in group:
                value ^= mask
            yield value, 'Boolean_wire_order'+str(order)
    for weight in range(1, 4):
        for support in combinations(range(n), weight):
            yield sum(1 << i for i in support), 'support'+str(weight)
    for c in anchors:
        for i, j in combinations(range(n), 2):
            yield c ^ (1 << i) ^ (1 << j), 'known_difference_radius2'
    for support in combinations(range(n), 4):
        yield sum(1 << i for i in support), 'support4'


def run(output, seconds=70, wire_differences=False, catalog_modulus=None, lazy_range=False, hidden_wires=False):
    if output.exists() or not 10 <= seconds <= 120:
        raise ValueError('fresh bounded linearized geometry scout required')
    start = time.monotonic()
    if catalog_modulus is None:
        source = ROOT/'research_results/compact_campaign_20261001/round1964/compact.json'
        if sha(source) != 'ca2a4416ae2893fb2b25a7fa0d26f090472d70a98423d21ede781d404a79cf23':
            raise ValueError('reviewed carry source changed')
        child = json.loads(source.read_bytes())['records'][1]['candidate']
    elif catalog_modulus == 32768:
        source = SHARED_CATALOG
        if sha(source) != 'b1b8d173478a97531d3d8b8d79e5290e54cd6874f43a3c4c4469fae9140151a4':
            raise ValueError('reviewed43-port general-count source changed')
        child = next(p for p in json.loads(source.read_bytes())['entries'] if p['modulus'] == catalog_modulus)
        verify_shared_leaf_certificate(child)
    else:
        source = SHARED_CATALOG
        if catalog_modulus != 16384 or sha(source) != '197907a8f71708d65b49a92f5d44e6ac46a58a2101911fdf7f423794ec10bc79':
            raise ValueError('reviewed alternate-width catalog source changed')
        published = next(p for p in json.loads(source.read_bytes())['entries'] if p['modulus'] == catalog_modulus)
        verify_shared_leaf_certificate(published)
        payload = published['affine_port_lift']
        if payload.get('prefix'):
            raise ValueError('this count scout requires independent source cells')
        from compiler.affine_port_dyadic_lift import construct
        from compiler.affine_port_lift_certificate import attach
        child = attach(payload['parent'], construct(payload['parent'], payload['cells'], payload['phase']))
    parent = child['affine_port_lift']['parent']
    source_forms = child['affine_port_lift'].get('forms')
    cells = child['affine_port_lift'].get('cells', [])
    old_states = len(source_forms) if source_forms is not None else len(cells)
    if not 3 <= old_states <= 8:
        raise ValueError('bounded3..8-state count window required')
    words = np.asarray(verify_shared_leaf_certificate(parent)['all_zero_words'], dtype=np.uint64)
    n = parent['variables']
    B = ((words[:, None] >> np.arange(n, dtype=np.uint64)) & 1).astype(np.int64)
    if source_forms is not None:
        A = np.column_stack((np.ones(len(B), dtype=np.int64), B))
        values = [A@np.asarray(f, dtype=np.int64) for f in source_forms]
        if any(np.any((v < 0) | (v > 3)) for v in values):
            raise ValueError('general source count outside0..3 on complete parent care')
        counts = [v//2 for v in values]
    else:
        counts = count_columns(cells, B)
    columns = [bit_column(B[:, i]) for i in range(n)]
    affine = BinarySpan(((1 << len(B))-1, *columns))
    q = [affine.reduce(columns[i] & columns[j])[0] for i, j in combinations(range(n), 2)]
    space = BinarySpan(q)
    pivots = sorted(space.basis)
    def compact(v):
        return sum((v >> p & 1) << i for i, p in enumerate(pivots))
    if any(space.reduce(affine.reduce(bit_column(c))[0])[0] for c in counts):
        raise ValueError('old carry not in complete quadratic care space')
    rows = pair_rows([compact(v) for v in q], n)
    old = [compact(affine.reduce(bit_column(c))[0]) for c in counts]
    problem = prepare(B)
    memo = {}
    source_masks = []
    input_forms = source_forms
    if input_forms is None:
        input_forms = []
        for cell in cells:
            form = np.zeros(n+1, dtype=np.int64)
            for j, p in enumerate(cell['inputs']):
                p = literal(p, cell['phase'] >> j & 1)
                form[0] += p['constant']
                for i, a in p['terms']:
                    form[i+1] += a
            input_forms.append(list(map(int, form)))
    for form in input_forms:
        mask = sum((int(a) & 1) << i for i, a in enumerate(form[1:]))
        parity = tuple(mask >> i & 1 for i in range(n))
        actual = tuple(map(int, form))
        if not verify(problem, parity, actual):
            raise ValueError('known count form not within0..3')
        memo[mask] = dict(form=list(actual), status='existing_exact_count_form')
        source_masks.append(mask)
    baseline_pairs = 0
    for i, j in combinations(range(old_states), 2):
        if clique(rows, source_masks[i]) ^ clique(rows, source_masks[j]) != old[i] ^ old[j]:
            raise ValueError('linearized geometry does not recover a known source pair')
        baseline_pairs += 1
    wire_masks = ()
    wire_audit = None
    if wire_differences:
        available, added, wire_audit = orbit_wires(parent, list(map(int, words)))
        masks = set()
        for port in (*available, *added):
            mask = 0
            for i, value in port['form']['terms']:
                if value % 2:
                    mask ^= 1 << i
            # A Boolean integer-affine wire has bit1 identically zero;
            # its clique must vanish modulo the complete affine care span.
            if clique(rows, mask):
                raise ValueError('Boolean wire does not lie in the quadratic-map zero set')
            masks.add(mask)
        wire_masks = tuple(sorted(masks))
    hidden_wire_audit = None
    if hidden_wires:
        if catalog_modulus != 32768 or not wire_differences:
            raise ValueError('hidden-wire extension is reviewed only on this new32768 source')
        hidden_source = ROOT/'research_results/compact_campaign_20261001/round2058/decompositions.json'
        hidden = json.loads(hidden_source.read_bytes())
        if hidden['source_catalog_sha256'] != sha(source):
            raise ValueError('hidden-wire source catalog differs from current parent')
        masks = set(wire_masks)
        old_count = len(masks)
        checked = 0
        for row in hidden['cases']:
            if row['modulus'] != catalog_modulus or row['result']['forms'] is None:
                continue
            for form in row['result']['forms']:
                if len(form) != n+1 or any(type(v) is not int for v in form):
                    raise ValueError('hidden Boolean form does not align with this parent')
                values = problem['A']@np.asarray(form, dtype=np.int64)
                if np.any((values != 0) & (values != 1)):
                    raise ValueError('hidden form is not Boolean on the complete actual parent chart')
                mask = sum((v & 1) << i for i, v in enumerate(form[1:]))
                if clique(rows, mask):
                    raise ValueError('hidden Boolean wire has nonzero quadratic class')
                masks.add(mask)
                checked += 1
        if len(masks) > 256:
            raise ValueError('bounded hidden-wire pool required')
        wire_masks = tuple(sorted(masks))
        hidden_wire_audit = dict(source_sha256=sha(hidden_source), full_care_forms_verified=checked,
                                new_distinct_masks=len(masks)-old_count, new_physical_variables=0)
    report = dict(status='linearized_two_root_scout_running', source_sha256=sha(source),
        source=str(source.relative_to(ROOT)), source_modulus=child['modulus'],
        source_parent_fingerprint=inverse_leaf_fingerprint(parent), retiring_state_count=old_states,
        care_rows=len(B), parent_variables=n, quotient_dimension=len(pivots),
        complete_selectors_decided_per_difference=True, geometry_uses_no_SAT_or_MILP=True,
        counts={}, geometry_differences_surviving=0, geometry_seeds=[], winner=None,
        known_source_pair_identities_replayed=baseline_pairs,
        free_Boolean_wire_mask_count=len(wire_masks), free_wire_source_audit=wire_audit,
        hidden_wire_audit=hidden_wire_audit,
        catalog_mutated=False, uniform_linear_compiler_proved=False)
    atomic_json(output, report)
    search_start = time.monotonic()
    seen, tried = set(), set()
    range_calls = 0
    if lazy_range:
        from contextlib import nullcontext
        from compiler.lazy_binary_minor_range import solve as lazy_solve
        environment = nullcontext(None)
    else:
        import gurobipy as gp
        environment = gp.Env(empty=True)
    with environment as env:
        if env is not None:
            env.setParam('OutputFlag', 0)
            env.setParam('ThreadLimit', 1)
            env.start()
        for difference, family in differences(n, tuple(memo), wire_masks):
            if time.monotonic()-search_start >= seconds or len(seen) >= 2000000:
                break
            if difference in seen:
                continue
            seen.add(difference)
            report['counts'][family] = report['counts'].get(family, 0)+1
            geometry = fixed_difference_geometry(rows, old, difference)
            if geometry is None:
                continue
            solutions = [w for w in geometry['representatives'] if (w >> n).bit_count() >= 3]
            if not solutions:
                continue
            report['geometry_differences_surviving'] += 1
            # Prefer many retired states and compact coefficient parities.
            solutions.sort(key=lambda w: (-(w >> n).bit_count(),
                (w & ((1 << n)-1)).bit_count()+((w & ((1 << n)-1)) ^ difference).bit_count()))
            for word in solutions[:4]:
                a = word & ((1 << n)-1)
                b = a ^ difference
                selected = [i for i in range(old_states) if word >> (n+i) & 1]
                signature = (min(a, b), max(a, b), tuple(selected))
                if signature in tried:
                    continue
                tried.add(signature)
                value = 0
                for i in selected:
                    value ^= old[i]
                if clique(rows, a) ^ clique(rows, b) != value:
                    raise ValueError('conditional GF2 family failed exact quotient replay')
                record = dict(difference=difference, difference_family=family,
                    parity_masks=[a, b], selected=selected, fits=[],
                    zero_selector_kernel_variants_NOT_exhausted=True)
                forms = []
                for mask in (a, b):
                    if mask not in memo:
                        left = seconds-(time.monotonic()-search_start)
                        if left < .2 or range_calls >= 24:
                            break
                        range_calls += 1
                        parity = tuple(mask >> i & 1 for i in range(n))
                        memo[mask] = (lazy_solve(problem, parity, seconds=min(3, left)) if lazy_range else
                                      fit(problem, parity, env, seconds=min(2, left)))
                        lines = memo[mask].pop('proof_lines', None)
                        if lines is not None:
                            import hashlib
                            proof_path = output.with_name(output.stem+'.mask'+str(mask)+'.drup')
                            proof_path.write_text('\n'.join(lines)+'\n')
                            memo[mask].update(proof_file=proof_path.name,
                                proof_sha256=hashlib.sha256(proof_path.read_bytes()).hexdigest())
                    record['fits'].append(memo[mask])
                    if memo[mask]['form'] is None:
                        break
                    forms.append(memo[mask]['form'])
                if len(report['geometry_seeds']) < 32:
                    report['geometry_seeds'].append(record)
                if len(forms) == 2:
                    parity = np.zeros(len(B), dtype=np.int64)
                    for form in forms:
                        parity ^= (problem['A']@np.asarray(form, dtype=np.int64))//2
                    remainder, phase = affine.reduce(bit_column(parity ^ (sum(counts[i] for i in selected) % 2)))
                    if remainder:
                        raise ValueError('full-care integer count composition failed')
                    report['winner'] = dict(selected=selected, integer_forms=forms,
                        affine_phase=[phase >> i & 1 for i in range(n+1)],
                        predicted_variables=n+old_states-len(selected)+3,
                        original_high_lift_phase=child['affine_port_lift']['phase'],
                        requires_typed_whole_leaf_compilation=True)
                    break
            if report['winner'] is not None:
                break
            if len(seen) % 512 == 0:
                atomic_json(output, report)
        else:
            report['entire_declared_difference_iterator_completed'] = True
    report.update(status='finite_linearized_two_root_scout_finished',
        seconds=time.monotonic()-start, search_seconds=time.monotonic()-search_start,
        unique_differences_checked=len(seen), range_calls=range_calls,
        range_ILP_calls=0 if lazy_range else range_calls, lazy_range_backend=lazy_range,
        all_differences_NOT_exhausted=True, range_variants_NOT_exhausted=True)
    if report['winner'] is not None and source_forms is not None:
        from compiler.general_count_dyadic_lift import construct as general_construct, attach as general_attach
        from compiler.certified_cell_gauge import best_zero_word_gauge
        winner = report['winner']
        phase = [a ^ b for a, b in zip(winner['original_high_lift_phase'], winner['affine_phase'])]
        new_forms = [f for j, f in enumerate(source_forms) if j not in winner['selected']]
        new_forms += winner['integer_forms']
        point = general_attach(parent, general_construct(parent, new_forms, phase))
        point, gauge = best_zero_word_gauge(point)
        if point['variables'] != winner['predicted_variables'] or point['verification']['unit_pairs'] != child['modulus']//2:
            raise ValueError('new general-count retirement failed whole typed arithmetic replay')
        report.update(candidate=point, gauge=gauge)
    atomic_json(output, report)
    print('LINEARIZED_ROOTS', report['winner'], 'differences', len(seen),
          'survivors', report['geometry_differences_surviving'], 'seconds', report['seconds'], flush=True)


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--output', type=Path, required=True)
    p.add_argument('--seconds', type=float, default=70)
    p.add_argument('--wire-differences', action='store_true')
    p.add_argument('--catalog-modulus', type=int)
    p.add_argument('--lazy-range', action='store_true')
    p.add_argument('--hidden-wires', action='store_true')
    args = p.parse_args()
    run(args.output, args.seconds, args.wire_differences, args.catalog_modulus, args.lazy_range, args.hidden_wires)
