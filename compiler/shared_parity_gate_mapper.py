"""One explicitly charged parity helper reused by a whole rank-window circuit.

Use the existing rowspace gate bank,then test exact span membership after
adding ONE XOR3 direction. Only survivors receive finite minimum-cardinality
cell selection. A virtual XOR is never silently a free integer-affine wire.
The scope is one quadratic representative and a finite input-readout bank.
"""
from itertools import combinations, chain
import time
import numpy as np
from compiler.affine_count_circuit import expression
from compiler.certified_cell_program import FORMAT, coefficients
from compiler.current_care_technology import pack
from compiler.gate_plane_selection import select as select_gate_planes
from compiler.parity_majority_macros import replay
from compiler.quadratic_carry_chart import prepare_full_care
from scripts.derive_dyadic_quadratic_gate_lift import BinarySpan
from scripts.probe_carry_quadratic_rank import matrix_rows, gate_bank_for_rowspace, wedge


def search(B, carry, input_forms, representative_code, *, maximum_outputs=6, seconds=90):
    started = time.monotonic(); deadline = started+seconds; B = np.asarray(B, dtype=np.int64)
    if (B.ndim != 2 or not 1 <= len(B) <= 8192 or not 1 <= B.shape[1] <= 40
            or np.any((B != 0) & (B != 1)) or not 1 <= len(input_forms) <= 96
            or type(carry) is not int or carry < 0 or carry.bit_length() > len(B)
            or not 1 <= maximum_outputs <= 6 or not 1 <= seconds <= 180):
        raise ValueError('bounded complete-care shared-parity rank window required')
    n = B.shape[1]; A = np.column_stack((np.ones(len(B), dtype=np.int64), B)); full = (1 << len(B))-1
    physical = tuple(map(pack, B.T)); affine = BinarySpan((full, *physical))
    if len(affine.basis) != n+1:
        raise ValueError('independent complete-care physical-affine source chart required')
    pairs = tuple(combinations(range(n), 2))
    if type(representative_code) is not int or not 0 <= representative_code < 1 << len(pairs):
        raise ValueError('literal bounded quadratic representative required')
    actual = 0
    for k, (i, j) in enumerate(pairs):
        if representative_code >> k & 1:
            actual ^= physical[i] & physical[j]
    if affine.reduce(actual ^ carry)[0]:
        raise ValueError('quadratic representative does not encode THIS full-care carry')
    forms = []; truths = []; masks = []; seen = set()
    for source in input_forms:
        f = tuple(source)
        if len(f) != n+1 or any(type(v) is not int for v in f) or sum(map(abs, f)) >= 2**20:
            raise ValueError('bounded literal input Boolean readout required')
        f = min(f, (1-f[0], *[-v for v in f[1:]]))
        if f in seen:
            continue
        values = A @ np.asarray(f, dtype=np.int64)
        if np.any((values != 0) & (values != 1)):
            raise ValueError('shared-parity input is not INTEGER Boolean on complete care')
        seen.add(f); forms.append(f); truths.append(pack(values))
        masks.append(sum((v & 1) << i for i, v in enumerate(f[1:])))
    roots = [(f[0], f[1:]) for f in forms]; rows = matrix_rows(representative_code, n)
    formal_base, formal_target, profile = gate_bank_for_rowspace(rows, roots)
    r = profile['rank']
    if not 2 <= r <= 12:
        raise ValueError('finite rank2..12 rowspace window required')
    raw = BinarySpan(tuple(rows)); vectors = tuple(raw.basis[p][0] for p in sorted(raw.basis))
    R = BinarySpan(vectors); classes = {}; coordinates = []
    parity_truths = []
    for mask in vectors:
        truth = 0
        for i, col in enumerate(physical):
            if mask >> i & 1:
                truth ^= col
        parity_truths.append(truth)
    exterior_truths = [affine.reduce(a & b)[0] for a, b in combinations(parity_truths, 2)]
    care_span = BinarySpan(tuple(exterior_truths)); pivots = sorted(care_span.basis)
    compact = lambda value: sum((value >> p & 1) << i for i, p in enumerate(pivots))
    if care_span.reduce(affine.reduce(carry)[0])[0]:
        raise ValueError('carry left the supposedly containing rowspace CARE quotient')
    care_labels = list(map(compact, exterior_truths))
    def project(plane):
        label = 0
        for i, value in enumerate(care_labels):
            if plane >> i & 1:
                label ^= value
        return label
    target = compact(affine.reduce(carry)[0]); base = {}
    for plane, cell in formal_base.items():
        label = project(plane)
        if label:
            base.setdefault(label, cell)
    if project(formal_target) != target:
        raise ValueError('compressed rowspace CARE target failed exact source replay')
    for i, mask in enumerate(masks):
        rem, coordinate = R.reduce(mask); classes.setdefault(rem, []).append(i); coordinates.append(coordinate)
    report = dict(status='shared_parity_window_budget_NOT_infeasibility', witness=None,
        source_inputs=len(forms), rank=r, base_gate_planes=len(base),
        formal_exterior_dimension=r*(r-1)//2, exterior_care_quotient_dimension=len(pivots),
        maximum_physical_outputs=maximum_outputs, candidates=0, duplicate_or_free_masks=0,
        rowspace_candidates=0, span_survivors=0, exact_cover_calls=0,
        large_gate_banks_unresolved=0, new_free_readouts=0, candidate_iterator_completed=False,
        verified_new_free_readout_forms=[], prefix_decode_modes_tested={'0': 0, '1': 0},
        parity_arity_census={}, selector_unknown_or_native_negatives=0,
        scope='THIS formal polar rowspace,modulo its COMPLETE quadratic-care quotient;'
              'rowspace-contained AND/MAJ cells;THIS readout bank plusONE XOR2orXOR3. '
              'No all-care-representative,circuit,or QUBO minimum is asserted.',
        all_helpers_honestly_charged=True, candidate_records=[])

    def finish(bank, selected, virtual_form=None, helper_indices=None, prefix_decoding=0):
        axis = n; blocks = []; literal_forms = [list(f) for f in forms]
        if virtual_form is not None:
            if helper_indices is not None:
                total = [sum(forms[i][j] for i in helper_indices) for j in range(n+1)]
                blocks.append(dict(form=total, weights=[2], decoder_mask=[prefix_decoding], role='shared_XOR3_intermediate'))
                virtual_form = [*total, -2]; axis += 1
                literal_forms = [[*f, 0] for f in literal_forms]
            literal_forms.append(list(virtual_form))
        semantic = []; chosen_cells = []
        for label in selected:
            cell = bank[label]
            incoming = [literal_forms[i] for i in cell['indices']]
            form = [sum(f[j] if j < len(f) else 0 for f in incoming) for j in range(axis+1)]
            blocks.append(dict(form=form, weights=[2], decoder_mask=[1], role='semantic_'+cell['kind']))
            semantic.append(axis); axis += 1; chosen_cells.append(cell)
        if not blocks or axis-n > maximum_outputs:
            raise ValueError('shared parity selection lost its charged physical-output budget')
        program = dict(format=FORMAT, variables=axis, atoms=[]); cursor = n
        for j, block in enumerate(blocks):
            terms = [(i, v) for i, v in enumerate(block['form'][1:]) if v]
            terms += [(cursor+i, -v) for i, v in enumerate(block['weights'])]
            program['atoms'].append(dict(id='shared_parity:'+str(j), kind='integer_root',
                                         form=expression(block['form'][0], terms)))
            cursor += len(block['weights'])
        network = dict(blocks=blocks, program=program, coefficients=coefficients(program))
        extended = replay(B, network); output = np.zeros(len(B), dtype=np.int64)
        if helper_indices is not None and prefix_decoding:
            output ^= extended[:, n]
        for axis in semantic:
            output ^= extended[:, axis]
        rem, phase = affine.reduce(pack(output) ^ carry)
        if rem:
            raise ValueError('selected shared-parity network failed independent FULL-care carry identity')
        return dict(network=network, cells=chosen_cells, phase=[phase >> i & 1 for i in range(n+1)],
            physical_output_cost=program['variables']-n,
            genuine_auxiliary_outputs=int(helper_indices is not None and not prefix_decoding),
            circuit_intermediate_outputs=int(helper_indices is not None),
            prefix_count_phase=prefix_decoding,
            full_care_topological_digits_and_carry_identity_verified=True,
            existing_cascaded_certificate_available=helper_indices is not None,
            actual_input_forms=[list(f) for f in forms],
            virtual_readout_form=list(virtual_form) if virtual_form is not None else None,
            helper_input_indices=list(helper_indices) if helper_indices is not None else None)

    def select(bank, budget, virtual_form=None, helper_indices=None, prefix_decoding=0, wanted=None):
        wanted = target if wanted is None else wanted
        if not bank or budget < 1 or BinarySpan(tuple(bank)).reduce(wanted)[0]:
            return None
        report['span_survivors'] += 1
        if len(bank) > 512:
            report['large_gate_banks_unresolved'] += 1
            return None
        report['exact_cover_calls'] += 1; labels = tuple(bank)
        left = min(.35, deadline-time.monotonic())
        if left < .05:
            return None
        result = select_gate_planes(labels, wanted, budget, seconds=left)
        if result['selected'] is None and not result['exact_cardinality_search']:
            report['selector_unknown_or_native_negatives'] += 1
        if result['selected'] is None or len(result['selected']) > budget:
            return None
        return finish(bank, [labels[i] for i in result['selected']], virtual_form, helper_indices, prefix_decoding)

    baseline = select(base, maximum_outputs)
    if baseline is not None:
        return dict(report, status='exact_full_care_shared_parity_network', witness=baseline,
                    seconds=time.monotonic()-started)
    problem = prepare_full_care(B); D = problem['denominator']; new_index = len(forms)
    sample = np.asarray(sorted(set([*problem['minor_rows'], *range(0, len(B), max(1, len(B)//100))])), dtype=int)
    known_masks = set(masks) | {0}; seen_masks = set(); inside = classes.get(0, [])
    for indices in chain(combinations(range(len(forms)), 2), combinations(range(len(forms)), 3)):
        if time.monotonic() >= deadline:
            break
        mask = 0
        for i in indices:
            mask ^= masks[i]
        report['candidates'] += 1
        arity = str(len(indices)); report['parity_arity_census'][arity] = report['parity_arity_census'].get(arity, 0)+1
        if mask in known_masks or mask in seen_masks:
            report['duplicate_or_free_masks'] += 1; continue
        seen_masks.add(mask); rem, coord = R.reduce(mask); group = classes.get(rem, [])
        if len(group) < 2 and (rem or not inside):
            continue
        report['rowspace_candidates'] += 1; bank = dict(base)
        if not rem:
            for i in inside:
                plane = project(wedge(coord, coordinates[i], r))
                if plane:
                    bank.setdefault(plane, dict(kind='and', indices=(new_index, i), cost=0))
        for i, j in combinations(group, 2):
            plane = project(wedge(coord ^ coordinates[i], coord ^ coordinates[j], r))
            if plane:
                bank.setdefault(plane, dict(kind='majority', indices=(new_index, i, j), cost=0))
        inputs = [truths[i] for i in indices]
        helper_truth = inputs[0] & inputs[1]
        if len(inputs) == 3:
            helper_truth ^= (inputs[0] & inputs[2]) ^ (inputs[1] & inputs[2])
        helper_class = affine.reduce(helper_truth)[0]
        helper_plane = None if care_span.reduce(helper_class)[0] else compact(helper_class)
        bank_span = BinarySpan(tuple(bank))
        modes = [0] if not bank_span.reduce(target)[0] else []
        if helper_plane is not None and not bank_span.reduce(target ^ helper_plane)[0]:
            modes.append(1)
        if not modes:
            continue
        truth = 0
        for i in indices:
            truth ^= truths[i]
        minor = np.asarray([truth >> i & 1 for i in problem['minor_rows']], dtype=np.int64)
        numerator = problem['numerator'] @ minor; free = None
        if not np.any(numerator % D):
            candidate = numerator//D
            expected_sample = np.asarray([truth >> i & 1 for i in sample], dtype=np.int64)
            if np.array_equal(A[sample] @ candidate, expected_sample):
                values = A @ candidate
                if np.all((values == 0) | (values == 1)) and pack(values) == truth:
                    free = list(map(int, candidate)); report['new_free_readouts'] += 1
                    if len(report['verified_new_free_readout_forms']) < 128:
                        report['verified_new_free_readout_forms'].append(free)
        helper = None if free is not None else indices
        budget = maximum_outputs-int(helper is not None)
        if len(report['candidate_records']) < 64:
            report['candidate_records'].append(dict(mask=mask, helper_indices=list(indices),
                                                   gate_planes=len(bank), helper_cost=int(helper is not None)))
        witness = None
        for mode in modes:
            if free is not None and mode:
                continue  # No physical parity-count intermediate is allocated.
            report['prefix_decode_modes_tested'][str(mode)] += 1
            witness = select(bank, budget, free if free is not None else [], helper, mode,
                             target ^ (helper_plane if mode else 0))
            if witness is not None:
                break
        if witness is not None:
            report.update(status='exact_full_care_shared_parity_network', witness=witness); break
    else:
        report['candidate_iterator_completed'] = True
        report['status'] = 'finite_shared_parity_window_completed'
    report['seconds'] = time.monotonic()-started
    return report
