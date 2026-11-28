"""Costed sequential parity/majority cells on complete, verified care charts.

XOR_i MAJ(x_i,d,e)=MAJ(XOR_i x_i,d,e) for an ODD number of x_i.
More generally,the latter circuit is available for ANY parity input: a binary
count first exposes its parity as an integer-affine readout,then one MAJ cell
consumes it. Every count bit is a real helper unless explicitly decoded.

The finite matcher allows arbitrary GF2-affine parity wires,not just free
integer-affine Boolean wires. It never calls a virtual XOR a free input.
"""
from itertools import combinations
import time
import numpy as np
from compiler.affine_count_circuit import expression
from compiler.certified_cell_program import FORMAT, coefficients
from compiler.bulk_free_readout_cells import product_labels
from compiler.current_care_technology import pack
from scripts.derive_dyadic_quadratic_gate_lift import BinarySpan
from scripts.probe_carry_quadratic_rank import relation_coset


def xor_selected(columns, word):
    result = 0
    while word:
        bit = word & -word; result ^= columns[bit.bit_length()-1]; word ^= bit
    return result


def construct(parent_width, parity_forms, common_forms):
    """Return a positive integer-root program and honest sequential blocks."""
    forms = [tuple(f) for f in (*parity_forms, *common_forms)]
    if (type(parent_width) is not int or not 1 <= parent_width <= 40
            or not 0 <= len(parity_forms) <= 63 or len(common_forms) != 2
            or any(len(f) != parent_width+1 or any(type(v) is not int for v in f)
                   or sum(map(abs, f)) >= 2**20 for f in forms)):
        raise ValueError('bounded literal parity/majority macro forms required')
    helper_count = max(0, len(parity_forms).bit_length()-1)
    helpers = [2 << i for i in range(helper_count)]
    summed = [sum(f[j] for f in parity_forms) for j in range(parent_width+1)]
    blocks = []
    if helpers:
        blocks.append(dict(form=summed, weights=helpers, decoder_mask=[0]*helper_count,
                           role='genuine_parity_count_helpers'))
    second = [summed[j]+sum(f[j] for f in common_forms) for j in range(parent_width+1)]
    second += [-w for w in helpers]
    blocks.append(dict(form=second, weights=[2], decoder_mask=[1], role='semantic_majority'))
    width = parent_width+helper_count+1
    program = dict(format=FORMAT, variables=width, atoms=[]); axis = parent_width
    for j, block in enumerate(blocks):
        terms = [(i, v) for i, v in enumerate(block['form'][1:]) if v]
        terms += [(axis+i, -w) for i, w in enumerate(block['weights'])]
        program['atoms'].append(dict(id='parity_majority:'+str(j), kind='integer_root',
                                     form=expression(block['form'][0], terms)))
        axis += len(block['weights'])
    return dict(blocks=blocks, physical_output_cost=helper_count+1,
                genuine_auxiliary_outputs=helper_count, program=program,
                coefficients=coefficients(program),
                arithmetic_or_parent_certificate_NOT_implied=True)


def replay(B, macro):
    """Independently extend ALL supplied rows by unique sequential digits."""
    values = np.asarray(B, dtype=np.int64)
    if values.ndim != 2 or np.any((values != 0) & (values != 1)):
        raise ValueError('Boolean complete source rows required')
    for block in macro['blocks']:
        if (len(block['form']) != values.shape[1]+1
                or block['weights'] != [2 << i for i in range(len(block['weights']))]):
            raise ValueError('topological ordinary binary count block required')
        count = block['form'][0]+values @ np.asarray(block['form'][1:], dtype=np.int64)
        if np.any((count < 0) | (count >= 1 << (len(block['weights'])+1))):
            raise ValueError('macro count left complete preceding zero-graph range')
        digits = np.column_stack([(count >> (i+1)) & 1 for i in range(len(block['weights']))])
        residual = count-digits @ np.asarray(block['weights'], dtype=np.int64)
        if np.any((residual != 0) & (residual != 1)):
            raise ValueError('macro lost unique adjacent-root binary residual')
        values = np.column_stack((values, digits))
    if values.shape[1] != macro['program']['variables']:
        raise ValueError('macro output width mismatch')
    return values


def best_exchange(B, old, wire_forms, *, seconds=90, maximum_parity_inputs=63):
    """Group root pairs by their exact GF2 difference,then solve gated spans.

    For D=d XOR e,MAJ(x,d,e)=d XOR D*(x XOR d). Modulo the free physical
    affine phase,the geometric question is which old-state subsets lie in
    D times the physical-affine span. Exact elimination answers that first.
    Short parity representations are optimized heuristically inside the
    exact kernel;they are not claimed globally minimum.
    """
    started = time.monotonic(); deadline = started+seconds
    B = np.asarray(B, dtype=np.int64); old = tuple(old)
    if (not 1 <= seconds <= 180 or not 1 <= maximum_parity_inputs <= 63
            or B.ndim != 2 or not 1 <= len(B) <= 8192 or not 1 <= B.shape[1] <= 40
            or np.any((B != 0) & (B != 1)) or not 3 <= len(old) <= 8
            or not 2 <= len(wire_forms) <= 320):
        raise ValueError('bounded exact source-care macro search required')
    n = B.shape[1]; d = n+1; k = len(old); full = (1 << len(B))-1
    A = np.column_stack((np.ones(len(B), dtype=np.int64), B))
    physical = tuple(map(pack, B.T)); affine = (full, *physical)
    roots = [tuple(f) for f in wire_forms]; wires = []; masks = []
    for f in roots:
        if len(f) != d or any(type(v) is not int for v in f) or sum(map(abs, f)) >= 2**20:
            raise ValueError('bounded literal free-readout forms required')
        values = A @ np.asarray(f, dtype=np.int64)
        if np.any((values != 0) & (values != 1)):
            raise ValueError('macro root is not integer Boolean on complete care')
        wires.append(pack(values)); masks.append(sum((v & 1) << i for i, v in enumerate(f[1:])))
    if len(BinarySpan(tuple(masks)).basis) != n:
        raise ValueError('root bank must span every physical parity direction')
    labels = product_labels(affine, old, wires); q, c = labels['q'], labels['c']
    groups = {}
    for i, j in combinations(range(len(roots)), 2):
        delta = masks[i] ^ masks[j]
        if delta:
            groups.setdefault(delta, []).append((i, j))
    report = dict(status='parity_majority_macro_budget_NOT_infeasibility', best=None,
        best_variable_gain=0, root_pairs=sum(map(len, groups.values())), difference_groups=len(groups),
        groups_processed=0, groups_with_retirable_old_subsets=0, productive_geometries=0,
        candidate_truth_replays=0, complete_geometry_scan=False, cost_scan_completed=False,
        physical_outputs_include_ALL_parity_helpers=True,
        source_products_full_care_replayed=labels['products_replayed'], outside_product_rank=labels['rank'],
        parity_representation_optimization_is_heuristic=True, global_QUBO_lower_bound=False)
    full_span = BinarySpan(tuple([*affine, *old])); old_mask = (1 << k)-1
    best_score = (0, 0, 0); stopped = False
    for delta, pairs in groups.items():
        if time.monotonic() >= deadline:
            stopped = True; break
        i, j = pairs[0]
        outside = [q[i][a] ^ q[j][a] for a in range(len(roots))]
        inside = [(c[i][a] ^ c[j][a]) >> d for a in range(len(roots))]
        _, _, nullspace, _ = relation_coset(outside, 0)
        old_labels = [xor_selected(inside, v) for v in nullspace]
        old_span = BinarySpan(tuple(old_labels)); choices = [(0, 0)]
        for sel, provenance in old_span.basis.values():
            parity = xor_selected(nullspace, provenance)
            choices += [(s ^ sel, v ^ parity) for s, v in tuple(choices)]
        productive = [(s, v) for s, v in choices if s.bit_count() >= 2]
        report['groups_processed'] += 1
        if not productive:
            continue
        report['groups_with_retirable_old_subsets'] += 1
        report['productive_geometries'] += len(productive)
        combined = [(a << k) | b for a, b in zip(outside, inside)]
        _, _, free_kernel, _ = relation_coset(combined, 0)
        free_kernel.sort(key=int.bit_count)
        for selected, virtual_mask in sorted(productive, key=lambda v: -v[0].bit_count()):
            retired = selected.bit_count()
            for a, b in pairs:
                if time.monotonic() >= deadline:
                    stopped = True; break
                x = virtual_mask ^ (1 << a)
                for _ in range(3):
                    before = x.bit_count()
                    for kernel in free_kernel:
                        if (x ^ kernel).bit_count() < x.bit_count():
                            x ^= kernel
                    if x.bit_count() == before:
                        break
                arity = x.bit_count(); cost = max(1, arity.bit_length()); gain = retired-cost
                score = (gain, -cost, -arity)
                if arity > maximum_parity_inputs or gain <= 0 or score <= best_score:
                    continue
                parity_truth = xor_selected(wires, x)
                output = (parity_truth & wires[a]) ^ (parity_truth & wires[b]) ^ (wires[a] & wires[b])
                remainder, coordinate = full_span.reduce(output)
                if remainder or coordinate >> d != selected:
                    raise ValueError('sequential macro failed independent FULL-care phase identity')
                indices = [t for t in range(len(roots)) if x >> t & 1]
                macro = construct(n, [roots[t] for t in indices], [roots[a], roots[b]])
                if macro['physical_output_cost'] != cost:
                    raise ValueError('macro parity cost does not match charged output ports')
                extended = replay(B, macro)
                if pack(extended[:, -1]) != output:
                    raise ValueError('independent sequential digit replay disagrees with the intended output')
                report['candidate_truth_replays'] += 1; best_score = score
                report.update(best_variable_gain=gain, best=dict(selected=[t for t in range(k) if selected >> t & 1],
                    retired=retired, physical_output_cost=cost, variable_gain=gain,
                    genuine_auxiliary_outputs=macro['genuine_auxiliary_outputs'],
                    parity_input_indices=indices, common_pair_indices=[a, b],
                    affine_phase_word=coordinate & ((1 << d)-1), macro=macro,
                    complete_care_output_truth_verified=True,
                    requires_honest_masked_sequential_modular_certificate=True))
            if stopped:
                break
        if stopped:
            break
    if not stopped:
        report.update(status='finite_parity_majority_macro_bank_completed',
                      complete_geometry_scan=True, cost_scan_completed=True)
    report['seconds'] = time.monotonic()-started
    return report
