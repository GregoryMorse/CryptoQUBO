"""Exact cyclic-module deduplication for finite Boolean gate enrichments.

This classifies coordinate *discovery modules* on a fixed verified source
section. Neither equivalence of modules nor a useful dictionary proves a
quadratic separator exists. No source dimension is a free physical bit.
"""
from itertools import combinations
import hashlib
import json
import numpy as np
from sat_qubo.modular_qubo import compile_full_rank_power_two_quotient


def extension_signature(bits, h, modulus, *, quotient=None):
    bits = np.asarray(bits); h = np.asarray(h)
    if (type(modulus) is not int or not 4 <= modulus <= 4096 or modulus & (modulus-1)
            or bits.ndim != 2 or not 1 <= bits.shape[1] <= 15 or not 1 <= len(bits) <= 4096
            or h.shape != (len(bits),) or bits.dtype.kind not in 'biu' or h.dtype.kind not in 'biu'
            or np.any((bits != 0) & (bits != 1)) or np.any((h != 0) & (h != 1))):
        raise ValueError('bounded Boolean source and dyadic extension required')
    B = np.column_stack((np.ones(len(bits), dtype=np.int64), bits))
    quotient = quotient or compile_full_rank_power_two_quotient(B.tolist(), modulus)
    coefficients = np.asarray(quotient.coefficients(h.tolist()), dtype=np.int64)
    residual = (h - B @ coefficients) % modulus
    combined = int(np.bitwise_or.reduce(residual))
    if not combined:
        return dict(already_in_old_module=True, extension_order=1,
                    old_affine_coefficients=coefficients.tolist(), module_key=None)
    divisor = combined & -combined
    pivot = next(i for i, value in enumerate(residual) if int(value) & -int(value) == divisor)
    factor = pow(int(residual[pivot]) // divisor, -1, modulus // divisor)
    normalized = (residual * factor) % modulus
    if normalized[pivot] != divisor:
        raise AssertionError('cyclic module normalization lost its unit pivot')
    encoded = json.dumps([modulus, normalized.tolist()], separators=(',', ':')).encode()
    return dict(already_in_old_module=False, extension_order=modulus // divisor,
                extension_divisor=divisor, normalization_pivot_row=pivot,
                normalization_unit=factor, normalized_remainder=normalized.tolist(),
                old_affine_coefficients=coefficients.tolist(),
                module_key=hashlib.sha256(encoded).hexdigest())


def census(bits, modulus):
    bits = np.asarray(bits)
    B = np.column_stack((np.ones(len(bits), dtype=np.int64), bits))
    quotient = compile_full_rank_power_two_quotient(B.tolist(), modulus)
    records = []; modules = []; positions = {}
    for kind, width in (('majority3', 3), ('AND2', 2)):
        for axes in combinations(range(bits.shape[1]), width):
            h = ((bits[:, axes].sum(axis=1) >= 2).astype(np.int64) if width == 3
                 else np.prod(bits[:, axes], axis=1))
            h = h ^ h[0]
            signature = extension_signature(bits, h, modulus, quotient=quotient)
            record = dict(spec=dict(kind=kind, axes=list(axes)), signature=signature)
            index = len(records); records.append(record)
            key = signature['module_key']
            if key is None:
                continue
            if key not in positions:
                positions[key] = len(modules)
                modules.append(dict(module_key=key, representative_spec=record['spec'],
                                    extension_order=signature['extension_order'], gate_record_indices=[]))
            modules[positions[key]]['gate_record_indices'].append(index)
    return dict(records=records, distinct_modules=modules,
                statistics=dict(gate_functions=len(records),
                    already_in_old_module=sum(r['signature']['already_in_old_module'] for r in records),
                    primitive_gate_extensions=sum(r['signature']['extension_order'] == modulus for r in records),
                    proper_nontrivial_torsion_extensions=sum(1 < r['signature']['extension_order'] < modulus for r in records),
                    distinct_nontrivial_modules=len(modules)),
                module_equivalence_is_only_on_this_fixed_source_section=True,
                module_counts_do_NOT_prove_a_QUBO_or_uniform_recurrence=True)


def low_port_majority_specs(parent):
    """Transfer hypothesis using weights, not arbitrary coordinate indices.

    Couple the first two 2-adic digit positions of one port to an order-two
    state used only by the opposite port. This is an arithmetic proposal,
    NOT an assertion that the enriched module or its separator is feasible.
    Odd port-unit scaling and coordinate NOTs preserve the defining ideals.
    """
    m = parent['modulus']; n = parent['variables']
    if type(m) is not int or not 8 <= m <= 4096 or m & (m-1):
        raise ValueError('dyadic modulus through4096 required')
    left = list(parent['left_weights']); right = list(parent['right_weights'])
    if len(left) != n or len(right) != n or any(type(w) is not int for w in left+right):
        raise ValueError('two literal integer port vectors required')
    specs = set()
    for port, opposite in ((left, right), (right, left)):
        first = [i for i, w in enumerate(port) if w % 4 == 2]
        second = [i for i, w in enumerate(port) if w % 8 == 4]
        states = [i for i, (a, b) in enumerate(zip(port, opposite)) if a % m == 0 and b % m == m//2]
        for i in first:
            for j in second:
                for k in states:
                    specs.add(tuple(sorted((i, j, k))))
    return [dict(kind='majority3', axes=list(axes)) for axes in sorted(specs)]
