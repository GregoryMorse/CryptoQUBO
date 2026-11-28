"""Bounded exact-positive enumeration of integer count labels at fixed parity.

No-goods exclude individual minor assignments ONLY inside this separate
enumeration model. Exhaustion is not a general range/geometry negative.
Every returned form is integer-replayed and coefficient-reflection unique.
"""
import time
import numpy as np
from compiler.direct_binary_minor_mip import BinaryMinorMIP
from compiler.binary_minor_count_range import binary_problem
from compiler.integer_count_range import verify


def canonical(form):
    return min(tuple(form), (3-form[0], *[-v for v in form[1:]]))


def enumerate_variants(problem, parity, seed, environment, *, seconds=15, maximum_new=7, known=()):
    import gurobipy as gp
    if not .2 <= seconds <= 30 or not 1 <= maximum_new <= 16 or not verify(problem, parity, seed):
        raise ValueError('bounded parity pool with an original full-care valid seed required')
    seed = list(seed)
    if seed[0] & 1:
        seed = [3-seed[0], *[-v for v in seed[1:]]]
    data = binary_problem(problem, parity)
    values = problem['A'][problem['minor_rows']]@np.asarray(seed, dtype=np.int64)
    bits = (values-data['minor_low'])//2
    if np.any((bits != 0) & (bits != 1)):
        raise ValueError('normalized seed failed exact minor high-bit reconstruction')
    seen = {canonical(f) for f in known}
    report = dict(status='bounded_parity_variant_pool_NOT_complete', forms=[], samples=[],
        arbitrary_coefficient_cap_used=False, exclusions_scope='THISseparatefixedparityenumerationmodelONLY')
    started = time.monotonic()
    with BinaryMinorMIP(problem, environment) as oracle:
        variables = oracle.z.tolist()
        oracle.z.Start = bits
        for _ in range(64):
            remaining = seconds-(time.monotonic()-started)
            if remaining < .1:
                break
            r = oracle.solve(parity, seconds=min(1.5, remaining))
            report['samples'].append(r)
            if r['form'] is None:
                if r['status'] == 'native_MIP_parity_range_UNSAT_NEEDS_independent_proof':
                    report['status'] = 'native_remaining_variants_exhausted_WITH_nogoods_NEEDS_proof'
                break
            f = canonical(r['form'])
            if f not in seen:
                seen.add(f)
                report['forms'].append(list(f))
            word = r['minor_high_bits']
            oracle.model.addConstr(gp.quicksum(1-x if b else x for x, b in zip(variables, word)) >= 1)
            if len(report['forms']) >= maximum_new:
                report['status'] = 'requested_positive_variant_pool_found_NOT_complete'
                break
    report['seconds'] = time.monotonic()-started
    return report
