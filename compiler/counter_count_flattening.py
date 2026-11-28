"""Flatten a count modulo its coefficient parities, not just its high bit.

On Boolean inputs, two integer-affine forms with identical variable-coefficient
parities have the same quadratic part in their second bit, modulo an affine
Boolean phase. Finding ANY such form in0..3 therefore permits one count output.
The caller must still replay the intended polar plane on its COMPLETE care.
No failed heuristic or budget here is an infeasibility claim.
"""
import time
import numpy as np
from compiler.integer_count_range import verify


def flatten(problem, source_form, *, boolean_forms=(), seconds=.35):
    started = time.monotonic()
    A = problem['A']; f = tuple(source_form)
    if (not .2 <= seconds <= 2 or A.ndim != 2 or len(A) > 8192
            or not 2 <= A.shape[1] <= 41 or len(f) != A.shape[1]
            or any(type(v) is not int for v in f) or sum(map(abs, f)) >= 2**20):
        raise ValueError('bounded literal count and complete-care affine minor required')
    parity = tuple(v & 1 for v in f[1:])
    roots = tuple(tuple(g) for g in boolean_forms)
    if len(roots) > 320:
        raise ValueError('bounded free Boolean readout pool required')
    report = dict(status='counter_count_flattening_unresolved_NOT_infeasibility',
                  form=None, parity=list(parity), coefficient_cap_used=False,
                  minor_denominator=problem['denominator'], literal_templates_tested=0)
    source = A @ np.asarray(f, dtype=np.int64)

    def accept(candidate, values, mechanism):
        # The constant parity is irrelevant; translate the minimum to zero.
        minimum = int(values.min())
        if int(values.max())-minimum > 3:
            return False
        candidate = (int(candidate[0])-minimum, *map(int, candidate[1:]))
        if not verify(problem, parity, candidate):
            raise ValueError('count flattening failed full-care integer range/parity replay')
        report.update(status='exact_full_care_flattened_counter_count', form=list(candidate),
                      mechanism=mechanism, full_care_range_and_coefficient_parity_verified=True)
        return True

    if accept(f, source, 'constant_translation'):
        report['seconds'] = time.monotonic()-started
        return report
    for g in roots:
        if (len(g) != len(f) or any(type(v) is not int for v in g)
                or sum(map(abs, g)) >= 2**20):
            raise ValueError('bounded literal Boolean flattening readout required')
        values = A @ np.asarray(g, dtype=np.int64)
        if np.any((values != 0) & (values != 1)):
            raise ValueError('flattening readout is not integer Boolean on complete care')
        for scale in (-2, 2, -4, 4):
            report['literal_templates_tested'] += 1
            candidate = tuple(a+scale*b for a, b in zip(f, g))
            if accept(candidate, source+scale*values, 'even_multiple_of_verified_Boolean_readout'):
                report['seconds'] = time.monotonic()-started
                return report
        if time.monotonic()-started >= seconds:
            break
    left = seconds-(time.monotonic()-started)
    if problem['denominator'] == 1 and left >= .2:
        from compiler.lazy_binary_minor_range import solve
        solved = solve(problem, parity, seconds=left)
        # Do not copy potentially enormous proof traces into a heuristic search.
        # A negative status is diagnostic here, not an exported exclusion proof.
        report['range_backend_status'] = solved['status']
        report['range_iterations'] = solved['iterations']
        report['range_encoded_rows'] = solved['encoded_rows']
        if solved['form'] is not None:
            candidate = tuple(solved['form'])
            if not verify(problem, parity, candidate):
                raise ValueError('lazy count flattening failed independent integer replay')
            report.update(status='exact_full_care_flattened_counter_count', form=list(candidate),
                          mechanism='lazy_exact_minor_range',
                          full_care_range_and_coefficient_parity_verified=True)
    elif problem['denominator'] != 1:
        report['nonunimodular_backend_not_run_NOT_infeasibility'] = True
    report['seconds'] = time.monotonic()-started
    return report
