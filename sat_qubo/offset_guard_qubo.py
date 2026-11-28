"""A reusable two-pin guard for an already verified nonnegative integer QUBO.

If u,v are integer linear forms bounded above by1 on the Boolean cube, and
u+v<=1 on every zero of Q, then

    G = Q + 2 - 2AB + (A-1)u + (B-1)v

is nonnegative, equals Q on A=B=1, and has gap>=1 on all other pin faces.
This can move selected linear coefficient3 terms into couplers of size1.
It does NOT bound arbitrary coefficients or supply a uniform inverse family.
The two Boolean ports must be counted unless they already exist in a caller.
"""
from itertools import combinations
from math import isqrt
from .modular_cache import _zero_auxiliary_terms, _zero_auxiliary_vector


def compile_two_pin_guard(core_coefficients, first_form, second_form, core_audit):
    """Compile the identity using ALL zeros from a complete exact core audit.

    The audit is a prerequisite supplied by the caller, not generated here.
    A public arithmetic certificate still needs independent whole-interface
    replay. This helper checks the additional linear-form/zero implications.
    """
    q = tuple(core_coefficients)
    n = (isqrt(8 * (len(q) - 1) + 1) - 1) // 2 if q else 0
    if (not 1 <= n <= 25 or len(q) != n * (n + 1) // 2 + 1 or
        any(int(x) != x for x in q) or sum(map(abs, map(int, q))) >= 2**60):
        raise ValueError('finite exact integer quadratic vector required')
    q = tuple(map(int, q)); u = tuple(first_form); v = tuple(second_form)
    if (len(u) != n or len(v) != n or any(int(x) != x for x in (*u, *v)) or
        sum(max(int(x), 0) for x in u) > 1 or sum(max(int(x), 0) for x in v) > 1):
        raise ValueError('integer linear forms bounded above by1 required')
    u, v = tuple(map(int, u)), tuple(map(int, v))
    if (core_audit.get('status') != 'verified' or not core_audit.get('integer_arithmetic') or
        core_audit.get('assignments') != 1 << n or core_audit.get('minimum_energy', -1) < 0 or
        'all_zero_words' not in core_audit):
        raise ValueError('complete nonnegative exact core audit is a prerequisite')
    zeros = tuple(core_audit['all_zero_words'])
    if (len(zeros) > 65536 or len(set(zeros)) != len(zeros) or
        any(int(w) != w or not 0 <= w < 1 << n for w in zeros)):
        raise ValueError('complete finite exact zero-word list required')
    constant, linear, pairs = _zero_auxiliary_terms(q, n)
    for word in zeros:
        bits=tuple((int(word)>>i)&1 for i in range(n))
        energy=constant+sum(a*b for a,b in zip(linear,bits))
        energy+=sum(a*bits[i]*bits[j] for (i,j),a in pairs.items())
        if energy!=0:
            raise ValueError('supplied zero audit does not match the core coefficients')
        total = sum((u[i] + v[i]) * ((int(word) >> i) & 1) for i in range(n))
        if total > 1:
            raise ValueError('two-pin guard implication fails at a zero of the core')
    pairs = dict(pairs)
    lifted_linear = [linear[i] - u[i] - v[i] for i in range(n)] + [0, 0]
    for i in range(n):
        if u[i]: pairs[i, n] = u[i]
        if v[i]: pairs[i, n + 1] = v[i]
    pairs[n, n + 1] = -2
    result = tuple(_zero_auxiliary_vector(constant + 2, lifted_linear, pairs))
    return dict(coefficients=result, variables=n+2, original_variables=n,
        guard_ports=(n,n+1), counted_additional_ports=2,
        first_form=u, second_form=v, max_abs_coefficient=max(map(abs,result)),
        source_zero_words_checked=len(zeros), source_audit_assignments=1<<n,
        wrong_pin_faces_minimum_gap=1, proof='integer_two_pin_guard_identity',
        uniform_inverse_family_proved=False, arbitrary_Q2_conversion_claimed=False)
