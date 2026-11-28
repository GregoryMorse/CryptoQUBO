"""Explicit 16,384-row count-synthesis profile for certified dyadic leaves.

This is a bounded next-width search, not an all-width compiler. Legacy
8,192-row/40-input public entry points keep their guards. The new context
freshly replays a typed proof and complete raw decoder arithmetic. No native
Boolean cube or dense quadratic feature matrix is ever constructed.
"""
import hashlib
import numpy as np
from compiler.bounded_next_carry_profile import certified_chart
from compiler.current_care_technology import pack
from compiler.integer_count_range import _prepare_affine
from compiler.symbolic_count_range_oracle import SymbolicCountRangeOracle
from scripts.derive_dyadic_quadratic_gate_lift import BinarySpan
from sat_qubo.shared_inverse_leaf import inverse_leaf_fingerprint

PROFILE = 'cryptoqubo.certified-streamed-count-context.16384.v1'
PREFIX_PROFILE = 'cryptoqubo.streamed-sequential-prefix-context.16384.v1'
PAIR_PREFIX_PROFILE = 'cryptoqubo.streamed-two-prefix-context.16384.v1'
COUNTER_PREFIX_PROFILE = 'cryptoqubo.streamed-two-output-count-prefix-context.16384.v1'
WORD_PREFIX_PROFILE = 'cryptoqubo.streamed-three-output-count-prefix-context.16384.v1'


def prepare_leaf(leaf):
    context = certified_chart(leaf)
    B = context['B']
    A = np.column_stack((np.ones(len(B), dtype=np.int64), B))
    problem = _prepare_affine(A)
    problem.update(profile=PROFILE, source_fingerprint=inverse_leaf_fingerprint(leaf),
                   source_modulus=leaf['modulus'])
    physical = [(1 << len(B))-1, *map(pack, B.T)]
    affine = BinarySpan(tuple(physical))
    if len(affine.basis) != B.shape[1]+1:
        raise ValueError('independent complete-care physical affine frame required')
    return dict(context, A=A, problem=problem, affine=affine,
                carry=pack(context['labels']), physical=physical,
                source_fingerprint=inverse_leaf_fingerprint(leaf), profile=PROFILE)


def _validate_problem(problem):
    return _validate_interpolation(problem,PROFILE)


def _validate_interpolation(problem,profile):
    A, C, N = (problem[k] for k in ('A', 'C', 'numerator'))
    d = A.shape[1]
    rows = problem['minor_rows']
    if (profile not in (PROFILE,PREFIX_PROFILE,PAIR_PREFIX_PROFILE,COUNTER_PREFIX_PROFILE,WORD_PREFIX_PROFILE) or problem.get('profile') != profile or not 1 <= len(A) <= 16384
            or not 2 <= d <= 49 or A.dtype != np.int64
            or np.any(A[:, 0] != 1) or np.any((A[:, 1:] != 0) & (A[:, 1:] != 1))
            or C.shape != A.shape or N.shape != (d, d) or len(rows) != d
            or len(set(rows)) != d or any(type(i) is not int or not 0 <= i < len(A) for i in rows)
            or type(problem['denominator']) is not int or not 1 <= problem['denominator'] < 2**30
            or sum(map(abs, map(int, N.flat))) >= 2**48):
        raise ValueError('explicit bounded streamed exact-minor context required')
    D = problem['denominator']
    if not np.array_equal(N@A[rows], D*np.eye(d, dtype=np.int64)) or not np.array_equal(A@N, C):
        raise ValueError('streamed exact minor or original-care binding changed')


class StreamedCountRangeOracle(SymbolicCountRangeOracle):
    """Same symbolic formula and hard 160k-variable cap, larger certified care."""
    def __init__(self, problem):
        _validate_problem(problem)
        self._initialize(problem, maximum_rows=16384, maximum_dyadic_denominator=16)


def solve(context, forms, *, retained=5, new_outputs=1, seconds=20, range_seconds=3,
          native_package=None, range_oracle=None, mask_mode='unrestricted'):
    from compiler.one_new_count_geometry import _geometry, _solve_prepared
    problem = context['problem']
    _validate_problem(problem)
    B = problem['A'][:, 1:]
    if not np.array_equal(B, context['B']) or pack(context['labels']) != context['carry']:
        raise ValueError('streamed synthesis labels/chart changed')
    g = _geometry(B, context['carry'], forms, retained, new_outputs=new_outputs,
        native_equations=True, at_most=True, mask_mode=mask_mode,
        maximum_rows=16384, maximum_inputs=48)
    return _solve_prepared(problem, g, seconds=seconds, range_seconds=range_seconds,
        backend='native_xor', native_package=native_package, flatten_native_equations=True,
        range_oracle=range_oracle)


def summarize(context, forms):
    """Exact bank quotient and actual complement derivative, without solvers."""
    A, B = context['A'], context['B']
    n = B.shape[1]
    fs = sorted(set(min(tuple(f), (3-f[0], *[-v for v in f[1:]])) for f in forms))
    if not fs or len(fs) > 128 or any(len(f) != n+1 or any(type(x) is not int for x in f)
        or sum(map(abs, f)) >= 2**20 for f in fs):
        raise ValueError('bounded integer count bank required')
    values = A@np.asarray(fs, dtype=np.int64).T
    if np.any((values < 0) | (values > 3)):
        raise ValueError('inherited forms fail original full-care range')
    signatures = [context['affine'].reduce(pack(v//2))[0] for v in values.T]
    nonzero = sorted(set(signatures)-{0})
    span = BinarySpan(tuple(nonzero))
    target = context['affine'].reduce(context['carry'])[0]
    words = list(map(int, np.asarray(context['zeros'], dtype=np.uint64)))
    index = {w: i for i, w in enumerate(words)}
    full = (1 << n)-1
    closed = all(w ^ full in index for w in words)
    delta = None
    if closed:
        labels = context['labels']
        delta = labels ^ labels[[index[w ^ full] for w in words]]
    derivative = None
    if delta is not None:
        residual, phase = context['affine'].reduce(pack(delta))
        if not residual:
            derivative = [phase >> i & 1 for i in range(n+1)]
    return dict(profile=PROFILE, source_fingerprint=context['source_fingerprint'],
        source_modulus=context['problem']['source_modulus'], next_modulus=2*context['problem']['source_modulus'],
        physical_variables=n, complete_care_rows=len(B), affine_rank=len(context['affine'].basis),
        count_bank_forms=len(fs), count_bank_nonzero_cosets=len(nonzero), count_bank_syndrome_rank=len(span.basis),
        next_carry_IN_inherited_count_span=not span.reduce(target)[0],
        exact_minor_denominator=context['problem']['denominator'],
        maximum_abs_inverse_numerator=int(np.abs(context['problem']['numerator']).max()),
        maximum_abs_interpolation=int(np.abs(context['problem']['C']).max()),
        integer_matrix_bytes=sum(context['problem'][k].nbytes for k in ('A', 'C', 'numerator')),
        chart_complement_closed=closed, target_complement_delta_values=sorted(set(map(int, delta))) if delta is not None else None,
        target_complement_derivative_affine_form=derivative,
        complete_zero_words_sha256=hashlib.sha256(np.asarray(words, dtype='<u8').tobytes()).hexdigest(),
        full_care_integer_bank_replayed=True, dense_native_cube_allocated=False,
        legacy_default_guards_UNCHANGED=True, next_width_QUBO_NOT_constructed=True)
