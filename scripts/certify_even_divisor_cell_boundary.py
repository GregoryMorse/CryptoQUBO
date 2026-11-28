"""Certify a fixed chart's complete even-divisor adjacent-root alphabet.

For an integer affine S with S-D*y in {0,1}, even D gives two cases.
D=2 mod4: y's GF2 quadratic coset is clique(odd coefficients of S).
D=0 mod4: that clique must vanish. An integer-invertible care minor then
predicts y modulo affine functions from the parity mask alone. This script
certifies the entire zero-clique fiber by SAT/RUP and checks every higher
prediction against an actual, integer-verified old count cell.

Scope is THIS care and independent one-output adjacent-root cells only.
It is not an all-width, general-QUBO, or multi-output impossibility theorem.
"""
from itertools import combinations
from pathlib import Path
from threading import Timer
import argparse, hashlib, json, sys, time
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))
from scripts.derive_dyadic_quadratic_gate_lift import BinarySpan
from scripts.mine_conditioned_facet_carry_coordinates import bit_column
from scripts.probe_promoted_orbit_carry_cells import promoted_geometry
from scripts.probe_quaternary_affine_carry_cell import geometry_master
from scripts.certify_affine_root_enumeration import replay_rup, explicit_empty_step
from scripts.polish_streaming_fixed_leaf import atomic_json


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def quadratic_zero_cnf(A):
    """Build the complete clique-zero equations modulo affine care functions."""
    A = np.asarray(A, dtype=np.int64)
    if (A.ndim != 2 or len(A) > 4096 or A.shape[1] > 41
            or np.any((A != 0) & (A != 1)) or np.any(A[:, 0] != 1)):
        raise ValueError('bounded Boolean affine care matrix required')
    columns = [bit_column(A[:, j]) for j in range(A.shape[1])]
    affine = BinarySpan(columns)
    quad = [affine.reduce(columns[i+1] & columns[j+1])[0]
            for i, j in combinations(range(A.shape[1]-1), 2)]
    space = BinarySpan(quad)
    pivots = sorted(space.basis)
    compact = lambda value: sum((value >> p & 1) << j for j, p in enumerate(pivots))
    if len(BinarySpan(compact(v[0]) for v in space.basis.values()).basis) != len(pivots):
        raise ValueError('quadratic coordinate projection is not injective')
    cnf, variables = geometry_master([compact(v) for v in quad], [0], A.shape[1]-1,
                                     outputs=1, fix_all=True)
    return cnf, variables, affine, quad


def canonical_output(A, inverse, minor, mask, divisor):
    """Exact necessary residue interpolation, no optimization or tolerance."""
    if divisor not in (4, 8):
        raise ValueError('reviewed canonical boundary requires divisor4 or8')
    bits = np.asarray([mask >> j & 1 for j in range(A.shape[1]-1)], dtype=np.int64)
    remainder = A[:, 1:] @ bits % 2
    literal = inverse @ remainder[minor]
    difference = A @ literal - remainder
    if np.any(difference % divisor):
        return None
    return difference // divisor % 2


def run(source, problem, roots, scan, bank, output, *, seconds=45, submitted_proof=None):
    from pysat.solvers import Solver
    if not 5 <= seconds <= 90:
        raise ValueError('bounded zero-fiber certificate required')
    started = time.monotonic()
    data = json.loads(source.read_text())
    pool = json.loads(roots.read_text())
    candidates = json.loads(scan.read_text())
    with np.load(problem, allow_pickle=False) as f:
        A, N, minor, C = f['A'], f['inverse'], f['minor_rows'], f['C']
        metadata = json.loads(str(f['metadata']))
    if (metadata['source_sha256'] != sha(source)
            or pool['source_problem_sha256'] != sha(problem)
            or candidates['source_sha256'] != sha(source)
            or not np.array_equal(N @ A[minor], np.eye(A.shape[1], dtype=np.int64))
            or not np.array_equal(A @ N, C)):
        raise ValueError('exact source-bound unimodular problem required')
    expected = np.asarray([[1, *(w >> j & 1 for j in range(data['inputs']))]
                           for w in data['input_words']], dtype=np.int64)
    actual = promoted_geometry(data['parent_base'])
    if (not np.array_equal(A, expected) or tuple(actual['words']) != tuple(data['input_words'])
            or actual['carry'] != bit_column(data['carry_bits'])):
        raise ValueError('fresh full arithmetic parent care failed replay')
    cnf, variables, affine, quad = quadratic_zero_cnf(A)
    known = set()
    for coeff in pool['root_coefficients']:
        if len(coeff) != A.shape[1] or any(type(v) is not int for v in coeff):
            raise ValueError('literal aligned root coefficients required')
        truth = A @ np.asarray(coeff, dtype=np.int64)
        if truth[0] or np.any((truth != 0) & (truth != 1)):
            raise ValueError('real-root pool contains an invalid normalized root')
        mask = sum((v & 1) << j for j, v in enumerate(coeff[1:]))
        if mask in known:
            raise ValueError('distinct normalized roots have duplicate parity masks')
        known.add(mask)
        # Its exact Boolean interpolation has no higher carry at any divisor.
        for divisor in (4, 8):
            value = canonical_output(A, N, minor, mask, divisor)
            if value is None or np.any(value):
                raise ValueError('Boolean-root mask lost its exact interpolation')
    extra = candidates['masks']
    if (len(extra) != len(set(extra)) or any(type(v) is not int for v in extra)
            or known.intersection(extra)):
        raise ValueError('fresh distinct non-root masks required')
    all_masks = sorted(known.union(extra))
    width = A.shape[1]-1
    pairs = list(combinations(range(width), 2))
    for mask in all_masks:
        if not 0 <= mask < 1 << width:
            raise ValueError('mask exceeds actual input width')
        value = 0
        for (i, j), column in zip(pairs, quad):
            if mask >> i & 1 and mask >> j & 1:
                value ^= column
        if value:
            raise ValueError('excluded mask is not in the exact zero-clique fiber')
        cnf.append([-(j+1) if mask >> j & 1 else j+1 for j in range(width)])
    with np.load(bank, allow_pickle=False) as f:
        packed, forms, indices, kinds = f['quotients'], f['root_forms'], f['root_indices'], f['kinds']
    lookup = {int.from_bytes(row.tobytes(), 'little'): j for j, row in enumerate(packed)}
    witnesses = []
    cosets = set()
    for mask in extra:
        predicted = canonical_output(A, N, minor, mask, 4)
        if predicted is None:
            raise ValueError('zero clique has no required modulo4 interpolation')
        if canonical_output(A, N, minor, mask, 8) is not None:
            raise ValueError('unexpected new modulo8 class; old boundary does not apply')
        coset = affine.reduce(bit_column(predicted))[0]
        if not coset:
            raise ValueError('expected non-affine higher prediction')
        cosets.add(coset)
        if coset not in lookup:
            raise ValueError('higher prediction is not in the old cell bank')
        at = lookup[coset]
        selected = [int(j) for j in indices[at] if j >= 0]
        if len(selected) != (2 if int(kinds[at]) == 0 else 3):
            raise ValueError('bank count-gate arity mismatch')
        selected_forms = forms[selected].astype(np.int64)
        truths = A @ selected_forms.T
        if np.any((truths != 0) & (truths != 1)):
            raise ValueError('old cell does not consist of real Boolean affine roots')
        count_form = selected_forms.sum(axis=0)
        count = A @ count_form
        difference = predicted ^ (count // 2)
        phase = N @ difference[minor] % 2
        if (np.any(count < 0) or np.any(count > 3)
                or not np.array_equal(A @ phase % 2, difference)):
            raise ValueError('claimed old one-output cell fails actual full-care identity')
        witnesses.append(dict(mask=mask, divisor4_output_matches_divisor2_cell=True,
                              actual_old_count_form=list(map(int, count_form)),
                              affine_phase=list(map(int, phase))))
    report = dict(format='cryptoqubo.fixed-care-even-divisor-boundary.v1',
                  status='zero_fiber_completeness_unresolved_NOT_boundary_theorem',
                  source_sha256=sha(source), problem_sha256=sha(problem),
                  roots_sha256=sha(roots), scan_sha256=sha(scan), bank_sha256=sha(bank),
                  inputs=width, care_rows=len(A), root_masks=len(known), additional_masks=len(extra),
                  total_exact_zero_masks=len(all_masks), distinct_higher_cosets=len(cosets),
                  all_masks_freshly_replayed=True, all_higher_cosets_have_verified_old_one_cell_witness=True,
                  nonroot_modulo8_compatible_masks=0, higher_cell_witnesses=witnesses,
                  CNF_variables=variables, CNF_clauses=len(cnf),
                  public_modular_catalog_mutated=False, uniform_linear_compiler_proved=False,
                  scope='Fixed parentA; independent integer-affine adjacent-root cells with even output coefficients. Not odd divisors, coupled outputs, other parents, or general QUBOs.')
    atomic_json(output, report)
    if submitted_proof is None:
        with Solver(name='g4', bootstrap_with=cnf, with_proof=True) as solver:
            timer = Timer(max(.01, seconds-(time.monotonic()-started)), solver.interrupt)
            timer.start()
            try:
                answer = solver.solve_limited(expect_interrupt=True)
            finally:
                timer.cancel()
            if answer is not False:
                if answer is True:
                    model = {abs(v): int(v > 0) for v in solver.get_model()}
                    report['counterexample_mask'] = sum(model[j+1] << j for j in range(width))
                report['seconds'] = time.monotonic()-started
                atomic_json(output, report)
                return report
            lines = explicit_empty_step(solver.get_proof())
        proof = output.with_suffix('.drup')
        proof.write_text('\n'.join(lines)+'\n')
    else:
        proof = submitted_proof
        lines = proof.read_text().splitlines()
    replay = replay_rup(cnf, lines, variables)
    report.update(status='complete_even_divisor_alphabet_reduction_independently_verified_ON_THIS_CARE',
                  independent_replay=replay, proof_sha256=sha(proof),
                  even_divisor_reduction={
                      'D_mod4_equals2': 'output affine coset is a quadratic clique',
                      'D_mod8_equals4': 'output affine coset has a verified existing divisor2 one-cell representative',
                      'D_mod8_equals0': 'output is affine on this care'},
                  seconds=time.monotonic()-started)
    atomic_json(output, report)
    print({k: report[k] for k in ('status', 'total_exact_zero_masks', 'distinct_higher_cosets', 'seconds')}, flush=True)
    return report


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    for name in ('source', 'problem', 'roots', 'scan', 'bank', 'output'):
        p.add_argument('--'+name, type=Path, required=True)
    p.add_argument('--seconds', type=float, default=45)
    p.add_argument('--submitted-proof', type=Path)
    a = p.parse_args()
    run(a.source, a.problem, a.roots, a.scan, a.bank, a.output,
        seconds=a.seconds, submitted_proof=a.submitted_proof)
