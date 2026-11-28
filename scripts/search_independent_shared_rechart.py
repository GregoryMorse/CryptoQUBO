"""Solver-free bilateral dyadic rechart using a modular closure kernel.

Let Y'=Y+D*B on an exact source inverse chart, M=2**r, C=M/D.
For C**2<=M, inversion gives X'=X-D*X**2*B exactly modulo M.
Hence the trace correction is -8*D*gamma*B, gamma=(X**2-1)/8.
If C**2==2*M, the second inverse-series term contributes 8*D*(C/16)*B
(because 2*B**2=2*B mod4, and its higher-width analogue).

With T=C/8, affine B and the affine trace correction K must satisfy
    A*K = -diag(gamma)*A*B mod T.
An odd minor eliminates K. The remaining modular kernel is enumerated by
exact GF2 lifting, then unit-coset bijectivity is checked. No QUBO coefficient
solve, radix enumeration or nonlinear matching master is required.

This constructs recoders for a GIVEN finite source Q, with its three free
axes retained. It does NOT reduce the physical state count or prove O(r).
"""
from __future__ import annotations
import argparse
from pathlib import Path
import sys
import time
import numpy as np
ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))
from scripts.polish_streaming_fixed_leaf import atomic_json
from scripts.search_free_orbit_fiber_rechart import contracted_domain, copied_quality, odd_minor_inverse
from sat_qubo.shared_inverse_leaf import compile_shared_inverse_leaf, metrics, verify_shared_leaf


def binary_system(matrix):
    """Exact row elimination retaining RHS transformations and nullspace."""
    width = matrix.shape[1]; basis = {}; zero = []
    for index, coefficients in enumerate(matrix):
        row = sum((int(v) % 2) << i for i, v in enumerate(coefficients)); transform = 1 << index
        while row:
            pivot = (row & -row).bit_length()-1
            if pivot in basis:
                row ^= basis[pivot][0]; transform ^= basis[pivot][1]
            else:
                basis[pivot] = (row, transform); break
        if not row:
            zero.append(transform)
    kernel = []
    for i in range(width):
        if i not in basis:
            word = 1 << i
            for pivot in sorted(basis, reverse=True):
                if (basis[pivot][0] & word).bit_count() % 2:
                    word ^= 1 << pivot
            kernel.append(word)
    return dict(basis=basis, zero=zero, kernel=kernel, width=width)


def binary_particular(system, right):
    rhs = sum((int(v) % 2) << i for i, v in enumerate(right))
    if any((row & rhs).bit_count() % 2 for row in system['zero']):
        return None
    word = 0
    for pivot in sorted(system['basis'], reverse=True):
        row, transform = system['basis'][pivot]
        if ((transform & rhs).bit_count()+(row & word).bit_count()) % 2:
            word ^= 1 << pivot
    return word


def kernel_words(system):
    """Gray-code enumeration, changing only one nullspace generator."""
    word = 0; previous = 0
    for i in range(1 << len(system['kernel'])):
        gray = i ^ (i >> 1); changed = gray ^ previous
        if changed:
            word ^= system['kernel'][(changed & -changed).bit_length()-1]
        previous = gray
        yield word


def modular_kernel_vectors(matrix, modulus, deadline):
    system = binary_system(matrix); width = system['width']
    def vectors(low, current):
        if time.monotonic() > deadline:
            raise TimeoutError('bounded modular-kernel enumeration deadline')
        if current == modulus:
            yield low; return
        product = matrix @ low
        if np.any(product % current):
            raise AssertionError('modular lift did not start in the kernel')
        particular = binary_particular(system, -product//current % 2)
        if particular is None:
            return
        for word in kernel_words(system):
            lift = word ^ particular
            bits = np.asarray([(lift >> i) & 1 for i in range(width)], dtype=np.int64)
            yield from vectors(low+current*bits, 2*current)
    yield from vectors(np.zeros(width, dtype=np.int64), 1)


def closure_geometry(source, C):
    m = source['modulus']
    if C not in (16, 32, 64) or C*C > 2*m or m % C or m//C < 8:
        raise ValueError('bounded first/second-order dyadic inverse rechart required')
    con = contracted_domain(source); prefix = con['prefix']; A = prefix['chart']; width = A.shape[1]
    selected = []; basis = {}
    for i, word in enumerate(prefix['words']):
        row = 1+2*int(word)
        while row:
            pivot = (row & -row).bit_length()-1
            if pivot in basis:
                row ^= basis[pivot]
            else:
                basis[pivot] = row; selected.append(i); break
        if len(selected) == width:
            break
    T = C//8; inverse = odd_minor_inverse(A[selected], T)
    gamma = (prefix['x']**2-1)//8 % T
    second_order = C*C == 2*m
    if second_order:
        gamma = (gamma-T//2) % T
    K = -(inverse @ (gamma[selected, None]*A[selected])) % T
    obstruction = (A @ K+gamma[:, None]*A) % T
    if T == 2:
        # A two-element unit coset is bijective iff B has the same parity
        # on both source representatives: the only possibilities are keep/swap.
        D = m//C; lookup = {int(y): i for i, y in enumerate(prefix['y'])}
        pair_rows = [(A[lookup[u]]-A[lookup[u+D]]) % 2 for u in range(1, D, 2)]
        obstruction = np.vstack((obstruction, pair_rows))
    system = binary_system(obstruction)
    return dict(contracted=con, A=A, C=C, T=T, D=m//C, K=K, obstruction=obstruction,
                kernel_dimension_mod2=len(system['kernel']), selected=selected, second_order=second_order)


def decode(source, geometry, beta):
    con = geometry['contracted']; C = geometry['C']; T = geometry['T']; D = geometry['D']
    m = source['modulus']; step = con['step']; kappa = geometry['K'] @ beta % T
    left = list(source['left_weights']); right = list(source['right_weights'])
    for index, b, k in zip(con['axes'], beta[1:], kappa[1:]):
        total = (int(source['left_weights'][index])+int(source['right_weights'][index])+8*D*int(k)) % m
        low = (int(source['right_weights'][index])+D*int(b)) % step
        if not total:
            right[index] = low if low else step
        elif not low:
            right[index] = 0
        elif low == total % step:
            right[index] = total
        else:
            right[index] = low
        left[index] = (total-right[index]) % m
    total_offset = (int(source['left_offset'])+int(source['right_offset'])+8*D*int(kappa[0])) % m
    right_offset = (int(source['right_offset'])+D*int(beta[0])) % step
    leaf = {key: source[key] for key in ('modulus', 'target', 'variables', 'coefficients')}
    leaf.update(left_offset=(total_offset-right_offset) % m, right_offset=right_offset,
                left_weights=tuple(map(int, left)), right_weights=tuple(map(int, right)),
                auxiliary_bits=sum(not a and not b for a, b in zip(left, right)),
                construction='independent_decoder_modular_closure_kernel',
                interface='two_overlapping_linear_residue_decoders', legacy_disjoint_radix_entry=False,
                coefficients_and_interaction_graph_unchanged=True, phase_base=C, phase_digit=D,
                low_right_phase=tuple(map(int, beta)), trace_phase=tuple(map(int, kappa)),
                canonical_free_axes=con['free'], uniform_linear_recurrence_proved=False, global_minimality_proved=False)
    if leaf['auxiliary_bits']:
        raise AssertionError('closure rechart created hidden auxiliary')
    return leaf


def search(source, output, *, C=16, seconds=45):
    if not 1 <= seconds <= 90:
        raise ValueError('short bounded kernel search required')
    started = time.monotonic(); geometry = closure_geometry(source, C); con = geometry['contracted']
    m = source['modulus']; width = geometry['A'].shape[1]
    baseline = copied_quality(source); best = decode(source, geometry, np.zeros(width, dtype=np.int64)); best_score = copied_quality(best)
    tested = 0; bijections = 0; complete = False; profiles = set(); labels = np.arange(1, con['step'], 2)
    try:
        for beta in modular_kernel_vectors(geometry['obstruction'], geometry['T'], started+seconds):
            tested += 1
            if tested > 2**20:
                raise TimeoutError('bounded one-million complete-kernel-vector ceiling')
            if np.any(geometry['obstruction'] @ beta % geometry['T']):
                raise AssertionError('exact kernel vector failed')
            y = (con['prefix']['y']+geometry['D']*(geometry['A'] @ beta)) % con['step']
            if not np.array_equal(np.sort(y), labels):
                continue
            bijections += 1
            leaf = decode(source, geometry, beta)
            # This is a small independent arithmetic replay on EVERY zero,
            # before comparing any candidate quality. Free-axis lifts follow.
            bits = con['prefix']['bits']; axes = con['axes']
            x0 = (leaf['left_offset']+bits @ np.asarray(leaf['left_weights'])[list(axes)]) % m
            y0 = (leaf['right_offset']+bits @ np.asarray(leaf['right_weights'])[list(axes)]) % m
            if np.any(x0*y0 % m != 1):
                raise AssertionError('bilateral inverse-series formula failed')
            quality = copied_quality(leaf); profiles.add(quality)
            if quality < best_score:
                best = leaf; best_score = quality
        complete = True
    except TimeoutError:
        pass
    best['verification'] = verify_shared_leaf(best, deadline=time.monotonic()+25); best['metrics'] = metrics(best)
    report = dict(format='cryptoqubo.modular-closure-independent-rechart.v1', modulus=m, phase_base=C,
                  phase_digit=geometry['D'], kernel_modulus=geometry['T'], kernel_dimension_mod2=geometry['kernel_dimension_mod2'],
                  second_order_inverse_term_included=geometry['second_order'], tested_kernel_vectors=tested,
                  bijective_charts=bijections, exact_enumeration_complete=complete,
                  baseline_disjoint_COPY_quality=baseline, best_disjoint_COPY_quality=best_score,
                  improved_disjoint_COPY_quality=best_score < baseline, disjoint_COPY_quality_profiles=sorted(profiles),
                  best_certificate=best, integer_arithmetic=True, numerical_solver_invoked=False,
                  coefficient_solver_invoked=False, public_catalog_mutated=False, uniform_linear_recurrence_proved=False,
                  scope='Fixed source Q, canonical free axes, independent decoder shifts by the retained digit; not a global leaf lower bound',
                  seconds=time.monotonic()-started)
    atomic_json(output, report)
    print({k: report[k] for k in ('modulus', 'phase_base', 'kernel_dimension_mod2', 'tested_kernel_vectors',
                                 'best_disjoint_COPY_quality', 'improved_disjoint_COPY_quality', 'seconds')}, flush=True)
    return report


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--modulus', type=int, required=True); parser.add_argument('--base', type=int, choices=(16,32,64), default=16)
    parser.add_argument('--seconds', type=float, default=45); parser.add_argument('--output', type=Path, required=True)
    args = parser.parse_args(); search(compile_shared_inverse_leaf(args.modulus), args.output, C=args.base, seconds=args.seconds)
