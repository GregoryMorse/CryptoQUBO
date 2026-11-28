"""Bounded exact native-core audit plus a complete free high-unit orbit.

For M=2**r>=64, H=M/8, three energy-free axes with decoder weights
(-H,H),(-2H,2H),(-4H,4H), up to signs, generate the whole high orbit.
For ANY integers X,Y,
    XY=1 modM iff (X-H*t)*(Y+H*t)=1 modM.
Forward: inverse odd units have X-Y=0 mod8 and H**2=0 modM.
Reverse: a shifted inverse also forces X-Y=0 mod8, giving the same identity.
Thus energy and arithmetic validity are constant along the whole orbit.

Enumerate the core exactly with the existing bounded Gray half-cube oracle,
then independently check every expanded zero and its unit coverage. This is
not a relaxation of the24-variable default native-cube auditor.
"""
import math
import time
from itertools import product
from sat_qubo.modular_cache import _zero_auxiliary_terms
from sat_qubo.shared_inverse_leaf import restrict_coefficients
from scripts.gray_half_cube_oracle import GrayHalfCubeOracle
from scripts.audit_partial_alias_candidate import scalar_energy


def verify(leaf, *, deadline=None):
    n = leaf['variables']; m = leaf['modulus']; free = leaf['free_high_orbit']['free_axes']
    if (leaf['free_high_orbit']['format'] != 'cryptoqubo.free-high-binary-orbit.v1'
            or not 3 <= n <= 30 or not 64 <= m <= 65536 or m & (m - 1)
            or leaf['target'] != 1 or len(free) != 3 or len(set(free)) != 3
            or any(type(i) is not int or i not in range(n) for i in free)):
        raise ValueError('bounded dyadic free-high-orbit certificate required')
    if any(type(v) is not int for v in leaf['coefficients']) or sum(map(abs, leaf['coefficients'])) >= 2**50:
        raise ValueError('small exact integer coefficients required for this audit')
    for side in ('left', 'right'):
        if len(leaf[side + '_weights']) != n or not 0 <= leaf[side + '_offset'] < m or any(type(v) is not int or not 0 <= v < m for v in leaf[side + '_weights']):
            raise ValueError('complete normalized affine decoder required')
    c, linear, pairs = _zero_auxiliary_terms(leaf['coefficients'], n)
    if any(linear[i] or any(v for (a, b), v in pairs.items() if i in (a, b)) for i in free):
        raise ValueError('claimed free inverse-orbit axis affects the energy')
    step = m // 8
    if any((leaf['left_weights'][i] + leaf['right_weights'][i]) % m for i in free):
        raise ValueError('opposite free decoder shifts required')
    shifts = {sum(bit * leaf['right_weights'][i] for bit, i in zip(bits, free)) % m for bits in product((0, 1), repeat=3)}
    if shifts != {j * step for j in range(8)}:
        raise ValueError('three high bits do not span the complete high-unit orbit')
    core = [i for i in range(n) if i not in free]
    if not 1 <= len(core) <= 27:
        raise ValueError('explicit finite27-bit core audit guard exceeded')
    mapping = {i: j for j, i in enumerate(core)}
    aliases = [(mapping[i], 0, 1) if i in mapping else (None, 0, 0) for i in range(n)]
    q = restrict_coefficients(leaf['coefficients'], aliases, len(core))
    case = dict(width=len(core), modulus=m,
        left_offset=leaf['left_offset'], right_offset=leaf['right_offset'],
        left_weights=[leaf['left_weights'][i] for i in core], right_weights=[leaf['right_weights'][i] for i in core])
    bad, audit = GrayHalfCubeOracle(case).scan(q, exact=True, deadline=deadline)
    if audit['status'] == 'verification_timeout':
        raise TimeoutError('bounded complete core audit unfinished, not infeasibility')
    if bad or audit['status'] != 'verified' or audit['assignments'] != 1 << len(core):
        raise ValueError('complete native core has a negative energy or false zero')
    covered = {}; zeros = []
    for word in audit['all_zero_words']:
        native = sum(((word >> j) & 1) << i for j, i in enumerate(core))
        for bits in product((0, 1), repeat=3):
            full = native | sum(bit << i for bit, i in zip(bits, free))
            x, y = ((leaf[s + '_offset'] + sum(v * ((full >> i) & 1) for i, v in enumerate(leaf[s + '_weights']))) % m for s in ('left', 'right'))
            if scalar_energy(leaf['coefficients'], n, full) != 0 or x * y % m != 1:
                raise ValueError('independent scalar expanded inverse-orbit witness failed')
            covered[x, y] = full; zeros.append(full)
    expected = {(x, pow(x, -1, m)) for x in range(1, m) if math.gcd(x, m) == 1}
    if set(covered) != expected:
        raise ValueError('expanded high-unit orbits miss inverse pairs')
    if leaf['auxiliary_bits'] != sum(not a and not b for a, b in zip(leaf['left_weights'], leaf['right_weights'])):
        raise ValueError('hidden auxiliary count mismatch')
    return dict(status='exact_native_core_and_complete_high_orbit_verified',
        core_assignments_enumerated=1 << len(core), native_assignments_proved_nonnegative=1 << n,
        complete_native_cube_enumerated=False, core_variables=len(core),
        inverse_predicate_equivalent_on_every_high_orbit=True,
        all_zero_words=sorted(zeros), unit_pairs=len(covered),
        witnesses=sorted((a, b, w) for (a, b), w in covered.items()),
        invalid_semantic_gap=None if audit['minimum_invalid_energy'] is None else int(audit['minimum_invalid_energy']),
        independent_scalar_zero_witness_checks=len(zeros), core_audit=audit,
        integer_arithmetic=True)
