"""Independent scalar Gray oracle and whole-polynomial source restrictions."""
from pathlib import Path
import argparse
import hashlib
import json
import math
import sys
import time
ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))
from sat_qubo.modular_cache import load_modular_cache
from sat_qubo.shared_inverse_leaf import metrics, binary_unit_decoder_ports
from scripts.polish_streaming_fixed_leaf import atomic_json


def terms(q, n):
    if len(q) != n * (n + 1) // 2 + 1 or any(type(v) is not int for v in q):
        raise ValueError('complete exact zero-auxiliary polynomial required')
    linear = q[:n]; pairs = []; at = n
    for i in range(n):
        for j in range(i + 1, n):
            if q[at]:
                pairs.append((i, j, q[at]))
            at += 1
    return linear, pairs, q[-1]


def scalar_energy(q, n, word):
    linear, pairs, c = terms(q, n)
    return c + sum(v * (word >> i & 1) for i, v in enumerate(linear)) + sum(
        v * (word >> i & 1) * (word >> j & 1) for i, j, v in pairs)


def gray_audit(leaf,*,maximum_variables=21):
    n, p = leaf['variables'], leaf['modulus']
    # The default remains21. Larger finite audits require an explicit opt-in;
    # callers handling24 must separately enforce their process resource budget.
    if maximum_variables not in(21,22,23,24)or n > maximum_variables or leaf['target'] != 1:
        raise ValueError('reviewed complete scalar audit guard')
    linear, pairs, E = terms(leaf['coefficients'], n)
    adjacency = [[] for _ in range(n)]
    for i, j, v in pairs:
        adjacency[i].append((j, v)); adjacency[j].append((i, v))
    fields = list(linear); word = 0
    a, b = leaf['left_offset'], leaf['right_offset']
    covered = set(); zeros = []; minimum = None; invalid_minimum = None
    for step in range(1 << n):
        if step:
            i = (step & -step).bit_length() - 1
            delta = 1 if not word >> i & 1 else -1
            E += delta * fields[i]
            for j, v in adjacency[i]:
                fields[j] += delta * v
            word ^= 1 << i
            a = (a + delta * leaf['left_weights'][i]) % p
            b = (b + delta * leaf['right_weights'][i]) % p
        valid = a * b % p == 1
        if E < int(not valid):
            raise ValueError('complete scalar positivity or arithmetic gap failure')
        minimum = E if minimum is None else min(minimum, E)
        if not valid:
            invalid_minimum = E if invalid_minimum is None else min(invalid_minimum, E)
        if E == 0:
            covered.add((a, b)); zeros.append(word)
    expected = {(a, pow(a, -1, p)) for a in range(1, p) if math.gcd(a, p) == 1}
    if covered != expected:
        raise ValueError('complete scalar semantic coverage failure')
    return dict(status='independent_integer_Gray_cube_verified', assignments=1 << n,
        unit_pairs=len(covered), minimum_energy=minimum, minimum_invalid_energy=invalid_minimum,
        all_zero_words=sorted(zeros), integer_arithmetic=True)


def audit(leaf, entry):
    n = leaf['variables']; aliases = leaf['aliases']; oldn = len(entry[2]) + len(entry[3])
    if len(aliases) != oldn or leaf['auxiliary_bits']:
        raise ValueError('source-bound zero-auxiliary alias map required')
    points = [0] + [1 << i for i in range(n)] + [(1 << i) | (1 << j) for i in range(n) for j in range(i + 1, n)]
    for word in points:
        oldword = 0
        for j, (i, base, sign) in enumerate(aliases):
            if i is None:
                if base not in (0, 1) or sign != 0:
                    raise ValueError('invalid fixed alias')
                value = base
            else:
                if not 0 <= i < n or (base, sign) not in ((0, 1), (1, -1)):
                    raise ValueError('invalid affine literal alias')
                value = base + sign * (word >> i & 1)
            oldword |= value << j
        if scalar_energy(leaf['coefficients'], n, word) != scalar_energy(entry[6], oldn, oldword):
            raise ValueError('complete quadratic source restriction identity failed')
        for side, weights in [('left', (*entry[2], *([0] * len(entry[3])))),
                              ('right', (*([0] * len(entry[2])), *entry[3]))]:
            oldvalue = sum(w * (oldword >> j & 1) for j, w in enumerate(weights)) % leaf['modulus']
            newvalue = (leaf[side + '_offset'] + sum(w * (word >> j & 1) for j, w in enumerate(leaf[side + '_weights']))) % leaf['modulus']
            if oldvalue != newvalue:
                raise ValueError('source decoder identity failed')
    result = gray_audit(leaf)
    binary = None
    if leaf['modulus'] & (leaf['modulus'] - 1) == 0:
        try:
            binary = len(binary_unit_decoder_ports(leaf))
        except ValueError:
            binary = None
    return dict(Gray_audit=result, source_polynomial_identity_points=len(points),
                affine_decoder_identities=True, metrics=metrics(leaf),
                right_binary_unit_decoder_width=binary)


def run(source, candidates, output):
    if output.exists():
        raise ValueError('fresh immutable candidate audit required')
    report = json.loads(candidates.read_bytes())
    if report['source_catalog_sha256'] != hashlib.sha256(source.read_bytes()).hexdigest():
        raise ValueError('strict source changed')
    cache = load_modular_cache(source); p = report['modulus']; records = {}
    for key in ('candidate', 'variable_first_candidate'):
        if key in report:
            records[key] = audit(report[key], cache[p, 1, False])
    if not records:
        raise ValueError('no candidate to independently verify')
    atomic_json(output, dict(status='all_candidate_polynomials_decoders_and_complete_cubes_independently_verified',
        modulus=p, source_catalog_sha256=report['source_catalog_sha256'],
        candidate_report_sha256=hashlib.sha256(candidates.read_bytes()).hexdigest(), records=records))
    print(p, [(key, value['metrics']) for key, value in records.items()], flush=True)


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    for name in ('source', 'candidates', 'output'):
        p.add_argument('--' + name, type=Path, required=True)
    a = p.parse_args(); run(a.source, a.candidates, a.output)
