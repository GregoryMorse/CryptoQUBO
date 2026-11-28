"""Trace recent count roots to source-verified Boolean/polarity wires.

An exact coefficient decomposition is stronger than fitting truth columns.
A missing2/3/4-wire decomposition excludes only THIS exposed wire bank.
The four-wire difference identity does not by itself give a uniform leaf.
"""
from pathlib import Path
from itertools import combinations, combinations_with_replacement
import argparse
import json
import sys
import time
import numpy as np
ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))
from compiler.zero_chart_dyadic_lift import chart
from compiler.majority_polarity_ports import orbit_wires
from compiler.affine_count_circuit import literal, expression
from scripts.publish_signed_trit_circuit_gain import sha
from scripts.polish_streaming_fixed_leaf import atomic_json
from sat_qubo.shared_inverse_leaf import SHARED_CATALOG, inverse_leaf_fingerprint, verify_shared_leaf_certificate


def dense(form, width):
    result = [form['constant']]+[0]*width
    for i, value in form['terms']:
        result[i+1] += value
    return tuple(result)


def decompose(target, vectors, pairs):
    # Exhaust by arity across BOTH output polarities before increasing it.
    for arity in range(1, 5):
        for reflected in (False, True):
            wanted = tuple((3-v if i == 0 else -v) if reflected else v for i, v in enumerate(target))
            if arity == 1:
                for i, v in enumerate(vectors):
                    if v == wanted:
                        return dict(wires=[i], reflected=reflected)
            elif arity == 2 and wanted in pairs:
                return dict(wires=list(pairs[wanted]), reflected=reflected)
            elif arity == 3:
                for i, v in enumerate(vectors):
                    rest = tuple(a-b for a, b in zip(wanted, v))
                    if rest in pairs:
                        return dict(wires=[i, *pairs[rest]], reflected=reflected)
            elif arity == 4:
                for value, selected in pairs.items():
                    rest = tuple(a-b for a, b in zip(wanted, value))
                    if rest in pairs:
                        return dict(wires=[*selected, *pairs[rest]], reflected=reflected,
                                    source_promise='sum<=3 on complete care;not a full four-independent-bit counter')
    return None


def run(output):
    if output.exists() or sha(SHARED_CATALOG) != 'b1b8d173478a97531d3d8b8d79e5290e54cd6874f43a3c4c4469fae9140151a4':
        raise ValueError('fresh reviewed current-catalog trace required')
    started = time.monotonic()
    payload = json.loads(SHARED_CATALOG.read_bytes())
    report = dict(status='source_bound_count_wire_trace_running', source_catalog_sha256=sha(SHARED_CATALOG),
        cases=[], catalog_mutated=False, uniform_linear_compiler_proved=False)
    for modulus in (16384, 32768):
        child = next(p for p in payload['entries'] if p['modulus'] == modulus)
        proof = child['affine_port_lift']
        parent, forms = proof['parent'], proof['forms']
        parent['verification'] = verify_shared_leaf_certificate(parent)
        words, _, _ = chart(parent)
        n = parent['variables']
        B = ((np.asarray(words, dtype=np.uint64)[:, None] >> np.arange(n, dtype=np.uint64)) & 1).astype(np.int64)
        A = np.column_stack((np.ones(len(B), dtype=np.int64), B))
        available, added, audit = orbit_wires(parent, words)
        ports = []
        seen = set()
        for p in (*available, *added):
            for flip in (0, 1):
                form = literal(p['form'], flip)
                vector = dense(form, n)
                if vector not in seen:
                    ports.append(dict(name=p['name'], complemented=bool(flip), form=form))
                    seen.add(vector)
        for value in (0, 1):
            form = expression(value)
            vector = dense(form, n)
            if vector not in seen:
                ports.append(dict(name='constant'+str(value), complemented=False, form=form))
                seen.add(vector)
        vectors = [dense(p['form'], n) for p in ports]
        pairs = {}
        for i, j in combinations_with_replacement(range(len(vectors)), 2):
            key = tuple(a+b for a, b in zip(vectors[i], vectors[j]))
            pairs.setdefault(key, (i, j))
        row = dict(modulus=modulus, parent_fingerprint=inverse_leaf_fingerprint(parent),
            parent_variables=n, complete_care_rows=len(B), wire_audit=audit,
            count_decompositions=[])
        for index, form in enumerate(forms):
            values = A@np.asarray(form, dtype=np.int64)
            if np.any((values < 0) | (values > 3)):
                raise ValueError('source count is outside0..3 on the complete parent chart')
            result = decompose(form, vectors, pairs)
            if result is not None:
                selected = [ports[i] for i in result.pop('wires')]
                wanted = [sum(dense(p['form'], n)[j] for p in selected) for j in range(n+1)]
                expected = [(3-v if j == 0 else -v) if result['reflected'] else v for j, v in enumerate(form)]
                if wanted != expected:
                    raise ValueError('wire decomposition lost exact integer-affine coefficients')
                result.update(wire_count=len(selected), inputs=selected)
            row['count_decompositions'].append(dict(index=index, exact_form=form, decomposition=result))
        if modulus == 32768:
            masks = [sum((v & 1) << i for i, v in enumerate(form[1:])) for form in forms[:2]]
            difference = masks[0] ^ masks[1]
            unique = {}
            for p, v in zip(ports, vectors):
                mask = sum((a & 1) << i for i, a in enumerate(v[1:]))
                if mask:
                    unique.setdefault(mask, p)
            wires = sorted(unique)
            pair_xors = {}
            for i, j in combinations(range(len(wires)), 2):
                pair_xors.setdefault(wires[i] ^ wires[j], []).append((i, j))
            quartet = None
            for key, left in pair_xors.items():
                for first in left:
                    for second in pair_xors.get(key ^ difference, ()):
                        if len(set((*first, *second))) == 4:
                            quartet = [unique[wires[i]] for i in sorted((*first, *second))]
                            break
                    if quartet:
                        break
                if quartet:
                    break
            if quartet is None:
                raise ValueError('winning count masks lost their recorded four-wire difference')
            D = np.asarray([sum(dense(p['form'], n)[j] for p in quartet) for j in range(n+1)], dtype=np.int64)
            f, g = map(lambda v: np.asarray(v, dtype=np.int64), forms[:2])
            if (f[0]-g[0]-D[0]) % 2:
                quartet[0] = dict(quartet[0], form=literal(quartet[0]['form'], 1),
                                  complemented=not quartet[0]['complemented'])
                D = np.asarray([sum(dense(p['form'], n)[j] for p in quartet) for j in range(n+1)], dtype=np.int64)
            delta = f-g-D
            if np.any(delta % 2):
                raise ValueError('four-wire parity difference has no integer-affine even residual')
            H = delta//2
            values = [A@np.asarray(dense(p['form'], n), dtype=np.int64) for p in quartet]
            if any(np.any((v != 0) & (v != 1)) for v in values):
                raise ValueError('traced wire is not Boolean on complete source care')
            S, T, count = A@f, A@g, sum(values)
            expected = ((count//2) % 2) ^ ((T % 2)*(count % 2)) ^ ((A@H) % 2)
            if not np.array_equal((S//2) ^ (T//2), expected):
                raise ValueError('universal second-bit carry identity failed complete-care replay')
            code = sum(v << j for j, v in enumerate(values))
            bins = {}
            bins5 = {}
            for c, t, s, z in zip(code, T % 2, S//2, T//2):
                bins.setdefault(int(c), set()).add((int(s), int(z)))
                bins5.setdefault(int(c)+16*int(t), set()).add((int(s), int(z)))
            row['winning_two_count_trace'] = dict(parity_masks=masks, difference=difference,
                four_wires=quartet, exact_even_affine_residual=list(map(int, H)),
                integer_identity='S-T=sum(four Boolean wires)+2H',
                bit_identity='bit1(S) XOR bit1(T)=bit1(D) XOR(bit0(T) AND bit0(D)) XOR bit0(H)',
                complete_rows_replayed=len(B), observed_four_wire_codes=len(bins),
                ambiguous_four_wire_codes=sum(len(v) > 1 for v in bins.values()),
                ambiguous_four_wires_plus_T_low_codes=sum(len(v) > 1 for v in bins5.values()),
                warning='T_low=T-2*new_output_T uses a stored output. Universal carry identity is not a solver-free leaf or a free state retirement.')
        report['cases'].append(row)
        atomic_json(output, report)
    report.update(status='exact_source_bound_count_wire_trace_finished', seconds=time.monotonic()-started)
    atomic_json(output, report)
    print('COUNT_WIRE_TRACE', [(r['modulus'], [None if p['decomposition'] is None else p['decomposition']['wire_count']
        for p in r['count_decompositions']]) for r in report['cases']], flush=True)


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--output', type=Path, required=True)
    run(p.parse_args().output)
