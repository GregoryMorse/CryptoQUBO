"""Exact necessary QUBO obstruction on paired inherited zero-chart words.

For Q(z,s)=A(z)+s B(z), B is affine. Its difference across an old input
bit is one constant coupling, so the required state cannot have opposite
flip directions across paired contexts. GF(2) witnesses below prove that
every affine high-lift phase has such opposite directions. Scope: one new
pure correction state retaining the COMPLETE specified old zero chart.
This is not a Sidon proxy, global radix lower bound, or ANY-fiber negative.
"""
from __future__ import annotations

import argparse
import json
from pathlib import Path
import sys
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))
from scripts.probe_dyadic_one_state_chart_lift import chart_case
from scripts.polish_streaming_fixed_leaf import atomic_json


def inconsistent_rows(matrix, target):
    """Return original rows witnessing 0=1, or None; integer bit operations."""
    pivots = {}
    for index, row in enumerate(matrix):
        features = sum(int(v) << j for j, v in enumerate(row))
        rhs, provenance = int(target[index]), 1 << index
        while features:
            pivot = (features & -features).bit_length()-1
            if pivot not in pivots:
                pivots[pivot] = (features, rhs, provenance)
                break
            old_features, old_rhs, old_provenance = pivots[pivot]
            features ^= old_features
            rhs ^= old_rhs
            provenance ^= old_provenance
        else:
            if rhs:
                return [i for i in range(len(matrix)) if provenance >> i & 1]
    return None


def verify_pair_proof(parent, proof):
    g, _, affine, carry = chart_case(parent)
    words = np.asarray(g['parent_audit']['all_zero_words'], dtype=np.uint64)
    bit = proof['paired_coordinate']
    if type(bit) is not int or not 0 <= bit < g['old']:
        raise ValueError('invalid paired coordinate')
    rows = proof['base_chart_rows']
    if not rows or len(set(rows)) != len(rows) or len(rows) % 2:
        raise ValueError('distinct even nonempty context rows required')
    if any(type(i) is not int or not 0 <= i < len(words) for i in rows):
        raise ValueError('chart row out of range')
    base = words[rows]
    if np.any((base >> np.uint64(bit)) & 1):
        raise ValueError('base words must have paired coordinate zero')
    partner = base ^ np.uint64(1 << bit)
    locations = np.searchsorted(words, partner)
    if np.any(locations >= len(words)) or not np.array_equal(words[locations], partner):
        raise ValueError('both paired words must be old zero words')
    kappa = proof['carry_derivative']
    if type(kappa) is not int or kappa not in (0, 1):
        raise ValueError('Boolean carry derivative required')
    if np.any((carry[rows] ^ carry[locations]) != kappa):
        raise ValueError('carry derivative is not constant on the witness')
    if np.any(np.bitwise_xor.reduce(affine[rows], axis=0)):
        raise ValueError('affine features do not XOR to zero')
    if int(np.bitwise_xor.reduce(carry[rows])) != 1:
        raise ValueError('carry values do not XOR to one')
    if proof['forbidden_phase_coordinate_value'] != 1-kappa:
        raise ValueError('incorrect forbidden phase value')
    for key, expected in (
        ('base_words', list(map(int, base))),
        ('partner_words', list(map(int, partner))),
        ('base_carry', list(map(int, carry[rows]))),
        ('partner_carry', list(map(int, carry[locations]))),
    ):
        if proof[key] != expected:
            raise ValueError('incorrect exported '+key)
    return True


def derive(parent):
    g, _, affine, carry = chart_case(parent)
    words = np.asarray(g['parent_audit']['all_zero_words'], dtype=np.uint64)
    proofs = []
    for bit in range(g['old']):
        bases = np.flatnonzero(((words >> np.uint64(bit)) & 1) == 0)
        paired = words[bases] ^ np.uint64(1 << bit)
        locations = np.searchsorted(words, paired)
        present = locations < len(words)
        present[present] &= words[locations[present]] == paired[present]
        bases, locations = bases[present], locations[present]
        derivative = carry[bases] ^ carry[locations]
        for kappa in (0, 1):
            subset = bases[derivative == kappa]
            if not len(subset):
                continue
            support = inconsistent_rows(affine[subset], carry[subset])
            if support is None:
                continue
            rows = subset[support]
            partners = np.searchsorted(words, words[rows] ^ np.uint64(1 << bit))
            proof = dict(paired_coordinate=bit, carry_derivative=kappa,
                forbidden_phase_coordinate_value=1-kappa,
                base_chart_rows=list(map(int, rows)), base_words=list(map(int, words[rows])),
                partner_words=list(map(int, words[partners])),
                base_carry=list(map(int, carry[rows])), partner_carry=list(map(int, carry[partners])))
            verify_pair_proof(parent, proof)
            proofs.append(proof)
    closed = [bit for bit in range(g['old'])
              if {p['carry_derivative'] for p in proofs if p['paired_coordinate'] == bit} == {0, 1}]
    return dict(format='cryptoqubo.paired-zero-chart-obstruction.v1',
        parent_modulus=parent['modulus'], child_modulus=2*parent['modulus'],
        old_physical_variables=g['old'], chart_words=len(words), proofs=proofs,
        all_affine_phases_impossible=bool(closed), closing_coordinates=closed,
        proof='Q(z,s)=A(z)+s B(z); B is affine. Across one old bit its difference '
              'is a fixed coupling. An even GF2 context witness with carry XOR1 forces '
              'both flip directions for every affine phase in the forbidden class.',
        scope='one pure correction state, complete fixed inherited zero chart; not ANY-fiber or global radix infeasibility',
        global_infeasibility_proved=False, public_catalog_mutated=False)


def verify_record(parent, record):
    for proof in record['proofs']:
        verify_pair_proof(parent, proof)
    closed = [bit for bit in range(parent['variables'])
              if {p['carry_derivative'] for p in record['proofs'] if p['paired_coordinate'] == bit} == {0, 1}]
    if record['closing_coordinates'] != closed or record['all_affine_phases_impossible'] != bool(closed):
        raise ValueError('incorrect all-phase claim')
    return True


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--portfolio', type=Path, required=True)
    parser.add_argument('--output', type=Path, required=True)
    args = parser.parse_args()
    portfolio = json.loads(args.portfolio.read_text())
    records = []
    for row in portfolio['representatives']:
        result = derive(row['certificate'])
        verify_record(row['certificate'], result)
        result['parent_class_id'] = row['class_id']
        records.append(result)
    report = dict(format='cryptoqubo.paired-chart-portfolio.v1', records=records,
        independently_verified=True, classes=len(records),
        all_classes_all_phases_impossible=all(r['all_affine_phases_impossible'] for r in records),
        public_catalog_mutated=False)
    atomic_json(args.output, report)
    print({key: report[key] for key in ('classes', 'all_classes_all_phases_impossible')})
