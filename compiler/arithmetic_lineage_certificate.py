"""Replay finite arithmetic coordinate ancestry without inventing an energy.

Only the final independently audited integer separator is a QUBO. Every
intermediate must be explicitly arithmetic-only and cover every unit pair.
This verifier checks archived transformations; it does not synthesize them.
"""
import copy
import json
from math import gcd

from compiler.arithmetic_unit_sections import paired_section
from compiler.inverse_witness_groups import census_wide
from compiler.rational_boolean_coordinates import project_wide_numerator
from compiler.modular_arithmetic_basis import prepare, quotient
from compiler.signed_count_coordinates import project as count_project
from scripts.probe_small_NAE_merge_charts import canonical_lineage_chart, canonical_medium_chart
from sat_qubo.shared_inverse_leaf import inverse_leaf_fingerprint

MATERIAL = ('modulus', 'target', 'variables', 'auxiliary_bits', 'left_offset',
            'right_offset', 'left_weights', 'right_weights', 'mapped_source_zero_words')


def same(a, b):
    return json.dumps(a, sort_keys=True, separators=(',', ':')) == json.dumps(b, sort_keys=True, separators=(',', ':'))


def arithmetic_chart(chart):
    n, m = chart['variables'], chart['modulus']
    if (type(n) is not int or not 1 <= n <= 20 or type(m) is not int or not 2 <= m <= 65536
            or chart['target'] != 1 or chart.get('arithmetic_only_NOT_a_QUBO') is not True
            or 'coefficients' in chart):
        raise ValueError('bounded arithmetic-only chart, never an intermediate QUBO, required')
    if any(len(chart[s+'_weights']) != n for s in ('left', 'right')):
        raise ValueError('decoder width changed')
    words = chart['mapped_source_zero_words']
    if (not words or len(words) != len(set(words))
            or any(type(w) is not int or not 0 <= w < 1 << n for w in words)):
        raise ValueError('distinct literal bounded care words required')
    pairs = set()
    for w in words:
        a, b = [(chart[s+'_offset'] + sum(v*(w >> i & 1) for i, v in enumerate(chart[s+'_weights']))) % m
                for s in ('left', 'right')]
        if a*b % m != 1:
            raise ValueError('arithmetic intermediate has an invalid inverse pair')
        pairs.add((a, b))
    expected = {(a, pow(a, -1, m)) for a in range(m) if gcd(a, m) == 1}
    if pairs != expected:
        raise ValueError('arithmetic intermediate lost complete unit coverage')
    return len(pairs)


def replay_seed(seed, parent):
    """Parent's complete native and scalar audits are the caller's obligation."""
    arithmetic_chart(seed)
    if seed['source_verified_parent_fingerprint'] != inverse_leaf_fingerprint(parent):
        raise ValueError('native source parent identity changed')
    rule = seed['arithmetic_section_rule']
    if rule == 'published_complete_zero_graph':
        expected = {k: copy.deepcopy(parent[k]) for k in MATERIAL if k != 'mapped_source_zero_words'}
        expected.update(mapped_source_zero_words=parent['verification']['all_zero_words'],
                        arithmetic_only_NOT_a_QUBO=True,
                        source_verified_parent_fingerprint=inverse_leaf_fingerprint(parent),
                        arithmetic_section_rule=rule)
    else:
        expected = paired_section(parent, census_wide(parent), rule)
    if not same(seed, expected):
        raise ValueError('deterministic arithmetic seed does not replay from audited parent')
    return dict(parent_fingerprint=inverse_leaf_fingerprint(parent), rule=rule,
                complete_unit_pairs=arithmetic_chart(seed), inherited_energy_required=rule == 'verified_zero_section')


def replay(point, seed, parent):
    seed_receipt = replay_seed(seed, parent)
    chart = copy.deepcopy(seed)
    lineage = point['arithmetic_coordinate_lineage']
    if not 1 <= len(lineage) <= 12:
        raise ValueError('bounded nonempty explicit coordinate ancestry required')
    receipts = []
    for step in lineage:
        stored = step['proposal']
        kind = step.get('kind', 'Boolean_numerator')
        if kind == 'Boolean_numerator':
            generated = project_wide_numerator(chart, chart['mapped_source_zero_words'],
                dict(numerator=stored['root_numerator'], denominator=stored['root_denominator']))
            matching = [p for p in generated if same(p, stored)]
        elif kind == 'modular_basis':
            proposed = quotient(chart, prepare(chart), stored['added_redundant_coordinates'])
            matching = [proposed] if proposed is not None and same(proposed, stored) else []
        elif kind == 'signed_count':
            proposed = count_project(chart, stored['original_axes'], mode=stored['count_code_mode'],
                                     phase=stored['count_code_phase'])
            matching = [proposed] if proposed is not None and same(proposed, stored) else []
        else:
            raise ValueError('unknown arithmetic coordinate arrow')
        if len(matching) != 1:
            raise ValueError('exact arithmetic projection did not reproduce archived proposal')
        child = canonical_lineage_chart(matching[0])
        receipts.append(dict(kind=kind, source_variables=chart['variables'], child_variables=child['variables'],
                             complete_unit_pairs=arithmetic_chart(child),
                             source_arithmetic_fingerprint=stored['source_arithmetic_fingerprint']))
        chart = child
    final = canonical_medium_chart(lineage[-1]['proposal'])
    if (point.get('arithmetic_only_NOT_a_QUBO') or point.get('selected_complement_gauge_word')
            or not same(point['source_coordinate_proposal'], lineage[-1]['proposal'])
            or any(not same(point[k], final[k]) for k in MATERIAL)):
        raise ValueError('new separator changed the replayed final decoder or care')
    return dict(seed=seed_receipt, arrows=receipts, original_decoded_pairs_preserved=True,
                intermediate_energy_identity_claimed=False, global_minimality_proved=False)
