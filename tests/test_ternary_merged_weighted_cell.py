import json
from pathlib import Path

import numpy as np

from scripts.search_ternary_merged_inverse_cell import conditional_table, EXACT_SEED, LOW
from scripts.search_ternary_merged_weighted_cell import (
    decoder_table, nonzero_inverse_ports, possible_zero_support, prefix_symmetry_maps,
    transport_proof, verify_and_extend, verify_moment_identity,
    moment_zero_closure,
)


def test_general_decoder_contains_old_high_digit_grammar_exactly():
    for delta in ((0,)*11,(1,)*11,(2,)*11,tuple(map(int,(EXACT_SEED-LOW)//3))):
        old=conditional_table(delta)
        new=decoder_table(tuple(map(int,LOW+3*np.asarray(delta))))
        assert np.array_equal(old[2],new[2]) and old[3]==new[3]


def test_every_canonical_output_weight_pair_has_an_exact_domain():
    for weights in ((i,j) for i in range(1,5) for j in range(i,5)):
        _bits,matrix,valid,groups=decoder_table(tuple(map(int,EXACT_SEED)),weights)
        assert matrix.shape==(352,79) and valid.shape==(352,) and len(groups)==54
        assert verify_and_extend((0,)*79,tuple(map(int,EXACT_SEED)),weights) is None
    assert nonzero_inverse_ports(tuple(map(int,EXACT_SEED)))
    for index,value in ((8,3),(9,0),(10,0),(6,1),(7,1)):
        labels=list(map(int,EXACT_SEED)); labels[index]=value
        assert not nonzero_inverse_ports(labels)


def test_boolean_symmetries_preserve_prefix_and_transport_exact_geometry():
    source=Path(__file__).resolve().parents[1]/'research_results/compact_campaign_20261001/round171/seed.json'
    proof=json.loads(source.read_text())['trials'][0]['exact_row_contradiction']
    _bits,matrix,_valid,_groups=decoder_table(tuple(map(int,EXACT_SEED)))
    assert verify_moment_identity(proof,matrix)
    maps=prefix_symmetry_maps()
    assert len(maps)==48 and len(set(maps))==48
    assert all(sorted(mapping)==list(range(352)) for mapping in maps)
    for mapping in maps:
        assert verify_moment_identity(transport_proof(proof,mapping),matrix)
    wrong=dict(proof,inequality_weights=[(0,-1)])
    assert not verify_moment_identity(wrong,matrix)


def test_incompatible_selected_representatives_make_only_vacuous_cuts():
    assert possible_zero_support((0,))
    assert not possible_zero_support((0,1))


def test_forced_zeros_propagate_even_through_unselected_aliases():
    proof=dict(inequality_weights=[(4,1),(5,1)],zero_weights=[(1,-1),(2,-1)])
    following=dict(inequality_weights=[(6,1)],zero_weights=[(4,-1),(5,-1)])
    # This tests implication bookkeeping; actual search separately checks
    # that every submitted proof has the exact quadratic moment identity.
    assert moment_zero_closure([following,proof],(1,2))=={1,2,4,5,6}
    assert moment_zero_closure([proof],(1,))=={1}
