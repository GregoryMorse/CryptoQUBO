from itertools import combinations
import numpy as np

from compiler.repeated_radix_chamber import canonical,chamber_words,decoder_blocks,lift_ordered_penalty,mirrored_quadratic_dimension
from sat_qubo.shared_inverse_leaf import restrict_coefficients,verify_shared_leaf
from scripts.audit_partial_alias_candidate import scalar_energy
from scripts.probe_repeated_radix_chamber import mirror_invariance


def test_adjacency_guard_reuses_decoder_variables_and_keeps_a_word_per_unit():
    base = dict(variables=2,modulus=3,target=1,auxiliary_bits=0,left_offset=0,right_offset=0,
                left_weights=[1,1],right_weights=[1,1],coefficients=[-1,-3,3,1])
    groups = decoder_blocks(base)
    assert tuple(chamber_words(groups))==(0,1,3)
    assert canonical(2,groups)==1
    child,proof = lift_ordered_penalty(base)
    assert proof[0]['guard']==3
    assert child['coefficients']==[-1,0,0,1]
    assert verify_shared_leaf(child)['unit_pairs']==2


def test_every_word_meets_the_sorting_energy_dominance_bound():
    base = dict(variables=5,modulus=11,target=1,auxiliary_bits=0,left_offset=3,right_offset=4,
                left_weights=[1,2,1,2,1],right_weights=[3,4,3,4,3],
                coefficients=[5,-2,-3,4,2, 9,-4,2,6, 1,-7,2, 3,-1, 5, -2])
    blocks = decoder_blocks(base)
    child,_ = lift_ordered_penalty(base,gap=7)
    for w in range(32):
        t = canonical(w,blocks)
        inv = sum(not (w>>i&1) and (w>>j&1) for axes in blocks for i,j in combinations(axes,2))
        assert scalar_energy(child['coefficients'],5,w) >= scalar_energy(base['coefficients'],5,t)+7*inv
        if not inv:
            assert scalar_energy(child['coefficients'],5,w)==scalar_energy(base['coefficients'],5,w)


def test_mirror_complement_survives_the_chamber_lift():
    base = dict(variables=5,modulus=11,target=1,auxiliary_bits=0,left_offset=3,right_offset=4,
                left_weights=[1,2,1,2,1],right_weights=[3,4,3,4,3],
                coefficients=[5,-2,-3,4,2, 9,-4,2,6, 1,-7,2, 3,-1, 5, -2])
    blocks = decoder_blocks(base)
    aliases = [None]*5
    for group in blocks:
        for a,b in zip(group,reversed(group)):
            aliases[a] = (b,1,-1)
    q = base['coefficients']
    sym = mirror_invariance(5,blocks)
    assert 16-np.linalg.matrix_rank(sym)==mirrored_quadratic_dimension(blocks)
    parent = dict(base,coefficients=[q0+q1 for q0,q1 in zip(q,restrict_coefficients(q,aliases,5))])
    assert not np.any(sym@parent['coefficients'])
    child,_ = lift_ordered_penalty(parent)
    assert not np.any(sym@child['coefficients'])
