from itertools import combinations, product
import json
from pathlib import Path

import numpy as np

from sat_qubo.shared_inverse_leaf import compile_shared_inverse_leaf,verify_shared_leaf_certificate
from compiler.prime_square_parent_lift import PARENT_FIELDS
from scripts.fit_three_state_projective_palette import geometry
from scripts.screen_three_state_projective_palettes import UNIVERSAL_DIGITS,good_ratios


def _round():
    return Path(__file__).resolve().parents[1]/'research_results'/'compact_campaign_20261001'/'round2823'


def test_small_universal_radix_is_affine_invariant():
    for p in (7,11,13,29,31):
        w=UNIVERSAL_DIGITS[p]
        assert good_ratios(p,w)==tuple(range(2,p))
        # The normalized triple is enough, but exhaust one untranslated field.
        if p==7:
            for triple in combinations(range(p),3):
                assert {sum(a*b for a,b in zip(r,w,strict=True))%p
                        for r in product(triple,repeat=len(w))}==set(range(p))


def test_built_bank_rows_match_the_projective_polynomial():
    j=json.loads((_round()/'p29_universal_complement.json').read_bytes())
    leaf=compile_shared_inverse_leaf(29)
    p,d,s,n,comp,AB,F,allowed,groups,pairs=geometry({k:leaf[k] for k in PARENT_FIELDS},j,j['records'][0])
    assert comp and len(groups)==14
    for root in range(len(j['root_words'])):
        for out in (0,1,n//2,n-1):
            u=np.array([j['root_words'][root]>>i&1 for i in range(d)])
            v=np.array([out>>i&1 for i in range(s)])
            row=np.r_[v,(u[:,None]*v).flatten(),[v[i]*v[k] for i,k in pairs]]
            assert np.array_equal(F[root*n+out].toarray()[0],row)
            assert allowed[root,out]==((AB[out,1]-j['root_slopes'][root]*AB[out,0])%p==0)


def test_overwidth_positive_controls_replay_through_the_normal_verifier():
    rows=json.loads((_round()/'verified_outside_anchor_catalog.json').read_bytes())
    for leaf,w,pairs in zip(rows,(49,50),(812,930),strict=True):
        proof=verify_shared_leaf_certificate(leaf)
        assert leaf['variables']==w and leaf['auxiliary_bits']==0
        assert proof['unit_pairs']==pairs
