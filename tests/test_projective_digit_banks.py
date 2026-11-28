from itertools import product

import numpy as np
import pytest

from compiler.anchored_prime_square import _literal_bank, _strong, construct
from sat_qubo.modular_cache import _zero_auxiliary_terms, _zero_auxiliary_vector
from sat_qubo.shared_inverse_leaf import shared_inverse_portfolio, verify_shared_leaf_certificate
from scripts.census_projective_digit_banks import directions


def test_directed_implications_are_nonnegative_and_force_the_cycle():
    arcs=((0,1),(1,2),(2,0))
    assert _strong(0b111,arcs) and not _strong(0b011,arcs)
    for u in product((0,1),repeat=3):
        for w in product((0,1),repeat=3):
            terms=[u[j]*w[i]-w[i]*w[j]+w[j]*(1-u[j]) for i,j in arcs]
            assert min(terms)>=0
            energy=sum(terms)+sum(w[i]*(1-u[i]) for i in range(3))
            if u==(1,1,1):
                assert (energy==0)==(w in ((0,0,0),(1,1,1)))


def test_literal_bank_certificate_replays_and_does_not_ignore_bad_zero():
    history=shared_inverse_portfolio(include_adapter_variants=True)[49]
    live=next(leaf for leaf in history.values()
              if leaf.get('prime_square_parent',{}).get('version') in (2,3,4))
    proof=live['prime_square_parent']; s=len(proof['active_columns'])
    start=proof['parent']['variables']; ports=(*proof['active_columns'],*range(start,start+s))
    _,h,j=_zero_auxiliary_terms(live['coefficients'],live['variables'])
    q={(i,k):j[ports[i],ports[k]] for i in range(2*s) for k in range(max(s,i+1),2*s)}
    local=_zero_auxiliary_vector(0,[0]*s+h[start:start+s],q)
    variant=construct(proof['parent'],proof['active_columns'],proof['anchor'],bank_coefficients=local)
    assert tuple(variant['coefficients'])==tuple(live['coefficients'])
    assert verify_shared_leaf_certificate(variant)['all_zero_words']==live['verification']['all_zero_words']
    variant['left_offset']=(variant['left_offset']+1)%49
    with pytest.raises(ValueError,match='changed anchored field'):
        verify_shared_leaf_certificate(variant)
    with pytest.raises(ValueError,match='allowed outputs'):
        _literal_bank([0]*(4*5//2+1),2,{3},0)


def test_projective_envelope_is_realizable_at_every_nonforced_zero():
    # The first control row is forced to zero. Over F_5 a single
    # coefficient vector can avoid the other three hyperplanes at once.
    rows=np.array(((1,0,0),(1,1,0),(1,0,1),(1,1,1)))
    space=np.array(((0,1,0,0,0,0),(0,0,1,0,0,0)))
    mask,chosen=directions(rows,space,5)
    assert mask==0b1110
    assert tuple(np.flatnonzero((rows@chosen[:3])%5))==(1,2,3)
