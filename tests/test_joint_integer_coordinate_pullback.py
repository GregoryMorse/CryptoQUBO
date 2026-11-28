from itertools import product
import pytest
from sat_qubo.integer_qubo_rechart import unimodular_pair_pullback_parts
from sat_qubo.modular_qubo import qubo_energy


@pytest.mark.parametrize('forms',[
    ((0,(1,1,-1,0)),(0,(1,0,1,-1))),
    ((0,(1,0,1,-1)),(0,(1,1,-1,0))),
    ((-1,(0,1,2,1)),(1,(1,1,1,0))),
])
def test_joint_integer_pullback_keeps_exact_bilinear_terms_and_domain_identity(forms):
    q=(1,2,2,1,-2,0,0,-2,0,-2,0);pivots=(1,2)
    bare,domains,proof=unimodular_pair_pullback_parts(q,pivots,forms)
    weight=proof['analytic_common_domain_weight'];repaired=tuple(a+weight*(d+e) for a,d,e in zip(bare,*domains))
    for bits in product((0,1),repeat=4):
        old=list(bits)
        for axis,(c,row) in zip(pivots,proof['inverse_old_forms']):old[axis]=c+sum(a*b for a,b in zip(row,bits))
        for axis,(c,row) in zip(pivots,forms):assert c+sum(a*b for a,b in zip(row,old))==bits[axis]
        assert qubo_energy(bare,bits)==qubo_energy(q,old)
        for axis,domain in zip(pivots,domains):assert qubo_energy(domain,bits)==old[axis]*(old[axis]-1)
        assert qubo_energy(repaired,bits)>=0
        if any(old[i] not in (0,1) for i in pivots):assert qubo_energy(repaired,bits)>0
        assert (qubo_energy(repaired,bits)==0)==(all(old[i] in (0,1) for i in pivots) and qubo_energy(q,old)==0)


def test_nonunimodular_pair_is_not_silently_inverted_over_rationals():
    with pytest.raises(ValueError,match='unimodular'):
        unimodular_pair_pullback_parts((1,1,0,0),(0,1),((0,(1,1)),(0,(1,-1))))
