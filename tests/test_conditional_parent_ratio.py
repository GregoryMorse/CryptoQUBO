from itertools import product
import numpy as np
from scripts.profile_conditional_parent_ratio import inspect,evaluate


def test_radius_witness_and_scalar_coefficient_envelope():
    # P=(x-y)^2;Q=-3*x+3*y+z. Parent zeros with z=0 have Q=0.
    P=(1,1,0,-2,0,0,0);Q=(-3,3,1,0,0,0,0)
    report=inspect(P,Q,3,[0,3],4)
    assert report['multiplier_necessary_lower_bound']==4
    assert report['scalar_repair_maxQ_necessary_lower_bound']==8
    assert report['best_norm_multiplier_ignoring_global_positivity']==4
    witness=report['exact_lower_bound_witness'];w=witness['word']
    assert 3*evaluate(P,w,3)+evaluate(Q,w,3)<1
    for bits in product((0,1),repeat=3):
        word=sum(v<<i for i,v in enumerate(bits));p=evaluate(P,word,3);q=evaluate(Q,word,3)
        assert p==0 or 4*p+q>=1
