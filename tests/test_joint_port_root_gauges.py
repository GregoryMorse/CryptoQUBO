from itertools import product
from scripts.compile_joint_port_root_candidates import gauge_case
from sat_qubo.integer_qubo_rechart import boolean_coordinate_gauge
from sat_qubo.modular_qubo import qubo_energy


def test_Boolean_output_gauges_preserve_every_energy_and_both_integer_decoders():
    case=dict(width=4,modulus=16,left_offset=3,right_offset=5,left_weights=(2,4,6,8),right_weights=(8,0,4,2),selected=(0,5,10,15))
    q=(1,2,2,1,-2,0,0,-2,0,-2,0);mask=(1,0,1,0);child=gauge_case(case,mask);gq=boolean_coordinate_gauge(q,mask)
    for bits in product((0,1),repeat=4):
        old=tuple(a^b for a,b in zip(bits,mask))
        assert qubo_energy(gq,bits)==qubo_energy(q,old)
        for side in ('left','right'):
            assert (child[side+'_offset']+sum(a*b for a,b in zip(child[side+'_weights'],bits)))%16==(case[side+'_offset']+sum(a*b for a,b in zip(case[side+'_weights'],old)))%16
    assert set(child['selected'])=={w^5 for w in case['selected']}
