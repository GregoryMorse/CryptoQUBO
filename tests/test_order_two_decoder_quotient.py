import gurobipy as gp
from compiler.order_two_decoder_quotient import quotient_chart
from scripts.audit_small_chart_ANY_obstructions import audit_chart,replay
from sat_qubo.shared_inverse_leaf import verify_shared_leaf
from sat_qubo.modular_cache import _zero_auxiliary_vector


def test_order_two_quotient_constructs_the_known_free_mod8_cell():
    parent=dict(modulus=8,target=1,variables=3,auxiliary_bits=0,left_offset=1,right_offset=1,
        left_weights=[2,4,4],right_weights=[2,4,4],mapped_source_zero_words=list(range(8)))
    chart,proof=quotient_chart(parent)
    assert chart['variables']==2 and proof['rank']==1
    assert proof['arithmetic_identity_verified_on_entire_old_boolean_cube']
    assert verify_shared_leaf(dict(chart,coefficients=[0]*4))['unit_pairs']==4


def test_arithmetic_quotient_does_NOT_preserve_quadratic_separator_existence():
    # (x0+x1-x2-x3)^2 is a valid four-bit ideal QUBO. Quotienting the
    # two order-two left copies gives three-bit even parity, impossible
    # for a nonnegative quadratic with positive gaps on the odd words.
    parent=dict(modulus=8,target=1,variables=4,auxiliary_bits=0,left_offset=1,right_offset=1,
        left_weights=[2,4,0,4],right_weights=[6,0,4,0],
        coefficients=list(_zero_auxiliary_vector(0,[1]*4,
            {(0,1):2,(0,2):-2,(0,3):-2,(1,2):-2,(1,3):-2,(2,3):2})))
    audit=verify_shared_leaf(parent);parent['mapped_source_zero_words']=audit['all_zero_words']
    chart,proof=quotient_chart(parent)
    assert chart['variables']==3 and 'coefficients'not in chart
    with gp.Env(params={'OutputFlag':0})as env:negative=audit_chart(chart,env)
    assert negative['proof']is not None and replay(chart,negative['proof'])


def test_independent_order_two_ports_have_no_spurious_dimension_reduction():
    chart=dict(modulus=8,target=1,variables=3,left_offset=1,right_offset=1,
        left_weights=[2,4,0],right_weights=[6,0,4],mapped_source_zero_words=[0,3,5,6])
    assert quotient_chart(chart)is None
