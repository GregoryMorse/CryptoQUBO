from scripts.probe_promoted_input_root_rechart import inverse_pivot,protected_copy_bound
from itertools import product


def test_unit_pivot_inverse_is_an_identity_on_all_integer_inputs():
    form=(1,(2,-1,3));c,row=inverse_pivot(form,1)
    for values in product(range(-2,3),repeat=3):
        y=list(values);y[1]=form[0]+sum(a*b for a,b in zip(form[1],values))
        assert c+sum(a*b for a,b in zip(row,y))==values[1]


def test_gcd_certificate_protects_old_shared_ports_beyond_the_finite_root_library():
    case=dict(modulus=128,width=3,left_offset=1,right_offset=1,left_weights=(120,2,112),right_weights=(8,4,16))
    check=protected_copy_bound(case,0,2)
    assert check['status']=='exact_no_port_saving_for_this_entire_native_unit_pivot_family'
    assert check['variables_lower_bound']==8
