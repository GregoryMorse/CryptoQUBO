"""Immutable historical parents for controls, not current-best catalog rows."""
from sat_qubo.shared_inverse_leaf import verify_shared_leaf,metrics,inverse_leaf_fingerprint


def ancestor17_Q2_10_variables():
    leaf=dict(modulus=17,target=1,variables=10,auxiliary_bits=0,
        left_offset=0,left_weights=[16,16,14,13,9,0,0,0,0,0],
        right_offset=0,right_weights=[0,0,0,0,0,16,16,14,13,9],
        coefficients=[0,2,2,0,0,0,0,2,0,2,-1,0,-1,2,-2,2,-1,1,0,0,-1,0,0,-1,-1,2,-2,-1,0,0,-2,2,-2,-1,1,2,0,-1,0,1,1,-1,-2,1,-2,-1,1,0,-1,0,1,2,-2,0,-1,2])
    leaf['verification']=verify_shared_leaf(leaf);leaf['metrics']=metrics(leaf)
    return leaf


def ancestor17_Q2_8_variables():
    """Historical polished quotient; do not rebind it to today's best chart."""
    parent=ancestor17_Q2_10_variables()
    assert inverse_leaf_fingerprint(parent)=='bf5945a9714649ba4145ced165c29f960c0eeddbe76b4d130c66626a2540f5cf'
    leaf=dict(modulus=17,target=1,variables=8,auxiliary_bits=0,
        left_offset=0,left_weights=[1,1,16,1,1,3,4,7],
        right_offset=7,right_weights=[1,2,14,8,13,0,16,0],
        coefficients=[0,2,0,1,2,2,0,0,2,0,-1,-2,0,-1,2,-1,1,-2,-2,-1,-1,0,-1,-2,2,2,0,-1,1,-2,2,0,-1,-1,0,0,1],
        integer_affine_source_parent=parent,
        source_coordinate_proposal=dict(source_variables=10,proposed_variables=8,
            source_fingerprint=inverse_leaf_fingerprint(parent),
            retained_source_coordinates=[0,2,3,4,6,7,8,9]),
        integer_affine_constructor_certificate=dict(coefficients=[-2,2,2,2,0,3,0,2,0,-1,4,2,-1,2,-2,-1,0,-2,2,-2,-1,1,-2,-3,1,1,-3,-5,3,-4,3,0,2,-3,1,-1,2]))
    leaf['verification']=verify_shared_leaf(leaf);leaf['metrics']=metrics(leaf)
    return leaf


def ancestor19_Q2_8_variables():
    """Historical complete root-network control, independent of best rank."""
    leaf=dict(modulus=19,target=1,variables=8,auxiliary_bits=0,left_offset=17,right_offset=10,
        left_weights=[18,18,15,15,5,14,6,8],right_weights=[2,2,16,14,14,1,15,11],
        coefficients=[0,1,2,2,0,1,2,0,-2,-2,2,2,1,0,-1,1,0,-1,0,-2,2,1,-2,-2,0,0,-2,-1,-2,-2,0,2,1,-1,1,-1,1])
    leaf['verification']=verify_shared_leaf(leaf);leaf['metrics']=metrics(leaf)
    return leaf


def ancestor23_Q2_12_variables():
    """Exact old Q2 source for projection controls, not today's best point."""
    leaf=dict(modulus=23,target=1,variables=12,auxiliary_bits=0,
        left_offset=11,left_weights=[0,0,0,0,0,3,5,6,7,8,8,10],
        right_offset=19,right_weights=[2,5,6,9,10,22,0,0,0,0,0,0],
        coefficients=[0,2,2,1,2,0,2,1,2,2,0,1,-1,-1,-2,1,0,2,2,-2,-1,0,2,-2,0,-1,1,-2,0,0,2,-2,1,2,1,-2,0,-2,-2,1,2,-1,1,0,-2,-2,1,0,1,-1,1,-1,-2,-2,-2,2,-2,-2,2,2,0,0,-2,0,0,-1,1,1,1,0,-2,1,-2,1,-1,-2,1,-1,2])
    assert inverse_leaf_fingerprint(leaf)=='34ea03bdb86e8d6fab1b08982f8747255351ea3d321fabf566454801dc32affb'
    leaf['verification']=verify_shared_leaf(leaf);leaf['metrics']=metrics(leaf)
    return leaf


def ancestor81_Q2_10_variables():
    """Original ten-coordinate Q2 parent of the historical six-ghost chart."""
    leaf=dict(modulus=81,target=1,variables=10,auxiliary_bits=0,left_offset=17,right_offset=35,
        left_weights=[2,78,3,9,9,54,54,0,0,0],right_weights=[47,39,69,72,18,27,27,36,27,54],
        coefficients=[0,2,1,1,-1,2,0,1,1,-1,2,1,-2,1,0,0,0,-2,0,1,-1,-1,0,0,-1,-2,-2,-2,-1,0,0,2,-1,-2,0,0,0,-1,2,2,-2,2,-1,2,2,-2,0,0,0,0,0,0,-2,1,1,2])
    assert inverse_leaf_fingerprint(leaf)=='18d5e58e379ab9a274dccf7163e5000966bedd7521960d0055406b496895e916'
    leaf['verification']=verify_shared_leaf(leaf);leaf['metrics']=metrics(leaf)
    return leaf
