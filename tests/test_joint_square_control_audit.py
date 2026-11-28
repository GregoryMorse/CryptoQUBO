from scripts.audit_joint_square_controls import verify_positive


def test_direct_square_control_auditor_checks_every_raw_word():
    # x and y are one bit, so x^2=y is equality, with exact gap1.
    r=dict(modulus=2,left_basis=[1],right_basis=[1],coefficients=[1,1,-2,0])
    assert verify_positive(r)['covered_inputs']==2
    r['coefficients']=[0,0,0,0]
    try:
        verify_positive(r)
    except ValueError:
        pass
    else:
        raise AssertionError('invalid zero-energy states escaped audit')
