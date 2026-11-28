from scripts.audit_native_integer_saturation import binary_rank


def test_binary_primitivity_distinguishes_cleared_and_full_kernel():
    assert binary_rank([[1,2]])[0]==1
    assert binary_rank([[2,4]])[0]==0
    assert binary_rank([[1,0,1],[0,1,1]])[0]==2
