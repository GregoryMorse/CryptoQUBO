from compiler.exact_farkas_support import recover_direction


def test_dependent_support_needs_a_combination_not_a_single_kernel_vector():
    K=[[1,2,-1],[1,-1,2]]
    def acceptable(v):return v[1]>=0 and v[2]>=0 and v[1]+v[2]>0 and v[0]-v[1]-v[2]==0
    assert all(not acceptable([s*x for x in c])for c in K for s in(1,-1))
    v=recover_direction(K,[2,1,1],acceptable)
    assert acceptable(v)


def test_bad_numeric_hint_cannot_bypass_exact_verifier():
    assert recover_direction([[1,2],[3,4]],[1.,1.],lambda v:False)is None


def test_single_exact_kernel_direction_still_works():
    assert recover_direction([[-2,-3]],[2.,3.],lambda v:v==[2,3])==[2,3]
