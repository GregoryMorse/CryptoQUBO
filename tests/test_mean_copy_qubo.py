from itertools import product
from compiler.mean_copy_qubo import compile_mean_copies,divide_radix


def energy(q,bits):
    from itertools import combinations
    n=len(bits)
    return q[-1]+sum(a*b for a,b in zip(q,bits))+sum(v*bits[i]*bits[j]for(i,j),v in zip(combinations(range(n),2),q[n:-1]))


def test_mean_copies_bound_coefficients_and_enforce_consistency_for_free():
    # Source2(x-y)^2 has only00and11zeros. Its multi-affine extension is
    # strictly positive when either mean is fractional.
    q,proof=compile_mean_copies((2,2,-4,0),[2,2])
    assert max(map(abs,q))==1 and proof['variables']==4
    zeros=[]
    for bits in product((0,1),repeat=4):
        assert energy(q,bits)>=0
        if energy(q,bits)==0:zeros.append(bits)
    assert zeros==[(0,0,0,0),(1,1,1,1)]


def test_half_integral_linear_is_corrected_by_positive_matching():
    q,proof=compile_mean_copies((3,0),[2])
    assert q==(2,2,-1,0)and proof['half_weight_matching_edges']==[[0,1]]
    for bits in product((0,1),repeat=2):
        mean=sum(bits)/2
        assert energy(q,bits)==3*mean+(bits[0]-bits[1])**2/2


def test_radix_division_including_nonunit_divisors():
    assert divide_radix(6,2,16)*2%16==6
    assert divide_radix(7,3,16)*3%16==7


def test_multiplicity_CSP_has_an_exact_nontrivial_positive_control():
    from compiler.mean_copy_qubo import solve_multiplicities
    # Triangle popcount squeeze plus3*t. Zero set is0000and1110,no edge.
    q=(1,1,1,3,-1,-1,0,-1,0,0,0)
    result=solve_multiplicities(q,[(1,0)]*4,5,budget=6,seconds=2)
    assert result['best']and result['best']['variables']==5
    assert max(map(abs,result['best']['coefficients']))<=2


def test_weighted_copies_allow_a_sparser_one_to_two_split():
    from compiler.mean_copy_qubo import compile_weighted_mean_copies
    q,proof=compile_weighted_mean_copies((3,0),[[1,2]])
    assert q==(1,2,0,0)and proof['copy_parts']==[[1,2]]
    for bits in product((0,1),repeat=2):assert energy(q,bits)==3*(bits[0]+2*bits[1])/3
