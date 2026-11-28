from itertools import product
import pytest
from compiler.affine_root_counter import binary_counter_columns,counter_penalty
from sat_qubo.modular_qubo import qubo_energy


@pytest.mark.parametrize('n',(4,5,6,7))
def test_counter_has_exact_unique_two_output_code_and_global_nonnegative_energy(n):
    forms=[(0,tuple(int(i==j)for i in range(n)))for j in range(n)]
    q=counter_penalty(forms,(n,n+1),n+2)
    words=list(product((0,1),repeat=n))
    columns=[sum(bits[j]<<i for i,bits in enumerate(words))for j in range(n)]
    a,b=binary_counter_columns(columns)
    for i,bits in enumerate(words):
        code=(a>>i&1)+2*(b>>i&1)
        assert code==sum(bits)//2
        for out in product((0,1),repeat=2):
            energy=qubo_energy(q,(*bits,*out))
            assert energy>=0 and (energy==0)==(out[0]+2*out[1]==code)


def test_counter_replaces_six_pair_products_on_a_legitimate_parent_care_domain():
    words=[i for i in range(16)if i!=15]
    columns=[sum((w>>j&1)<<i for i,w in enumerate(words))for j in range(4)]
    a,b=binary_counter_columns(columns);pair_parity=0
    for i in range(4):
        for j in range(i+1,4):pair_parity^=columns[i]&columns[j]
    assert a^b==pair_parity
