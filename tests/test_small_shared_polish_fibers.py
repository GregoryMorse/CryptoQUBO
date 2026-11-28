import math
import numpy as np
from scripts.polish_small_shared_ternary import unit_fiber_groups


def test_prime_polish_does_not_drop_units_divisible_by_three():
    for modulus in(23,43,53):
        left=np.arange(modulus)
        groups=unit_fiber_groups(left!=0,left,modulus)
        assert groups==[[a]for a in range(1,modulus)]
        assert [3]in groups


def test_prime_power_polish_covers_exactly_the_unit_fibers_and_all_aliases():
    for modulus in(8,9,27,81,243):
        left=np.repeat(np.arange(modulus),2)
        valid=np.array([math.gcd(int(a),modulus)==1 for a in left])
        groups=unit_fiber_groups(valid,left,modulus)
        assert groups==[[2*a,2*a+1]for a in range(modulus)if math.gcd(a,modulus)==1]
