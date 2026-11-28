import numpy as np
import pytest

from scripts.polish_prime_seven_fourth import ConditionalSeparator


def test_conditional_invalid_minimum_matches_exhaustion():
    # Boundary {0,1}, two independent components {2,3} and {4}.
    # Only anchors 0 and 1 have valid extensions.
    edges = ((0,2),(1,4),(2,3))
    good = (0,4,16,20,1,9)
    oracle = ConditionalSeparator(5,2,edges,good)
    invalid = [w for w in range(32) if w not in good]
    for values in ((0,1,2,2,-4,-1,1,3,1),(1,3,-2,4,5,0,-3,-2,-7)):
        coefficients = np.array(values,dtype=np.int64)
        w,score = oracle.minimum_invalid(coefficients)[0]
        assert w in invalid
        assert score == min(oracle.matrix(invalid) @ coefficients)
        assert score == (oracle.matrix([w]) @ coefficients)[0]


def test_non_rectangular_zero_section_is_refused():
    # If these are the only two zeros, the two remainder variables
    # cannot be disconnected conditional on the anchor.
    with pytest.raises(ValueError,match="not a product"):
        ConditionalSeparator(3,1,(),(0,6))
