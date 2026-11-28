import numpy as np

from scripts.search_streamed_shared_fibers import cutting_rows,integer_fit


def test_relaxed_separator_keeps_fractional_coefficients():
    # E=0.25+0.75*x, only x=1 must have unit energy. Integer coercion
    # here would create a false violation on the already-constrained row.
    assert cutting_rows(1,[.75,.25],np.array([0,1],dtype='uint8'),set())==([],0,0)


def test_integer_stream_finds_negative_and_wrong_zero_rows():
    # Two unary terms then xy then constant. E(0,0)=0,
    # E(1,0)=-1, E(0,1)=1, and E(1,1)=0.
    invalid = np.array([0,1,1,1],dtype='uint8')
    assert cutting_rows(2,[-1,1,0,0],invalid,{1},integer=True)==([3],2,-1.)
    assert cutting_rows(2,[-1,1,0,0],invalid,set(),limit=1,integer=True)==([1],2,-2.)


def test_integer_fiber_master_enforces_existential_zero():
    # The first group has two permissible representatives; the second
    # has exactly one. Replay both semantic minima from the coefficients.
    invalid = np.array([0,0,0,1],dtype='uint8')
    q,result = integer_fit(2,{0,1,2,3},[(0,1),(2,)],invalid,2,3)
    assert result.status==0 and q is not None
    assert cutting_rows(2,q,invalid,set(),integer=True)==([],0,0)
    h,k,z,c = q
    assert min(c,c+h)==0
    assert c+k==0
    assert c+h+k+z>=1
