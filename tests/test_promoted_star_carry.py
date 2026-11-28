import time
from scripts.derive_dyadic_quadratic_gate_lift import BinarySpan,_column
from scripts.search_promoted_star_carry import star_search


def test_complete_five_gate_star_meet_in_middle_and_exact_outside_span():
    # Five disjoint pair edges sharing selector0 need five majority terms on
    # the unrestricted cube. Distinct ab monomials force that lower bound in
    # this fixed star grammar,not a general QUBO lower bound.
    n=11;N=1<<n;cols=tuple(_column(w>>i&1 for w in range(N)) for i in range(n))
    span=BinarySpan(((1<<N)-1,*cols));target=0
    for a,b in ((1,2),(3,4),(5,6),(7,8),(9,10)):
        target^=(cols[0]&cols[a])|(cols[0]&cols[b])|(cols[a]&cols[b])
    cells,diag=star_search(cols,span,span.reduce(target)[0],0,deadline=time.monotonic()+10)
    assert cells and len(cells)==5 and diag['status']=='five_star_gates'
    residual=target
    for c in cells:residual^=c.column
    assert not span.reduce(residual)[0]
    cells,diag=star_search(cols,span,span.reduce(target)[0],0,deadline=time.monotonic()+10,maximum_gates=4)
    assert cells is None and diag['status']=='complete_star_up_to_four_no_match'
    cubic=span.reduce(cols[1]&cols[2]&cols[3])[0]
    cells,diag=star_search(cols,span,cubic,0,deadline=time.monotonic()+10)
    assert cells is None and diag['status']=='exact_outside_star_span'


def test_six_gate_star_three_plus_three_meet_in_middle():
    n=13;N=1<<n;cols=tuple(_column(w>>i&1 for w in range(N)) for i in range(n))
    span=BinarySpan(((1<<N)-1,*cols));target=0
    for a,b in ((1,2),(3,4),(5,6),(7,8),(9,10),(11,12)):
        target^=(cols[0]&cols[a])|(cols[0]&cols[b])|(cols[a]&cols[b])
    cells,diag=star_search(cols,span,span.reduce(target)[0],0,deadline=time.monotonic()+20,maximum_gates=6)
    assert cells and len(cells)==6 and diag['status']=='six_star_gates'
    residual=target
    for c in cells:residual^=c.column
    assert not span.reduce(residual)[0]
