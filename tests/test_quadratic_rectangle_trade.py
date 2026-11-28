import numpy as np
from compiler.quadratic_rectangle_trade import find_rectangle_trade,verify_rectangle_trade


def test_antipodal_square_trade_is_a_quadratic_not_sidon_obstruction():
    # X=1+x0+2*x1 mod5: (00,11) have square1; (01,10) square4.
    # Binary Y has a unique representative of1 and4. All four zeros forced.
    valid=np.asarray([((1+(w&3))**2)%5==(w>>2)for w in range(32)])
    selected=[0|(1<<2),3|(1<<2),1|(4<<2),2|(4<<2)]
    trade=find_rectangle_trade(selected,2,valid)
    assert trade and verify_rectangle_trade(trade,5,valid)


def test_duplicate_output_representatives_are_not_silently_identified():
    valid=np.ones(16,dtype=bool)
    assert find_rectangle_trade([0,3,5,6],2,valid)is None


def test_batch_trade_cuts_match_all_small_transversal_obstructions():
    from itertools import product
    from compiler.quadratic_rectangle_trade import batch_rectangle_trades
    p=5;L=[1,2,2];R=[1,2,4]
    left=[(1+sum(w*(word>>i&1)for i,w in enumerate(L)))%p for word in range(8)]
    right=[sum(w*(word>>i&1)for i,w in enumerate(R))%p for word in range(8)]
    valid=np.asarray([left[word&7]**2%p==right[word>>3]for word in range(64)])
    cuts,info=batch_rectangle_trades([(x,x*x%p)for x in left],right)
    assert info['complete'] and cuts
    assert all(verify_rectangle_trade(t,6,valid)for t in cuts)
    groups=[[w for w in range(64)if valid[w]and left[w&7]==x]for x in range(p)]
    for selected in product(*groups):
        hit=any(set(t['zero_words'])<=set(selected)for t in cuts)
        assert hit==(find_rectangle_trade(selected,3,valid)is not None)


def test_batch_caps_do_not_masquerade_as_exhaustion():
    from compiler.quadratic_rectangle_trade import batch_rectangle_trades
    left=[1,2,3,4]
    cuts,info=batch_rectangle_trades([(x,x*x%5)for x in left],[1,4],maximum=0)
    assert not cuts and not info['complete']
