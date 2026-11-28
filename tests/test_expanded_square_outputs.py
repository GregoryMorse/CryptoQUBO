from scripts.audit_square_witness_conflicts import audit_query
from compiler.quadratic_rectangle_trade import batch_rectangle_trades


def test_independent_auditor_checks_preloaded_not_only_lazy_trades():
    p=5;L=[1,2,2];R=[1,2,4]
    left=[(1+sum(w*(z>>i&1)for i,w in enumerate(L)))%p for z in range(8)]
    right=[sum(w*(z>>i&1)for i,w in enumerate(R))%p for z in range(8)]
    trades,_=batch_rectangle_trades([(x,x*x%p)for x in left],right)
    report=dict(modulus=p,left_basis=L,right_basis=R,left_offset=1,right_offset=0,
                pair_sum_necessary_test={'status':'not_hall'},exact_trade_blocks=[],
                exact_Farkas_blocks=[],preloaded_trade_blocks=trades)
    assert audit_query(report)==(0,len(trades),0)
    report['preloaded_trade_blocks'][0]['swapped_words'][0]=0
    try:
        audit_query(report)
    except ValueError:
        pass
    else:
        raise AssertionError('tampered preloaded trade was not rejected')
