from scripts.verify_metric_prime_gain import gray_audit


def test_gray_integer_unit_audit_and_all_actual_raw_zeros():
    result=gray_audit([-1,-1,0,2],[1],[1],2)
    assert result['all_zero_words']==[3]and result['minimum_invalid_energy']==1
    assert result['assignments']==4 and result['covered_semantics']==1


def test_gray_audit_rejects_false_zero_and_missing_unit_pair():
    for q in([0,0,0,0],[-1,-1,0,3]):
        try:gray_audit(q,[1],[1],2)
        except ValueError:pass
        else:raise AssertionError('invalid candidate passed independent Gray audit')
