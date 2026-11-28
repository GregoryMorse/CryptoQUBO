import numpy as np
import pytest
from compiler.lazy_fixed_chart_lp import violations
from scripts.polish_streaming_fixed_leaf import features


def test_streamed_separation_matches_literal_complete_energies_and_respects_batch():
    _,F=features(range(128),7);q=np.arange(F.shape[1],dtype=np.float64)-13
    bounds=np.asarray([w.bit_count()%2 for w in range(128)],dtype=np.int8)
    margin=np.asarray([sum(float(a)*float(b) for a,b in zip(row,q))-float(t) for row,t in zip(F,bounds)])
    allbad,minimum=violations(F,q,bounds,batch=1024)
    assert allbad==list(map(int,np.flatnonzero(margin < -1e-7))) and minimum==float(margin.min())
    subset,_=violations(F,q,bounds,batch=5)
    assert len(subset)==5 and set(subset)<=set(allbad)
    assert max(margin[subset])<=sorted(margin[allbad])[4]


def test_separation_rejects_nonfinite_coefficients_and_reports_no_false_negative_rows():
    _,F=features(range(8),3);q=np.zeros(F.shape[1]);q[-1]=1
    assert violations(F,q,np.ones(8,dtype=np.int8))==([],0.0)
    q[0]=float('nan')
    with pytest.raises(ValueError):violations(F,q,np.zeros(8,dtype=np.int8))
