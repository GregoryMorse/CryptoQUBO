import numpy as np
from scripts.solve_small_multioutput_relation import audit_primitive,recover_exact_vertex
from scripts.polish_streaming_fixed_leaf import features


def test_ANY_audit_accepts_multiple_correct_zero_output_codes():
    _,X=features(np.arange(8,dtype=np.uint64),3)
    q=[0,1,1,0,0,-2,0]
    assert audit_primitive(q,X,[0,1],1,[0,0])==[[0,3],[0,3]]
    assert audit_primitive([0]*7,X,[0,1],1,[0,0])is None


def test_exact_vertex_recovery_and_AND_with_a_second_counted_output():
    _,X=features(np.arange(16,dtype=np.uint64),4)
    q=[0,0,3,1,1,-2,0,-2,0,0,0];observed=[0,1,2,3];target=[0,0,0,1]
    assert audit_primitive(q,X,observed,2,target)==[[0],[0],[0],[1]]
    selected=np.asarray([0,1,2,7]);rhs=np.zeros(16,dtype=int)
    for p,t in zip(observed,target):
        for code in range(4):
            if code.bit_count()%2!=t:rhs[p+(code<<2)]=1
    recovered=recover_exact_vertex(np.asarray(q,dtype=float),X,rhs,selected)
    assert recovered is not None and audit_primitive(recovered,X,observed,2,target)is not None
