import numpy as np
from scripts.probe_joint_faces_incremental import incremental_lp


def test_incremental_LP_reuses_rows_and_checks_all_missing_inequalities():
    # Initially q1>=1; a later row requires q1>=2.
    Z=np.asarray([[1,0]],dtype=np.int8)
    F=np.asarray([[0,1],[0,1],[0,-1]],dtype=np.int8)
    result=incremental_lp(Z,F,[1,2,-3],seconds=8,initial=1,batch=1)
    assert result['status']=='all_required_finite_faces_feasible_NOT_a_QUBO'
    q=np.asarray(result['numeric_coefficients'])
    assert np.max(np.abs(Z@q))<1e-8
    assert np.all(F@q>=np.asarray([1,2,-3])-1e-8)
    assert len(result['iterations'])>=2


def test_incremental_contradiction_is_an_exact_cancelling_matrix_identity():
    Z=np.asarray([[1,0]],dtype=np.int8)
    F=np.asarray([[0,1],[0,-1]],dtype=np.int8);h=np.asarray([1,1])
    result=incremental_lp(Z,F,h,seconds=8,initial=1,batch=1)
    assert result['status']=='exact_matrix_Farkas_identity_found_NEEDS_semantic_replay'
    p=result['exact_matrix_certificate'];nz=len(p['zero_indices']);v=p['weights']
    rows=[*Z[p['zero_indices']],*F[p['inequality_indices']]]
    assert all(sum(int(a)*int(b)for a,b in zip(v,column))==0 for column in np.asarray(rows).T)
    assert sum(int(a)*int(h[i])for a,i in zip(v[nz:],p['inequality_indices']))>0
