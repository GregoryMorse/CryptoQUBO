import itertools
import numpy as np
from scripts.learn_sparse_scalar_charts import field_from_scalar_Q,integer_separator


def test_output_difference_is_an_affine_separator_for_and_graph():
    q=[0,0,3,1,-2,-2,0];field=field_from_scalar_Q(q,2)
    assert field==(3,-2,-2)
    A=np.asarray([[1,*bits]for bits in itertools.product((0,1),repeat=2)],dtype=np.int64);target=A[:,1]*A[:,2]
    assert np.all((A@field)*(1-2*target)>=1)
    recovered=integer_separator(A,target,np.asarray(field,dtype=float)/3)
    assert recovered is not None and np.all((A@recovered)*(1-2*target)>=1)
