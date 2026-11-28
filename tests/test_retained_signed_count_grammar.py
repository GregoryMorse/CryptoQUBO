import itertools
import numpy as np
from scripts.search_retained_signed_count_grammar import verify_counter


def test_two_output_counter_replay_checks_full_range_and_shared_states():
    A=np.asarray([[1,*(w>>i&1 for i in range(3))]for w in range(8)],dtype=np.int64)
    N=np.eye(4,dtype=np.int64);N[1:,0]=-1;minor=np.asarray([0,1,2,4])
    forms=np.asarray([[0,2,0,0],[0,0,2,0],[0,0,0,0],[0,0,0,0],[0,0,0,0]],dtype=np.int64);carry=A[:,1]^A[:,2]
    point=verify_counter(A,N,minor,carry,forms,7,np.asarray([0,4,2,1,0,0]))
    assert point['outputs']==4 and point['both_new_states_counted']
    assert point['integer_equation_terms'][-1]['output_terms']==[(2,-2),(3,-4)]
