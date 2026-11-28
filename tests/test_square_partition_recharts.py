import numpy as np
from scripts.probe_square_partition_recharts import partitions,fit


def test_port_exchange_grammar_has_no_duplicates_and_keeps_all_bits():
    choices=list(partitions(7,5,1,1))
    assert len(choices)==72
    assert len({I for I,O in choices})==len(choices)
    assert all(set(I).isdisjoint(O)and sorted((*I,*O))==list(range(13))for I,O in choices)


def test_general_partition_has_exact_positive_auxiliary_control():
    bits=np.asarray([[w>>i&1 for i in range(4)]for w in (0,6,7,13)],dtype=np.int64)
    result,hits=fit(bits,3,(0,1,3),(2,),3)
    assert result['status']=='fixed_decoder_equations_exhausted'
    assert any(list(a)==[0,1,1,1]and list(b)==[0,1]for a,b,x in hits)
