import struct
import numpy as np
import pytest
from scripts.search_weighted_four_cell_exchange import control_problem,reconstruct_program,write_worker_input


def test_four_cells_replace_five_even_when_no_individual_output_does():
    q,cost,seed=control_problem()
    chosen=reconstruct_program(q,cost,seed,31,[8,9,10,11])
    assert chosen==[5,6,7,8,9,10,11]
    assert int(cost[chosen].sum())==7
    with pytest.raises(ValueError):reconstruct_program(q,cost,seed,15,[8,9,10,11])
    with pytest.raises(ValueError):reconstruct_program(q,cost,seed,31,[8,9,10,10])


def test_weighted_cancellation_is_accounted_not_naively_four_plus_retained():
    q,cost,seed=control_problem()
    # New coordinate5is also a retained old state,so it cancels from the code.
    q=np.vstack([q,np.asarray([[31,0,0,0],[1024,0,0,0],[1056,0,0,0]],dtype=np.uint64)])
    cost=np.append(cost,[1,1,1])
    assert reconstruct_program(q,cost,seed,31,[12,13,14,5])==[6,7,12,13,14]
    with pytest.raises(ValueError):reconstruct_program(q,cost,seed,31,[8,9,10,99])
    # Keep the actual positive control as a bound on all result accounting.
    assert len(reconstruct_program(q,cost,seed,31,[8,9,10,11]))==7


def test_native_input_is_explicit_little_endian_with_bounded_indices(tmp_path):
    q,cost,seed=control_problem();path=tmp_path/'control.bin'
    write_worker_input(path,q,cost,seed);raw=path.read_bytes()
    assert struct.unpack_from('<III',raw)==(0x51424a34,12,8)
    assert len(raw)==12+12*36+8*4
    assert struct.unpack_from('<4QI',raw,12)==(1,0,0,0,1)
    with pytest.raises(ValueError):write_worker_input(path,q.astype(np.int64),cost,seed)
    with pytest.raises(ValueError):write_worker_input(path,q,cost,[0]*8)
