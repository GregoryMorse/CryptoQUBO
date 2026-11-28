import itertools

import numpy as np

from scripts.probe_dyadic_terminal_majority_fold import source_table,threshold_rows,verify_threshold_obstruction,relation_geometry


def test_half_weight_fold_is_boolean_and_decoder_exact_at_every_input():
    raw,states,fold=source_table()
    assert len(raw)==2048 and set(map(int,fold))=={0,1}
    old=2048*(states[:,11]+states[:,12])+3072*states[:,8]
    new=2048*fold+1024*states[:,8]
    assert np.all((old-new)%4096==0)


def test_threshold_farkas_control_is_exact_and_not_just_numeric_status():
    bits=np.asarray(list(itertools.product((0,1),repeat=2)))
    rows=threshold_rows(bits,bits[:,0]^bits[:,1])
    proof=verify_threshold_obstruction(rows,(1,1,1,1))
    assert proof and proof['positive_rhs_sum']==4
    assert verify_threshold_obstruction(rows,(1,1,1,0)) is None
    assert verify_threshold_obstruction(rows,(0,0,0,0)) is None
    assert verify_threshold_obstruction(rows,(1,-1,1,1)) is None


def test_context_cell_geometry_contains_all256_input_cases_only():
    bits,matrix,valid,zeros=relation_geometry((1,5))
    assert bits.shape==(8192,13) and matrix.shape==(8192,92)
    assert valid.sum()==256 and len(set(map(int,zeros)))==256
