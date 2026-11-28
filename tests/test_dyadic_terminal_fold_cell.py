import json
from pathlib import Path
import numpy as np
import pytest
import time
from sat_qubo.dyadic_terminal_fold_qubo import (folded_bits,verify_cell,global_coefficients,
                                               compile_affine,compile_zero_offset,CELL_FILE)
from scripts.probe_dyadic_terminal_majority_fold import source_table
from scripts.probe_dyadic_terminal_row_completion import embed_global


def seed():
    return tuple(json.loads(CELL_FILE.read_text())['entries'][0]['coefficients'])


def test_independent_scalar_chart_and_embedding_agree():
    raw,states,fold=source_table(8)
    expected=np.column_stack((raw,states[:,:11],fold))
    actual=np.asarray([folded_bits(tuple(row)) for row in raw])
    assert np.array_equal(actual,expected)
    assert global_coefficients(seed())==embed_global(seed())


def test_full_sparse_oracle_and_odd_target_compilation():
    cell=seed();audit=verify_cell(cell)
    assert audit['assignments']==1<<20 and len(audit['zero_words'])==256 and audit['invalid_gap']>=1
    p,e=compile_affine(cell,37)
    assert p.modulus==4096 and e.n==34 and e.nsubs==0 and len(e.zero_witnesses)==2048
    p,e=compile_zero_offset(cell,37)
    assert e.n==36 and e.nsubs==0 and len(e.zero_witnesses)==2048
    assert len(p.left_basis)==24 and len(p.right_basis)==12
    assert max(map(abs,e.coefficients))==8


def test_tampered_cell_and_even_target_rejected():
    cell=seed()
    with pytest.raises(ValueError,match='oracle'):verify_cell((*cell[:-1],cell[-1]-1))
    with pytest.raises(ValueError,match='odd target'):compile_affine(cell,2)


def test_lazy_separator_accepts_exact_integer_seed_without_float_sentinel():
    from scripts.polish_dyadic_terminal_fold_cell import violations
    cell=seed();audit=verify_cell(cell)
    bad,minimum,complete=violations(cell,np.asarray(audit['zero_words'],dtype=np.uint64),time.monotonic()+20)
    assert complete and not bad and minimum>=1
