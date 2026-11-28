import numpy as np
import pytest
from scripts.search_projected_native_relation_cells import distinguishing_clauses,dump_cnf
from scripts.embed_nonroot_relation_sat import merge_care_rows


def test_AND_bad_zero_output_requires_all_three_coordinates():
    good=np.asarray([[w>>i&1 for i in range(3)]for w in[0,1,2,7]])
    clauses=distinguishing_clauses(good,np.asarray([1,1,0]))
    assert clauses==[[1],[2],[3]]


def test_projection_alias_is_not_quadratic_infeasibility():
    good=np.asarray([[0,0],[1,1]])
    assert distinguishing_clauses(good,np.asarray([0,0]))==[[]]
    assert distinguishing_clauses(good,np.asarray([0,1]))==[[1],[2]]
    with pytest.raises(ValueError):distinguishing_clauses(np.asarray([[0,2]]),np.asarray([0,1]))


def test_cardinality_CNF_uses_its_nv_header_not_WeightedCNF_top(tmp_path):
    class CardinalityCNF:
        nv=3
        clauses=[[1],[-1,2]]
    path=tmp_path/'probe.cnf'
    assert len(dump_cnf(CardinalityCNF(),path))==64
    assert path.read_text().splitlines()==['p cnf 3 2','1 0','-1 2 0']


def test_resume_keeps_original_row_prefix_and_never_truncates_saved_constraints():
    assert merge_care_rows([3,1],[1,2,0],4,3)==[3,1,2]
    with pytest.raises(ValueError):merge_care_rows([0,1,2],[3],4,2)
    with pytest.raises(ValueError):merge_care_rows([4],[],4,10)
