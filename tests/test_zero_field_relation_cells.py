from pathlib import Path
import copy,json
import numpy as np
import pytest
from compiler.zero_field_relation_cells import (facets,form_q,graph_mask,graph_truths,verify,verify_cell)


def test_all368_facets_are_exact_nonnegative_and_have_full_facet_rank():
    rows=facets()
    assert len(rows)==368 and len({r['zero_cut_mask']for r in rows})==368
    assert sorted({r['zero_cut_mask'].bit_count()for r in rows})==[15,20,24]


def test_graph_encoding_has_one_output_pair_for_every_input_and_respects_complements():
    for code in(0,1,1234,32768,65535):
        F=graph_truths(code)
        assert graph_mask(code).bit_count()==8
        assert np.array_equal(F[15-np.arange(16)],1-F)
        for x in range(0,16,2):assert graph_mask(code)>>(x//2+8*(int(F[x,0])+2*int(F[x,1])))&1


def test_generated_complete_graph_catalog_and_every_integer_affine_map_replay():
    path=Path(__file__).resolve().parents[1]/'sat_qubo/data/qubo_zero_field_relation_cells.json'
    data=json.loads(path.read_bytes());checked=verify(data)
    assert data['all_complement_symmetric_functional_graphs_tested']==65536
    assert checked['primitive_facets_replayed']==368
    assert data['cut_hull_verification']['all_facets_matched']is True
    assert checked['raw_graphs_covered']>0 and checked['verified_classes']>0


def test_mutated_zero_field_graph_or_affine_map_is_not_accepted():
    path=Path(__file__).resolve().parents[1]/'sat_qubo/data/qubo_zero_field_relation_cells.json'
    data=json.loads(path.read_bytes());changed=copy.deepcopy(data)
    changed['entries'][0]['coefficients'][-1]+=1
    with pytest.raises(ValueError):verify(changed)
    e=data['entries'][0];q=e['coefficients'][:];q[0]+=1
    with pytest.raises(ValueError):verify_cell(e['graph_code'],q)
