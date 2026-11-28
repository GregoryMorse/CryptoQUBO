import numpy as np
from scripts.search_dyadic_terminal_relabelings import (
    canonical_relabelings,functional_geometry,chosen_field,repair_parents,quotient_selected,
)
from scripts.search_free_parent_semantic_cell import exact_audit


def test_complete_canonical_three_state_boolean_family():
    fields=canonical_relabelings()
    assert len(fields)==2795 and len(set(fields))==2795
    assert (170,204,240) in fields
    for a,b,c in fields:
        assert 0<=a<=b<=c<256 and not (a|b|c)&1 and a^b^c==150


def test_each_relabeling_preserves_every_prefix_parity_and_unit_pair():
    case=functional_geometry()
    for triple in canonical_relabelings():
        field,words,matrix=chosen_field(case,triple)
        assert np.array_equal(field.sum(axis=1)%2,case['labels'])
        assert len(set(map(int,words)))==256


def test_positive_source_integer_repair_and_quotient_local_audit():
    case=functional_geometry();field,_,matrix=chosen_field(case,(170,204,240))
    source=case['semantic']['known_coefficients']
    assert np.all(case['matrix']@np.asarray(source)>=case['threshold'])
    assert not np.any(matrix@np.asarray(source))
    repaired,audit=repair_parents(case,source)
    assert tuple(repaired)==tuple(source) and audit['covered_parent_rows']==256
    leaf,oracle,nodes=quotient_selected(case,field,repaired)
    assert leaf['variables']==23 and leaf['auxiliary_bits']==0
    assert exact_audit(oracle,oracle['known_coefficients'])['covered_parent_rows']==256
    assert len(nodes)==20
