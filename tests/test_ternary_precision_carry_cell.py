from scripts.search_ternary_precision_carry_cell import carry_candidates,relation_table,verify,shared_zero_groups
from sat_qubo.ternary_radix_qubo import (ternary_alias_reuse_zero_bits,ternary_precision_carry_zero_bits,
    ternary_precision_carry_product_coefficients,TERNARY_PRECISION_CARRY_DECODER)


def test_exact_high_digit_census_and_shared_compatibility():
    labels,counts=carry_candidates(True)
    assert counts['complete_enumeration']
    assert counts['high_digit_labels_enumerated']==19683
    assert counts['old_zero_words']==22
    # The independent compatibility diagnostic refutes naive composition:
    # both cells separately cover18 trit groups but only50 of54 shared ones.
    assert counts['old_shared_input_groups_feasible']==50
    assert len(counts['exact_missing_shared_semantic_groups'])==4
    assert labels==[]
    assert len(labels)==counts['distinct_high_carry_truth_maps']
    for decoder in labels[:16]:
        bits,matrix,valid,groups=relation_table(decoder)
        assert bits.shape==(512,9) and matrix.shape==(512,46)
        assert len(groups)==18
        assert shared_zero_groups(list(valid.nonzero()[0]))==54


def test_local_census_is_not_more_restrictive_than_shared_census():
    _labels,local=carry_candidates(False)
    _shared,shared=carry_candidates(True)
    assert local['local_group_feasible_label_count']==shared['local_group_feasible_label_count']
    assert local['shared_group_feasible_label_count']>=shared['shared_group_feasible_label_count']


def test_shared_alias_support_is_a_global_requirement():
    old=ternary_alias_reuse_zero_bits()
    words=[sum(v<<i for i,v in enumerate(row)) for row in old]
    assert shared_zero_groups(words)==50
    assert shared_zero_groups([])==0


def test_false_zero_cell_cannot_be_promoted():
    labels,_counts=carry_candidates(True)
    if labels:
        assert verify((0,)*46,labels[0]) is None
        assert verify((0.0,)*46,labels[0]) is None


def test_solver_free_precision_carry_is_an_exact_integer_identity():
    zeros=ternary_precision_carry_zero_bits();q=ternary_precision_carry_product_coefficients()
    assert len(zeros)==22 and len(q)==46
    assert max(map(abs,q))==7 and sum(v!=0 for v in q)==33 and sum(map(abs,q))==92
    for row in zeros:
        a,b,c,d,e,mt,mu,z,h=row
        assert h==int(a+mt+mu>=2)
        assert (1-2*a)*(b+c-1)*(d+e-1)==1-2*a-c-e-mt-mu+z+3*h
        assert sum(v*x for v,x in zip(TERNARY_PRECISION_CARRY_DECODER[1:],row))+TERNARY_PRECISION_CARRY_DECODER[0]==(1-2*a)*(b+c-1)*(d+e-1)
    decoder=tuple(v%9 for v in TERNARY_PRECISION_CARRY_DECODER)
    assert verify(q,decoder,False) is not None
    assert verify(q,decoder,True) is None # real composition obstruction, not dropped silently


def test_every_allowed_shared_majority_chart_automorphism_is_scoped():
    from scripts.search_ternary_precision_carry_cell import existing_cell_composition_census
    rows=existing_cell_composition_census()
    assert len(rows)==32
    assert {row['shared_semantic_groups'] for row in rows}=={50}


def test_public_precision_carry_cell_matches_exact_compiler():
    import json
    from pathlib import Path
    cells=json.loads((Path(__file__).resolve().parents[1]/'sat_qubo/data/qubo_ternary_mixed_digit_cells.json').read_text())['entries']
    entries=[row for row in cells if row.get('decoder_exact_integer')]
    assert len(entries)==1
    row=entries[0]
    assert tuple(row['coefficients'])==ternary_precision_carry_product_coefficients()
    assert tuple(row['decoder_coefficients'])==TERNARY_PRECISION_CARRY_DECODER
    assert row['hidden_auxiliaries']==0 and row['verification']['assignments']==512
