import pytest
from compiler.arithmetic_unit_sections import paired_section
from compiler.inverse_witness_groups import census
from scripts.audit_partial_alias_candidate import scalar_energy


def source():
    # A bookkeeping control with an explicitly declared decoder-free test
    # wire. It is not a proposed zero-auxiliary catalog entry.
    return dict(modulus=5,target=1,variables=3,auxiliary_bits=1,left_offset=1,right_offset=1,
        left_weights=[1,2,0],right_weights=[2,1,0],coefficients=[0,1,1,0,0,-2,0],
        verification=dict(all_zero_words=[0,1,6,7]))


def test_arithmetic_sections_do_not_smuggle_a_zero_polynomial_certificate():
    p=source();groups=census(p)
    seed=paired_section(p,groups,'paired_low_weight')
    assert seed['arithmetic_only_NOT_a_QUBO']is True and 'coefficients'not in seed
    assert len(seed['mapped_source_zero_words'])==4
    balanced=paired_section(p,groups,'paired_balanced')
    assert any(scalar_energy(p['coefficients'],3,w)>0 for w in balanced['mapped_source_zero_words'])
    assert balanced['inherited_source_energy_zeros_required']is False


def test_verified_zero_section_is_a_separate_explicit_rule():
    p=source();seed=paired_section(p,census(p),'verified_zero_section')
    assert seed['mapped_source_zero_words']==p['verification']['all_zero_words']
    assert seed['inherited_source_energy_zeros_required']is True


def test_invalid_section_rule_or_transport_is_not_silently_accepted():
    p=source()
    with pytest.raises(ValueError):paired_section(p,census(p),'unknown')
    p['left_offset']=0
    with pytest.raises(ValueError):paired_section(p,dict(unit_labels=[],groups=[]),'paired_lex')
def test_arithmetic_only_paired_words_do_not_require_a_fake_QUBO_polynomial():
    from compiler.arithmetic_unit_sections import paired_words
    from compiler.inverse_witness_groups import census
    chart=dict(modulus=4,target=1,variables=2,auxiliary_bits=1,left_offset=1,right_offset=1,
               left_weights=[2,0],right_weights=[2,0],arithmetic_only_NOT_a_QUBO=True)
    for rule in('paired_lex','paired_low_weight','paired_balanced'):
        words=paired_words(chart,census(chart),rule)
        assert len(words)==2 and set(words)=={w^3 for w in words}
    assert 'coefficients'not in chart

