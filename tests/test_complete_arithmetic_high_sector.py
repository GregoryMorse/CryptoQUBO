import numpy as np
import pytest
from scripts.search_any_high_sector_cell import any_sector_case
from scripts.search_high_sector_sat_lp import selector_master,checked_resume_conflicts


@pytest.mark.parametrize('exponent,rewrite,choices',[(10,'original',4),(11,'original',8),(11,'majority_pair',8)])
def test_all_arithmetic_fibres_and_no_teacher_pinning(exponent,rewrite,choices):
    case=any_sector_case(exponent,rewrite,'arithmetic');k=case['problem']['k']
    groups=case['groups'];valid=set(map(int,np.flatnonzero(case['valid'])))
    assert len(groups)==1<<k
    assert all(len(group)==choices for group in groups)
    assert set(row for group in groups for row in group)==valid
    assert sum(map(len,groups))==len(valid)
    for input_word,(group,old) in enumerate(zip(groups,case['teacher_groups'])):
        assert set(old)<set(group)
        assert all(row&((1<<k)-1)==input_word for row in group)
    assert selector_master(case)[2]!=selector_master(any_sector_case(exponent,rewrite))[2]


def test_complement_anchor_is_lossless_not_a_pinned_zero_state():
    case=any_sector_case(11,'majority_pair','arithmetic')
    variables,clauses,_=selector_master(case)
    width=case['bits'].shape[1]-2;double=3<<width
    for group in case['groups']:
        assert {row^double for row in group}==set(group)
    first=set(case['groups'][0]);anchor=clauses[-1]
    assert set(anchor)=={variables[row] for row in first if not row&(1<<width)}
    assert len(anchor)==4
    # Every section and its double-complement partner have opposite first
    # top-bit values; at least one passes this gauge. No low bits are fixed.
    for row in first:
        assert (variables[row] in anchor)!=(variables[row^double] in anchor)


def test_small_positive_control_survives_complete_fibres():
    case=any_sector_case(10,'original','arithmetic');q=case['parent']['coefficients']
    energy=case['integerF']@np.asarray(q,dtype=np.int64)
    assert np.all(energy>=(~case['valid']).astype(np.int64))
    assert all(any(energy[row]==0 for row in group) for group in case['groups'])


def test_old_exact_conflicts_transfer_without_old_symmetry_anchors():
    # Two complete integer certificates, not numerical solver output or a
    # dependency on untracked/private campaign directories. Each is replayed
    # against the exact finite cone before its clauses are transported.
    sources=[('original',dict(
        gap_rows=[33,2131,4063,4781,8259,8325,8713,10777,11899,14839],
        gap_weights=[3,3,2,3,1,3,2,1,4,4],
        zero_rows=[1,133,521,4749,1999,2065,10323,6813,12255,8225,8357,12775,9835,10421,6647,3707,15037],
        zero_weights=[1,-3,-3,-2,1,-1,-4,2,-3,-3,-1,-1,-1,1,-3,-3,-3],
        strict_integer_contradiction=26)),
        ('majority_pair',dict(
        gap_rows=[33,2097,4156,7639,7771,8193,8470,10389,11379,16383],
        gap_weights=[1,1,1,1,2,1,1,1,1,2],
        zero_rows=[1,2,8,2065,11347,4124,16351,8225,34,40,10421,8502,7671,7803],
        zero_weights=[-1,-1,1,-1,-1,-1,-2,-1,1,-1,-1,-1,-1,-2],
        strict_integer_contradiction=10))]
    for rewrite,ray in sources:
        old=any_sector_case(11,rewrite);old_variables,_,old_hash=selector_master(old)
        ray['learned_clause']=[-old_variables[row] for row in ray['zero_rows']]
        record=dict(exponent=11,low_rewrite=rewrite,family_sha256=old_hash,
            exact_Farkas_conflicts=[ray],scoped_infeasibility_independently_proved=False)
        case=any_sector_case(11,rewrite,'arithmetic')
        learned,mode=checked_resume_conflicts(case,record);variables=selector_master(case)[0]
        assert len(learned)==len(record['exact_Farkas_conflicts'])
        assert mode=='independently_replayed_Farkas_transfer_to_complete_arithmetic_fibres'
        assert all(ray['learned_clause']==[-variables[row] for row in ray['zero_rows']] for ray in learned)
        wrong=any_sector_case(11,'majority_pair' if rewrite=='original' else 'original','arithmetic')
        with pytest.raises(ValueError,match='coefficient cone'):
            checked_resume_conflicts(wrong,record)
