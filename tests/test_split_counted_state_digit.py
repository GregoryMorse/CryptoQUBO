from itertools import combinations,product
import numpy as np
import pytest
from scripts.split_counted_state_digit import split_state_case,lifted_Q2_face
import json
from pathlib import Path
from scripts.search_routed_copy_inverse_leaf import rows
from scripts.gray_half_cube_oracle import GrayHalfCubeOracle
from scripts.search_supported_offset_inverse_leaf import support_columns
from sat_qubo.shared_inverse_leaf import restrict_coefficients


@pytest.mark.parametrize('axis',[8,18])
def test_one_counted_split_has_exact_COPY_contraction_and_no_hidden_aux(axis):
    case=split_state_case(axis);base=case['original_offset_case'];n=case['width']
    assert n==31 and len(case['seed'])==497
    assert case['unpinned_case']['left_active']==21 and case['offset_one_ports']==(29,30)
    assert all(a or b for a,b in zip(case['left_weights'],case['right_weights']))
    mapping=case['state_split']['mapping'];clone=case['state_split']['clone']
    aliases=[None]*n
    for i,j in enumerate(mapping):aliases[j]=(i,0,1)
    aliases[clone]=(axis,0,1)
    assert restrict_coefficients(case['seed'],tuple(aliases),30)==tuple(base['seed'])
    expanded=restrict_coefficients(base['seed'],tuple((j,0,1) for j in mapping),n)
    difference=[int(a)-int(b) for a,b in zip(case['seed'],expanded)]
    expected=[0]*len(difference);expected[axis]=expected[clone]=1
    expected[n+list(combinations(range(n),2)).index(tuple(sorted((axis,clone))))]=-2
    assert difference==expected
    _,F,b=rows(case,case['selected']);assert not np.any(b) and not np.any(F.astype(np.int64)@np.asarray(case['seed']))
    with pytest.raises(ValueError):GrayHalfCubeOracle(case)
    oracle=GrayHalfCubeOracle(case,maximum_width=31)
    assert max(len(oracle.lb),len(oracle.rb))==65536
    assert oracle.batch*len(oracle.lb)<=262144
    assert len(support_columns(case,'full',frontier=True))==497
    proof=json.loads((Path(__file__).resolve().parents[1]/'research_results/compact_campaign_20261001/round419/two_hop4096.json').read_text())
    face=lifted_Q2_face(case,proof)
    assert face['rhs']==4 and face['weighted_coefficient_l1']==2
    assert len(face['fixed_coefficients'])==2 and all(v==2 for i,v in face['fixed_coefficients'])
    assert len(face['tight_words'])==4


@pytest.mark.parametrize('axes,dual_norm', [((18,18),3),((8,18),4)])
def test_two_extra_counted_digits_use_COPY_cells_without_false_saturation(axes,dual_norm):
    case=split_state_case(axes);base=case['original_offset_case'];mapping=case['state_split']['mapping']
    assert case['width']==32 and len(case['seed'])==529 and case['offset_one_ports']==(30,31)
    assert case['unpinned_case']['left_active']==22
    assert all(a or b for a,b in zip(case['left_weights'],case['right_weights']))
    aliases=[None]*32
    for i,j in enumerate(mapping):aliases[j]=(i,0,1)
    for a,clone in zip(case['state_split']['axes'],case['state_split']['clones']):aliases[clone]=(a,0,1)
    assert restrict_coefficients(case['seed'],tuple(aliases),30)==tuple(base['seed'])
    oracle=GrayHalfCubeOracle(case,maximum_width=32)
    assert len(oracle.lb)==len(oracle.rb)==65536 and oracle.batch*len(oracle.lb)<=262144
    proof=json.loads((Path(__file__).resolve().parents[1]/'research_results/compact_campaign_20261001/round419/two_hop4096.json').read_text())
    face=lifted_Q2_face(case,proof)
    assert face['rhs']==4 and face['weighted_coefficient_l1']==dual_norm
    assert not face['exact_saturated_face'] and not face['fixed_coefficients'] and not face['tight_words']
    assert len(face['inequality_words'])==4
    expanded=restrict_coefficients(base['seed'],tuple((j,0,1) for j in mapping),32)
    expected=[0]*529;pairs=list(combinations(range(32),2))
    for ports in case['state_split']['copy_cells']:
        for i in ports:expected[i]+=1
        factor=2 if len(ports)==2 else 1
        for pair in combinations(sorted(ports),2):expected[32+pairs.index(pair)]-=factor
        for bits in product((0,1),repeat=len(ports)):
            value=sum(bits)-factor*sum(a*b for a,b in combinations(bits,2))
            assert value>=0 and (value==0)==(len(set(bits))==1)
    assert [int(a)-int(b) for a,b in zip(case['seed'],expanded)]==expected


@pytest.mark.parametrize('digit',[1,128])
def test_alternative_split_weights_preserve_the_same_COPY_teacher_and_seed(digit):
    default=split_state_case(18)
    case=split_state_case(18,source=default['source'],digit_weights=(digit,))
    assert case['seed']==default['seed'] and case['selected']==default['selected']
    assert case['left_weights'][20]==digit
    assert (case['left_weights'][18]+digit)%4096==case['original_offset_case']['left_weights'][18]
    _,F,b=rows(case,case['selected'])
    assert not np.any(b) and not np.any(F.astype(np.int64)@np.asarray(case['seed']))
    assert all(a or c for a,c in zip(case['left_weights'],case['right_weights']))
