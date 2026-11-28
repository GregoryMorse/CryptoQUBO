from pathlib import Path
import json
import numpy as np
import pytest
from sat_qubo.shared_inverse_leaf import compile_shared_inverse_leaf,verify_shared_leaf
from scripts.probe_dyadic_projected_top_pair_lift import project_words,projected_control
from scripts.probe_dyadic_repeated_input_lift import make_case,required,decoder,accept,repeated_digit_carry_effect


@pytest.mark.parametrize('d',[0,1])
def test_repeated_input_arithmetic_matches_full_semantic_words(d):
    c=make_case(compile_shared_inverse_leaf(512),d)
    g=c['g'];full=c['case']['full']['g']
    reduced_words=project_words(full['words'],c['case']['active'])
    lookup={int(word):i for i,word in enumerate(g['words'])}
    locations=np.asarray([lookup[int(word)] for word in reduced_words])
    assert np.array_equal(g['words'][locations],reduced_words)
    for phase in ((0,)*(g['old']+1),(1,)*(g['old']+1),
                  tuple(int(i==6) for i in range(g['old']+1))):
        leaf=decoder(c,phase)
        bits=((full['words'][:,None] >> np.arange(full['core'],dtype=np.uint64))&1).astype(np.int64)
        x=leaf['left_offset']+bits @ np.asarray(leaf['left_weights'][:-1])
        y=leaf['right_offset']+bits @ np.asarray(leaf['right_weights'][:-1])
        assert np.array_equal(((x*y-1)%1024!=0).astype(np.int8),required(c,phase)[locations])
    assert not leaf['binary_input_preserved']
    assert leaf['input_decoder_repeated_digit']
    assert leaf['variables']==14


def test_both_digit_high_lifts_are_distinct():
    parent=compile_shared_inverse_leaf(512)
    a,b=make_case(parent,0),make_case(parent,1)
    assert np.count_nonzero(a['transition']^b['transition'])==len(a['transition'])//2
    assert a['additions']==((960,64),)
    assert b['additions']==((448,64),)


def test_existing_two_state_positive_control_passes_new_acceptor(tmp_path):
    parent=compile_shared_inverse_leaf(512)
    c=make_case(parent,control=True)
    q,phase,selected=projected_control(c['case'],parent,tmp_path/'control.json')
    leaf=accept(c,phase,np.asarray(q,dtype=float),selected)
    assert leaf is not None
    assert leaf['variables']==15
    # The seed is deliberately ungauged; the independently scored literal
    # complement gauge lowers its maxQ from3 to2.
    assert leaf['metrics']['maxQ']<=3
    assert verify_shared_leaf(leaf)['all_zero_words']


def test_false_zero_polynomial_never_becomes_a_certificate():
    c=make_case(compile_shared_inverse_leaf(512))
    g=c['g'];phase=(0,)*(g['old']+1)
    assert accept(c,phase,np.zeros(g['matrix'].shape[1]),np.arange(2)) is None


def test_every_preserved_parent_supports_exact_repeated_digit_projection():
    root=Path(__file__).resolve().parents[1]
    rows=json.loads((root/'research_results/compact_campaign_20261001/round264/parent512_portfolio.json').read_text())['representatives']
    for row in rows:
        for d in (0,1):
            c=make_case(row['certificate'],d)
            assert len(c['groups'])==64


def test_uniform_two_low_bit_carry_rule_at_all_small_widths_and_4096_bits():
    for r in range(7,14):
        m=1<<r
        for y in range(1,m,2):
            x=pow(y,-1,m)
            for d in (0,1):
                assert repeated_digit_carry_effect(x,y,r,d)==(((y>>1)^(y>>2)^d)&1)
    # Pure integer arithmetic, not an exponential truth table at RSA widths.
    for r in (64,128,1024,2048,4096):
        m=1<<r
        for y in (3,5,7,97,(1<<(r-1))+111,m-1):
            for d in (0,1):
                repeated_digit_carry_effect(pow(y,-1,m),y,r,d)


def test_uniform_carry_rule_rejects_noninverse_or_wrong_width():
    with pytest.raises(ValueError):repeated_digit_carry_effect(3,3,8)
    with pytest.raises(ValueError):repeated_digit_carry_effect(3,43,6)
