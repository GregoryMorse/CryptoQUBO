import copy
import pytest
from compiler.affine_count_circuit import CountBuilder,expression,verify as verify_count
from compiler.affine_port_dyadic_lift import recognize
from compiler.affine_port_lift_certificate import attach
from compiler.majority_state_rechart import transform,recharted_lift,transport_proof,map_word
from compiler.certified_cell_gauge import gauged_lift,zero_word_gauge_choice
from compiler.certified_cell_program import coefficients,verify_leaf_program
from compiler.zero_chart_dyadic_lift import energy
from sat_qubo.shared_inverse_leaf import verify_shared_leaf_certificate,inverse_leaf_fingerprint,residues


def typed_source():
    b=CountBuilder(1);p=expression(0,[(0,1)])
    for _ in range(24):p=b.majority([p,p,p])
    parent=dict(modulus=4,target=1,variables=25,auxiliary_bits=0,
        coefficients=b.coefficients(),affine_count_dag=b.proof_program(),left_offset=1,right_offset=1,
        left_weights=[2]*25,right_weights=[2]*25)
    parent['verification']=verify_count(parent)
    return attach(parent,recognize(parent,seconds=2)['candidate'])


def test_complete_local_cube_has_exact_zero_bijection_and_no_negative_energy():
    b=CountBuilder(3);a,c,d=[expression(0,[(i,1)])for i in range(3)]
    m=b.majority([a,c,d]);b.majority([m,a,c])
    source=dict(modulus=8,target=1,variables=5,auxiliary_bits=0,left_offset=1,right_offset=1,
        left_weights=[1]*5,right_weights=[1]*5,coefficients=b.coefficients(),affine_count_dag=b.proof_program())
    point=transform(source,3,0);oldzeros={w for w in range(32)if not energy(source['coefficients'],5,w)}
    newzeros={w for w in range(32)if not energy(point['coefficients'],5,w)}
    assert all(energy(point['coefficients'],5,w)>=0 for w in range(32))
    assert {map_word(source,3,0,w)for w in oldzeros}==newzeros
    for w in newzeros:
        old=map_word(source,3,0,w);assert old in oldzeros
        assert residues(point,[w>>i&1 for i in range(5)])==residues(source,[old>>i&1 for i in range(5)])


def test_Boolean_cell_using_changed_axis_is_explicitly_rejected():
    source=typed_source();program=source['certified_cell_program']
    program['atoms'].append(dict(id='protected_test_cell',kind='Boolean_cell',coefficients=[1,0],ports=[expression(0,[(1,1)])]))
    source['coefficients']=coefficients(program)
    with pytest.raises(ValueError,match='Boolean-cell port nonphysical'):transform(source,1,0)


def test_large_portable_rechart_replays_both_readouts_and_ordered_complements():
    source=typed_source();source=gauged_lift(source,1)
    point=recharted_lift(source,1,0);point=gauged_lift(point,1)
    proof=verify_shared_leaf_certificate(point)
    assert proof['unit_pairs']==4 and proof['majority_zero_bijection_replayed']
    assert proof['majority_converse_zero_soundness_by_defining_root']
    assert len(point['affine_port_lift']['post_transforms'])==2
    bad=copy.deepcopy(point);bad['affine_port_lift']['post_transforms'].reverse()
    # This symmetric fixture DOES commute because gate literals transform
    # along with the complement. Do not invent an obstruction from order.
    assert verify_shared_leaf_certificate(bad)['unit_pairs']==4
    bad=copy.deepcopy(point);bad['affine_port_lift']['post_transforms'][-1]['word']=2
    with pytest.raises(ValueError):verify_shared_leaf_certificate(bad)


@pytest.mark.parametrize('kind',['energy','readout','axis','unknown','oversize'])
def test_rechart_certificate_tampering_is_rejected(kind):
    point=recharted_lift(typed_source(),1,0);bad=copy.deepcopy(point)
    if kind=='energy':bad['coefficients'][0]+=1
    if kind=='readout':bad['left_offset']^=1
    if kind=='axis':bad['affine_port_lift']['post_transforms'][0]['axis']=0
    if kind=='unknown':bad['affine_port_lift']['post_transforms'][0]['kind']='oracle'
    if kind=='oversize':bad['affine_port_lift']['post_transforms']*=25
    with pytest.raises(ValueError):verify_shared_leaf_certificate(bad)


def test_zero_gauge_scoring_refuses_nonzero_census_words():
    point=typed_source()
    with pytest.raises(ValueError,match='nonzero word'):zero_word_gauge_choice(point,[1])
