import copy
import json
import pytest
from compiler.affine_count_circuit import CountBuilder,expression,verify as verify_count
from compiler.affine_port_dyadic_lift import recognize
from compiler.affine_port_lift_certificate import attach
from compiler.certified_cell_gauge import gauged_lift,best_zero_word_gauge
from sat_qubo.shared_inverse_leaf import verify_shared_leaf_certificate,compile_shared_inverse_leaf,inverse_leaf_fingerprint,residues


def source():
    b=CountBuilder(1);p=expression(0,[(0,1)])
    for _ in range(24):p=b.majority([p,p,p])
    parent=dict(modulus=4,target=1,variables=25,auxiliary_bits=0,
        coefficients=b.coefficients(),affine_count_dag=b.proof_program(),left_offset=1,right_offset=1,
        left_weights=[2]*25,right_weights=[2]*25)
    parent['verification']=verify_count(parent)
    return attach(parent,recognize(parent,seconds=2)['candidate'])


def test_gauge_transports_large_typed_energy_readouts_and_all_zeros(tmp_path):
    raw=source();old=verify_shared_leaf_certificate(raw)
    point=gauged_lift(raw,5);proof=verify_shared_leaf_certificate(point)
    assert set(proof['all_zero_words'])=={w^5 for w in old['all_zero_words']}
    assert proof['complete_zero_chart_transported_bijectively'] and proof['unit_pairs']==4
    path=tmp_path/'gauge.json';path.write_text(json.dumps(dict(format='cryptoqubo.shared-inverse-leaf-catalog.v1',entries=[point])))
    loaded=compile_shared_inverse_leaf(8,path=path)
    assert inverse_leaf_fingerprint(loaded)==inverse_leaf_fingerprint(point)
    for word in proof['all_zero_words']:
        assert residues(point,[(word>>i)&1 for i in range(26)])==residues(raw,[((word^5)>>i)&1 for i in range(26)])


def test_repeated_coordinate_gauges_compose_by_XOR_and_tampering_is_refused():
    raw=source();first=gauged_lift(raw,5);twice=gauged_lift(first,3);direct=gauged_lift(raw,6)
    assert inverse_leaf_fingerprint(twice)==inverse_leaf_fingerprint(direct)
    assert verify_shared_leaf_certificate(twice)['unit_pairs']==4
    bad=copy.deepcopy(first);bad['affine_port_lift']['coordinate_complement']^=1
    with pytest.raises(ValueError):verify_shared_leaf_certificate(bad)
    bad=copy.deepcopy(first);bad['affine_port_lift']['coordinate_complement']=1<<26
    with pytest.raises(ValueError,match='bounded typed coordinate'):verify_shared_leaf_certificate(bad)


def test_zero_word_lex_polish_keeps_both_decoders_and_reports_only_scoped_optimality():
    raw=source();point,report=best_zero_word_gauge(raw)
    assert report['zero_word_gauges_examined']==4
    assert not report['global_encoding_optimality_proved']
    assert point['verification']['unit_pairs']==4
    assert point['metrics']['maxQ']>=report['invariant_pair_coefficient_floor']
