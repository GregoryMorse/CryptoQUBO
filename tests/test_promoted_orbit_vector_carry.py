from dataclasses import replace
import pytest

from scripts.probe_promoted_orbit_vector_carry import local_parity_templates,audit_local_tile,CarryTile,weighted_sum
from scripts.derive_dyadic_quadratic_gate_lift import BinarySpan,_column


def test_all16_affine_parity_classes_have_actual_integer_maxQ2_two_output_tiles():
    templates=local_parity_templates()
    assert len(templates)==16
    for tile in templates.values():
        audit=audit_local_tile(tile)
        assert audit['functional_zero_graph_verified'] and audit['maxQ']<=2


def test_every_ternary_correction_is_affine_plus_two_certified_outputs():
    templates=local_parity_templates();cols=tuple(_column(w >> i & 1 for w in range(8)) for i in range(3))
    span=BinarySpan((255,*cols))
    for function in range(256):
        remainder,_=span.reduce(function);tile=templates[remainder]
        residual,affine=span.reduce(function^tile.column)
        assert not residual
        for word in range(8):
            value=(affine&1)
            for i in range(3):value^=((affine >> (i+1))&1)*((word >> i)&1)
            for output in tile.output_columns:value^=(output >> word)&1
            assert value==(function >> word)&1


def test_local_cell_proof_rejects_tampering():
    tile=next(t for rem,t in local_parity_templates().items() if rem)
    with pytest.raises(ValueError):audit_local_tile(replace(tile,local_coefficients=(0,)*16))
    with pytest.raises(ValueError):audit_local_tile(replace(tile,output_words=(0,)*8))


def test_reused_output_is_an_existing_port_but_original_relation_is_still_audited():
    tile=next(t for rem,t in local_parity_templates().items() if rem)
    reused=replace(tile,kind='reused_vector3x2',inputs=(0,1,2,3),output_columns=(tile.output_columns[1],))
    audit=audit_local_tile(reused)
    assert reused.cost==1 and audit['reused_existing_output_count']==1 and audit['assignments']==32
    with pytest.raises(ValueError):audit_local_tile(replace(reused,local_coefficients=(0,)*16))


def dummy(column,cost):
    return CarryTile('test',(0,1),(column,) if cost==1 else (column,0),(0,),())


@pytest.mark.parametrize('bank,target,cost',[
    ({1:dummy(1,1),2:dummy(2,1),3:dummy(3,2)},3,2),
    ({1:dummy(1,1),6:dummy(6,2)},7,3),
    ({3:dummy(3,2),12:dummy(12,2)},15,4),
    ({1:dummy(1,1),2:dummy(2,1),12:dummy(12,2)},15,4),
    ({1:dummy(1,1),2:dummy(2,1),4:dummy(4,1),8:dummy(8,1)},15,4)])
def test_macro_search_counts_outputs_not_tiles(bank,target,cost):
    tiles,decision=weighted_sum(target,bank)
    assert tiles is not None and sum(t.cost for t in tiles)==cost
    result=0
    for tile in tiles:result^=tile.column
    assert result==target
