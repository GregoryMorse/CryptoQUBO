from itertools import combinations
from scripts.derive_dyadic_quadratic_gate_lift import BinarySpan,_column
from scripts.probe_promoted_orbit_nested_carry import physical_tile,nested_two_cells


def test_affine_carry_needs_no_emitted_state_and_is_not_misreported_as_failure():
    cols=(12,10);span=BinarySpan((15,*cols))
    tiles,decision=nested_two_cells(cols,span,0,rows=4)
    assert tiles==[] and decision['emitted_outputs']==0


def test_two_level_target_is_found_and_both_outputs_are_counted():
    rows=32;cols=tuple(_column(w >> i & 1 for w in range(rows)) for i in range(5))
    span=BinarySpan(((1 << rows)-1,*cols))
    inner=physical_tile('majority',(0,1,2),(0,0,0),cols,rows)
    outer=physical_tile('majority',(5,3,4),(0,0,0),(*cols,inner.column),rows)
    target=span.reduce(inner.column^outer.column)[0]
    tiles,decision=nested_two_cells(cols,span,target,rows=rows)
    assert tiles and sum(t.cost for t in tiles)==2
    assert span.reduce(target^tiles[0].column^tiles[1].column)[0]==0


def test_fast_outer_coset_formula_equals_all_literal_truth_tables():
    rows=16;cols=tuple(_column(w >> i & 1 for w in range(rows)) for i in range(4))
    span=BinarySpan(((1 << rows)-1,*cols))
    inner=physical_tile('majority',(0,1,2),(0,1,0),cols,rows);h=inner.column;r=span.reduce(h)[0]
    products=[span.reduce(h&c)[0] for c in cols]
    for i,j in combinations(range(4),2):
        expected=products[i]^products[j]^span.reduce(cols[i]&cols[j])[0]
        for phase in ((0,0,0),(0,1,0),(1,0,0),(1,1,0),(0,1,1),(1,1,1)):
            out=physical_tile('majority',(4,i,j),phase,(*cols,h),rows)
            assert span.reduce(out.column)[0]==expected^((phase[1]^phase[2])*r)
