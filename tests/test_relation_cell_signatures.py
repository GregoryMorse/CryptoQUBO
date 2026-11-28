import itertools
import time

import pytest

from scripts.probe_relation_cell_signatures import saturated_groups,census
from scripts.synthesize_grouped_relation_cells import sat_grouped_cell_cover


def covers(cells,chosen,universe,compact,valid,groups):
    full,alive = universe,compact
    for index in chosen:
        full &= cells[index][4]
        alive &= cells[index][3]
    return not (full & ~valid) and all(group & alive for group in groups)


def test_saturation_retains_exact_valid_mask_and_intersects_invalid_masks():
    cells = [('test',(),(),1,0b0011),('test',(),(),1,0b1010),('test',(),(),2,0b1100)]
    macros,members = saturated_groups(cells,3,15)
    assert macros[0][3:] == (1,0b0010)
    assert members == [[0,1],[2]]
    # These are synthetic masks; no claim each is itself a quadratic cell.
    valid,groups = 0b0110,[3]
    original_exists = any(covers(cells,s,15,3,valid,groups)
                          for n in range(4) for s in itertools.combinations(range(3),n))
    macro_exists = any(covers(macros,s,15,3,valid,groups)
                       for n in range(3) for s in itertools.combinations(range(2),n))
    assert original_exists == macro_exists


def test_native_sat_on_saturated_signatures_can_expand_to_an_exact_primitive_cover():
    pytest.importorskip('pysat.solvers')
    cells = [('test',(),(),1,0b0011),('test',(),(),1,0b1010)]
    macros,members = saturated_groups(cells,3,15)
    selected,report = sat_grouped_cell_cover(macros,0,15,3,0b0110,[3],4,time.monotonic()+2,10)
    assert selected == [0] and report['status'] == 'complete_exact_cell_cover'
    expanded = [i for macro in selected for i in members[macro]]
    assert expanded == [0,1] and covers(cells,expanded,15,3,0b0110,[3])
    assert len(expanded) > len(selected)  # Macro count is NOT primitive cost.


def test_signature_census_preserves_affine_offsets_and_allocates_no_full_cell_bitmaps():
    result = census(dict(status='radix_only',mode='product',modulus=3,target=1,
                        left_basis=(1,1),right_basis=(1,1),left_offset=1,right_offset=2),seconds=2)
    assert result['alphabet_enumeration_complete']
    assert result['semantic_groups'] == 2
    assert result['left_offset'] == 1 and result['right_offset'] == 2
    assert result['exact_valid_word_signatures'] <= result['group_compatible_specs']
    assert not result['full_cube_bitmaps_per_primitive_allocated']
