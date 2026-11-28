from itertools import combinations
import numpy as np
import pytest
from scripts.search_direct_carry_syndrome import parity_system,verify_selection
from scripts.carry_syndrome_cpsat_worker import isolated_package_paths
from scripts.derive_dyadic_quadratic_gate_lift import BinarySpan,_column


def test_exact_syndrome_coordinates_preserve_every_subset_not_only_one_form():
    values=(0b101101,0b011010,0b110111,0b111000,0b010101)
    target=values[1]^values[3]
    A,b,proof=parity_system(values,target)
    assert proof['target_in_span']and proof['exact_all_gate_coordinate_reconstruction_verified']
    for size in range(len(values)+1):
        for chosen in combinations(range(len(values)),size):
            v=0
            for i in chosen:v^=values[i]
            bits=np.asarray([int(i in chosen)for i in range(len(values))])
            assert bool(np.array_equal((A@bits)%2,b))==(v==target)
    verify_selection(values,target,(1,3),2)
    with pytest.raises(ValueError,match='full exact carry syndrome'):verify_selection(values,target,(0,),2)


def test_outside_span_is_reported_without_mistaking_projection_for_membership():
    _,_,proof=parity_system((3,5,6),8)
    assert not proof['target_in_span']and proof['target_remainder']


def test_repeated_or_out_of_range_selected_cells_are_rejected():
    with pytest.raises(ValueError,match='distinct gate'):verify_selection((3,5),0,(0,0),2)
    with pytest.raises(ValueError,match='distinct gate'):verify_selection((3,5),3,(2,),2)


def test_isolated_worker_does_not_import_optional_host_binary_extensions(tmp_path):
    paths=['/opt/python/lib/python3.12','/opt/python/lib/python3.12/lib-dynload',
        '/opt/python/lib/python3.12/site-packages','/usr/lib/python3/dist-packages']
    actual=isolated_package_paths(paths,tmp_path)
    assert actual==[str(tmp_path.resolve()),*paths[:2]]


def test_literal_phases_do_not_evade_the_complete_affine_quotient_gate_search():
    columns=tuple(_column(w>>i&1 for w in range(8))for i in range(3))
    mask=255;span=BinarySpan((mask,*columns));normal=(columns[0]&columns[1])^(columns[0]&columns[2])^(columns[1]&columns[2])
    for phases in range(8):
        a,b,c=tuple(v^(mask if phases>>i&1 else 0)for i,v in enumerate(columns))
        phased=(a&b)^(a&c)^(b&c)
        assert span.reduce(normal^phased)[0]==0
        assert span.reduce(normal^phased^mask)[0]==0
