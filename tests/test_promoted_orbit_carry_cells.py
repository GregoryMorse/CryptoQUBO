from itertools import product
import pytest

from scripts.derive_dyadic_quadratic_gate_lift import Signal,BinarySpan,_column
from scripts.probe_promoted_orbit_carry_cells import promoted_geometry,direct_gate_bank,small_gate_sum,gate_coefficients
from scripts.search_counted_half_state_merges import contracted_case
from sat_qubo.modular_qubo import qubo_energy


def test_promoted_orbit_derivative_is_exact_for_every_odd_unit_not_a_fitted_pattern():
    for m in (128,256,512,1024,2048,4096):
        H=m//8
        for y in range(1,m,2):
            x=pow(y,-1,m)
            t0=((x*y-1)//m)&1;t1=(((x-H)*(y+H)-1)//m)&1
            assert t0^t1==((y >> 1)^(y >> 2))&1


def test_current_source_carry_rows_are_complete_and_gauge_quotient_is_exact():
    g=promoted_geometry(contracted_case())
    assert len(g['words'])==512 and len(g['columns'])==21
    assert g['derivative_identity_verified_on_all_parent_prefixes']
    bank,physical=direct_gate_bank(g['columns'],g['span'])
    assert physical==1540 and all(rem for rem in bank)
    # All input-literal gauges of AND/Maj differ only by affine terms.
    rows=8;mask=(1 << rows)-1
    cols=tuple(_column(w >> i & 1 for w in range(rows)) for i in range(3))
    span=BinarySpan((mask,*cols))
    for size in (2,3):
        remainders=set()
        for phase in product((0,1),repeat=size):
            c=[cols[i]^(mask if p else 0) for i,p in enumerate(phase)]
            value=c[0]&c[1] if size==2 else ((c[0]&c[1])|(c[0]&c[2])|(c[1]&c[2]))
            remainders.add(span.reduce(value)[0])
        assert len(remainders)==1


@pytest.mark.parametrize('size,kind',((2,'and'),(3,'majority')))
def test_each_emitted_gate_is_nonnegative_and_functional_on_its_entire_cube(size,kind):
    gate=Signal(kind,0,0,kind,tuple(range(size)),(0,)*size)
    q=gate_coefficients(gate,size,size+1)
    for bits in product((0,1),repeat=size+1):
        value=int(all(bits[:size])) if size==2 else int(sum(bits[:size])>=2)
        e=qubo_energy(q,bits)
        assert e>=0 and (e==0)==(bits[-1]==value)


@pytest.mark.parametrize('count',(0,1,2,3,4))
def test_exact_gate_sum_search_finds_smallest_required_cell_count(count):
    bank={1<<i:Signal(str(i),1<<i,0,'and',(0,1),(0,0)) for i in range(5)}
    cells,record=small_gate_sum((1<<count)-1,bank)
    assert cells is not None and len(cells)==count


def test_search_failure_is_not_global_leaf_unsat_and_memory_guard_is_explicit():
    bank={1:Signal('a',1,0,'and',(0,1),(0,0)),2:Signal('b',2,0,'and',(0,1),(0,0)),
          4:Signal('c',4,0,'and',(0,1),(0,0))}
    cells,r=small_gate_sum(16,bank,maximum_pairs=1)
    assert cells is None and r['status']=='pair_memory_guard'
    cells,r=small_gate_sum(16,bank,maximum_cells=2)
    assert cells is None and not r['global_leaf_UNSAT']
