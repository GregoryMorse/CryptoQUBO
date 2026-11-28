from scripts.probe_promoted_orbit_vector_carry import CarryTile
from scripts.search_promoted_carry_branch_portfolio import four_scalar_portfolio


def tile(value):return CarryTile('test',(0,1),(value,),(0,),())


def test_all_distinct_four_cell_branches_are_retained_not_only_first_pair():
    bank={v:tile(v) for v in (1,2,4,8,16,19,32,35)}
    rows,report=four_scalar_portfolio(15,bank)
    assert len(rows)>1
    seen=set()
    for cells in rows:
        assert len(cells)==4
        value=0
        for cell in cells:value^=cell.column
        assert value==15
        key=tuple(sorted(cell.column for cell in cells));assert key not in seen;seen.add(key)
    assert report['portfolio_count']==len(rows)


def test_pair_and_branch_limits_are_real_not_claimed_exhaustive():
    bank={v:tile(v) for v in (1,2,4,8,16,19,32,35)}
    rows,report=four_scalar_portfolio(15,bank,limit=1)
    assert len(rows)==1 and report['status']=='portfolio_limit'
    rows,report=four_scalar_portfolio(15,bank,maximum_pairs=1)
    assert not rows and report['status']=='pair_memory_guard'
