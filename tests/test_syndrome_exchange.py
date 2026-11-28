import itertools
import random
import time
import pytest
from compiler.sparse_xor_cell_selection import coordinates
from compiler.syndrome_exchange import improve,syndrome,exchange_three_for_two,collapse_window


def test_coupled_move_crosses_a_fundamental_circuit_local_minimum():
    values=[1,2,4,8,16,0b11001,0b11110];data=coordinates(values,7)
    initial=7
    # Each nontrivial fundamental circuit individually INCREASES cost.
    for i in (5,6):
        circuit=(1<<i)^values[i]
        assert (initial^circuit).bit_count()>initial.bit_count()
    move=exchange_three_for_two(data['codes'],initial,deadline=time.monotonic()+1)
    assert move['mask'] is not None and move['mask'].bit_count()==2
    assert syndrome(data['codes'],move['mask'])==data['target']
    result=improve(data,seconds=1,restarts=2)
    assert result['cells']==2 and result['coupled_moves']>=1


def test_random_exact_repairs_never_change_target_or_worsen_the_basis_upper_bound():
    rng=random.Random(1952)
    for _ in range(30):
        values=[1<<i for i in range(6)]
        values+=rng.sample([x for x in range(1,64) if x not in values],7)
        target=rng.randrange(64);data=coordinates(values,target)
        result=improve(data,seconds=.05,restarts=2,maximum_queries=10000)
        assert syndrome(data['codes'],sum(1<<i for i in result['selected']))==data['target']
        assert result['cells']<=result['basis_upper_bound']


def test_budget_and_false_basis_rejected():
    data=coordinates([1,2,3],3)
    with pytest.raises(ValueError):
        improve(data,seconds=100)
    data['basis_indices']=[2,1]
    with pytest.raises(ValueError,match='declared unit basis'):
        improve(data)


def test_three_majority_faces_of_a_tetrahedron_collapse_to_the_fourth():
    # MAJ(a,b,c) XOR MAJ(a,b,d) XOR MAJ(a,c,d) == MAJ(b,c,d)
    # on every four-input word, independent of any modular inverse chart.
    columns=[]
    for triple in itertools.combinations(range(4),3):
        columns.append(sum(int(sum(w>>i&1 for i in triple)>=2)<<w for w in range(16)))
    assert columns[0]^columns[1]^columns[2]==columns[3]
    move=collapse_window(columns,0b111,deadline=time.monotonic()+1)
    assert move['move']=='3_to_1' and move['mask']==0b1000
    assert syndrome(columns,move['mask'])==syndrome(columns,0b111)


def test_verified_warm_start_is_kept_or_improved_never_silently_reinterpreted():
    data=coordinates([1,2,4,3,5,6,7],7)
    result=improve(data,seconds=.2,restarts=1,initial_selection=[6])
    assert result['cells']==1 and result['selected']==[6]
    with pytest.raises(ValueError,match='exact syndrome'):
        improve(data,initial_selection=[0])
