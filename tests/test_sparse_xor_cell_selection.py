import itertools
from compiler.sparse_xor_cell_selection import coordinates


def test_original_columns_stay_sparse_and_all_combinations_reconstruct():
    basis=[0b101010001,0b111000010,0b010111100]
    values=[basis[0]^basis[1],*basis,basis[0]^basis[2],basis[1]^basis[2]]
    data=coordinates(values, basis[0]^basis[1]^basis[2],priorities=[1,0,0,0,1,1])
    assert data['rank']==3
    assert all(data['codes'][i].bit_count()==1 for i in (1,2,3))
    for size in range(len(values)+1):
        for indices in itertools.combinations(range(len(values)),size):
            original=0;encoded=0
            for i in indices:
                original^=values[i];encoded^=data['codes'][i]
            rebuilt=0
            for j,i in enumerate(data['basis_indices']):
                if encoded>>j&1:
                    rebuilt^=values[i]
            assert original==rebuilt
    assert coordinates([1,2],4) is None
