from itertools import product
from scripts.compile_pair_root_cover_cell import pair_cover,primitive_quality
from compiler.affine_root_qubo import adjacent_root_penalty


def test_pair_root_atom_exactly_sandwiches_z_between_AND_and_OR():
    for U,V,z in product((0,1),repeat=3):
        t=U+V-z;energy=t*(t-1)//2
        assert (energy==0)==(U*V<=z<=int(bool(U or V)))
        assert bool(pair_cover(U,V,z,1))==(U==V==z)


def test_fast_primitive_quality_matches_explicit_integer_polynomial():
    for c,row in((0,(1,1,0)),(2,(-1,2,3)),(-2,(0,0,1))):
        q=adjacent_root_penalty(c,(*row,-1))
        assert primitive_quality(c,row)==(max(map(abs,q)),sum(v!=0 for v in q),sum(map(abs,q)))
