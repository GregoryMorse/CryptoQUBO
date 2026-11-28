from pathlib import Path
from compiler.conditional_six_cell_functions import canonical_input_domain,ConditionalSixCellFunctions,synthesize_five_input_function
from scripts.search_sparse_care_relation_atoms import load_atlas,hydrate
import numpy as np


def transformed_domain(mask,perm,phase):
    return sum(1<<sum(((x>>perm[j]&1)^phase[j])<<j for j in range(5))for x in range(32)if mask>>x&1)


def test_input_domain_canonicalization_maps_every_pattern_exactly():
    majority=sum(1<<x for x in range(32)if(x>>3&1)==int((x&7).bit_count()>=2))
    canonical,p,f=canonical_input_domain(majority)
    assert transformed_domain(majority,p,f)==canonical
    changed=transformed_domain(majority,(4,2,0,3,1),(1,0,1,0,1))
    can2,p2,f2=canonical_input_domain(changed)
    assert can2==canonical and transformed_domain(changed,p2,f2)==canonical


def test_complete_two_input_function_control_excludes_only_xor_and_xnor():
    atlas=load_atlas(Path('compiler/data/six_coordinate_facets.npz'));library=ConditionalSixCellFunctions(atlas,15)
    assert library.feasible_count==14 and set(library.function_ids())==set(range(16))-{6,9}
    for function in library.function_ids():
        result=library.construct(function)
        data=dict(feature_groups=[dict(patterns=list(range(4)))],atoms=[dict(kind='compiled_six_cell',feature=0,
            output_axes=[0],**result)])
        atoms,F=hydrate(data,atlas)
        assert all(atoms[0].local_zero_masks[x]==1<<(function>>x&1)for x in range(4))


def test_bitset_function_library_matches_direct_facet_zero_closure():
    atlas=load_atlas(Path('compiler/data/six_coordinate_facets.npz'));zeros=atlas['zero_masks'];care=15
    library=ConditionalSixCellFunctions(atlas,care)
    for function in range(16):
        graph=sum(1<<(x+((function>>x&1)<<5))for x in range(4));bad=sum(1<<(x+((1-(function>>x&1))<<5))for x in range(4))
        keep=(zeros&np.uint64(graph))==np.uint64(graph)
        closure=int(np.bitwise_and.reduce(zeros[keep],initial=np.uint64((1<<64)-1)))
        assert bool(library.functions>>function&1)==(not closure&bad)


def test_fixed_function_closure_avoids_enumerating_the_function_universe():
    atlas=load_atlas(Path('compiler/data/six_coordinate_facets.npz'))
    for function in range(16):
        cell=synthesize_five_input_function(atlas,15,function)
        assert (cell is not None)==(function not in(6,9))
    truth=sum(1<<x for x in range(32)if(x&7).bit_count()>=2)
    assert synthesize_five_input_function(atlas,(1<<32)-1,truth)['all64Boolean_energies_verified']
