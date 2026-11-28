import numpy as np
import pytest
from scripts.search_projected_offset_fibers import projected_geometry,complete_child_contexts
from scripts.search_offset_routed_inverse_leaf import offset_geometry
from scripts.search_offset_fiber_any_inverse import arithmetic_fibers
from scripts.search_routed_copy_inverse_leaf import rows,HalfCubeOracle
from sat_qubo.modular_qubo import _covered_residues


@pytest.mark.parametrize('count,expected',[(1,12),(2,50),(3,64)])
def test_complete_child_census_is_explicit_and_checked(count,expected):
    base=offset_geometry(1024);contexts=complete_child_contexts(base,count)
    assert len(contexts)==expected
    axes,context=contexts[0];case=projected_geometry(1024,axes,context,base['source'])
    groups=arithmetic_fibers(case);assert len(groups)==64
    assert case['width']+6==26-count
    assert case['width']==base['width']-count
    old=case['unpinned_case'];na=old['left_active']
    left=(old['left_offset'],*old['left_weights'][:na],*((-w)%1024 for w in old['free_right_weights']))
    assert _covered_residues(1024,left)==frozenset(range(1024))


@pytest.mark.parametrize('context',[0,(1<<5)+(1<<8)+(1<<10)])
def test_deletion_with_affine_absorption_preserves_exact_source_slice(context):
    base=offset_geometry(1024);axes=(5,8,10);case=projected_geometry(1024,axes,context,base['source'])
    bad,audit=HalfCubeOracle(case).scan(case['seed'],exact=True)
    assert not bad and audit['assignments']==1<<17
    kept=tuple(i for i in range(base['width']) if i not in axes)
    sample=np.random.default_rng(context+400).integers(0,1<<case['width'],size=256,dtype=np.uint64)
    original=[context+sum(((int(w)>>j)&1)<<i for j,i in enumerate(kept)) for w in sample]
    _,F,bounds=rows(case,sample);_,G,old_bounds=rows(base,original)
    assert np.array_equal(F.astype(np.int64)@np.asarray(case['seed']),G.astype(np.int64)@np.asarray(base['seed']))
    assert np.array_equal(bounds,old_bounds)
    assert len(arithmetic_fibers(case))==64


def test_projection_invalid_axes_context_and_budget_fail_closed():
    for axes,context in [((0,0),0),((18,),0),((5,),1),((5,),-1),((5.,),0),((1,2,3,4),0)]:
        with pytest.raises(ValueError):projected_geometry(1024,axes,context)
    with pytest.raises(ValueError):complete_child_contexts(offset_geometry(1024),4)
