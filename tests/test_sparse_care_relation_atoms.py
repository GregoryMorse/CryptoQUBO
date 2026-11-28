from pathlib import Path
from itertools import combinations
import numpy as np
from scripts.search_sparse_care_relation_atoms import load_atlas,hydrate,template_indices


def test_atlas_is_materialized_once_and_hydrated_masks_match_exact_energies():
    atlas=load_atlas(Path('compiler/data/six_coordinate_facets.npz'))
    assert all(isinstance(v,np.ndarray)for v in atlas.values())
    ids,available=template_indices(atlas,4)
    assert len(ids)==4 and available>3000
    data=dict(feature_groups=[dict(patterns=list(range(8)))],atoms=[dict(kind='published_six_cell',feature=0,
        output_axes=[0,1,2],cell_id=index)for index in ids])
    atoms,F=hydrate(data,atlas)
    for index,atom in zip(ids,atoms):
        q=[int(v)for v in atlas['coefficients'][index]]
        for word in range(64):
            bits=[word>>i&1 for i in range(6)]
            energy=q[-1]+sum(a*b for a,b in zip(q[:6],bits))+sum(a*bits[i]*bits[j]for(i,j),a in zip(combinations(range(6),2),q[6:-1]))
            assert (energy==0)==bool(atom.local_zero_masks[word&7]>>(word>>3)&1)
        assert all(atom.local_zero_masks)
    assert F.shape==(8,1)


def test_four_and_five_input_splits_match_all_literal_cell_energies():
    atlas=load_atlas(Path('compiler/data/six_coordinate_facets.npz'));index=22845;q=[int(v)for v in atlas['coefficients'][index]]
    for nin in(4,5):
        nout=6-nin;data=dict(feature_groups=[dict(patterns=list(range(1<<nin)))],
            atoms=[dict(kind='published_six_cell',feature=0,output_axes=list(range(nout)),cell_id=index)])
        atom=hydrate(data,atlas)[0][0]
        for word in range(64):
            bits=[word>>i&1 for i in range(6)]
            energy=q[-1]+sum(a*b for a,b in zip(q[:6],bits))+sum(a*bits[i]*bits[j]for(i,j),a in zip(combinations(range(6),2),q[6:-1]))
            assert (energy==0)==bool(atom.local_zero_masks[word&((1<<nin)-1)]>>(word>>nin)&1)
