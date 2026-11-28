from pathlib import Path
from itertools import combinations
import json
import numpy as np
from scripts.search_sparse_care_relation_atoms import load_atlas
from compiler.conditional_six_cell_functions import ConditionalSixCellFunctions


def feature_matrix(arity):
    B=np.asarray([[(word>>i)&1 for i in range(arity)]for word in range(1<<arity)],dtype=np.int64)
    return np.column_stack((B,*(B[:,i]*B[:,j]for i,j in combinations(range(arity),2)),np.ones(len(B),dtype=np.int64)))


def test_all_packaged_conditional_functions_and_input_face_certificates():
    data=json.loads(Path('compiler/data/conditioned_six_function_cells.json').read_text());atlas=load_atlas(Path('compiler/data/six_coordinate_facets.npz'))
    assert len(data['domains'])==8 and len(data['entries'])==2354
    F=feature_matrix(6);E=F@np.asarray([e['coefficients']for e in data['entries']],dtype=np.int64).T
    assert np.min(E)>=0
    groups={}
    for j,entry in enumerate(data['entries']):
        care=entry['domain_mask'];patterns=[x for x in range(32)if care>>x&1];function=entry['function']
        q=entry['coefficients']
        if entry['source_facet_ids']:
            expected=np.sum(atlas['coefficients'][entry['source_facet_ids']].astype(np.int64),axis=0)
            assert np.array_equal(np.asarray(q)*entry['source_facet_denominator'],expected)
        else:assert entry['explicit_polynomial_identity']and entry['output_can_be_fixed_or_directly_aliased']
        assert entry['counted_outputs']==1 and entry['extra_quadratization_auxiliaries']==0
        for i,x in enumerate(patterns):
            y=function>>i&1
            assert E[x+(y<<5),j]==0 and E[x+((1-y)<<5),j]>=1
        groups.setdefault(care,set()).add(function)
    F5=feature_matrix(5)
    for domain in data['domains']:
        mask=domain['domain_mask'];exposure=domain['exposing_input_quadratic'];energy=F5@np.asarray(exposure['coefficients'],dtype=np.int64)
        assert np.min(energy)>=0 and sum(1<<i for i,e in enumerate(energy)if e==0)==mask
        library=ConditionalSixCellFunctions(atlas,mask)
        assert groups[mask]==set(library.function_ids())
