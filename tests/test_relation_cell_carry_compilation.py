from pathlib import Path
import pytest
from compiler.conditional_six_cell_functions import ConditionalSixCellFunctions
from compiler.integer_safe_boolean_cells import extend_on_affine_forms
from scripts.search_sparse_care_relation_atoms import load_atlas
from scripts.compile_conditional_promoted_carry import audit_relation_cell_care


def test_facet_sum_carry_is_verified_from_coefficients_not_a_positivity_flag():
    atlas=load_atlas(Path('compiler/data/six_coordinate_facets.npz'));library=ConditionalSixCellFunctions(atlas,15)
    local=library.construct(8)['coefficients'];inputs=5;forms=[(0,tuple(int(i==j)for i in range(inputs)))for j in range(inputs)]
    bound=[(c,(*row,0))for c,row in forms]+[(0,(0,0,0,0,0,1))]
    q,weights=extend_on_affine_forms(local,bound)
    terms=[dict(kind='integer_safe_six_cell',input_forms=forms,output_axes=[0],local_coefficients=local)]
    parity=[(x,int(x==3))for x in range(4)]
    audit=audit_relation_cell_care(q,inputs,1,terms,parity)
    assert audit['global_integer_energy_lower_bound']==0 and audit['all_care_output_assignments_integer_checked']==8
    assert audit['zero_output_words_by_live_pattern']=={0:(0,),1:(0,),2:(0,),3:(1,)}
    bad=list(q);bad[-1]+=1
    with pytest.raises(ValueError,match='coefficientwise'):audit_relation_cell_care(bad,inputs,1,terms,parity)
    with pytest.raises(ValueError):audit_relation_cell_care(q,inputs,1,terms,[(x,1-p)for x,p in parity])
