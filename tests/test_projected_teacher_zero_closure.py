from copy import deepcopy
from pathlib import Path
import json
import numpy as np
import pytest
from scripts.filter_projected_teacher_zero_closure import inverse_mod,run,replay,PRIME
from scripts.prepare_hybrid_projected_carry import substitute_form,parity_preserving_output_bases,projection_rows
from scripts.synthesize_projected_rank_carry_cells import care_geometry
from scripts.verify_hybrid_output_basis_census import independent_moments
from scripts.derive_dyadic_quadratic_gate_lift import BinarySpan


def test_modular_inverse_is_a_proposal_tool_with_exact_product_check():
    A=np.asarray([[2,1],[3,2]],dtype=np.int64)
    assert np.array_equal(A@inverse_mod(A)%PRIME,np.eye(2,dtype=np.int64))
    with pytest.raises(ValueError,match='singular'):inverse_mod([[1,1],[1,1]])


def test_single_wrong_zero_is_exactly_excluded_and_tampering_is_rejected(tmp_path):
    data=dict(format='cryptoqubo.hybrid-projected-carry-proposals.v1',inputs=26,outputs=4,
        input_words=list(range(8)),variants=[dict(output_codes=[0]*7+[1])])
    source=tmp_path/'teacher.json';source.write_text(json.dumps(data))
    result=run(source,0,tmp_path/'proof.json',seconds=10)
    assert result['status']=='exact_fixed_collective_teacher_zero_closure_infeasible'
    assert replay(data,0,result['certificate'])['all_quadratic_moments_cancel_exactly']
    assert independent_moments(data,0,result['certificate'])==466
    corrupt=deepcopy(result['certificate']);corrupt['positive_wrong_weight']+=1
    with pytest.raises(ValueError,match='cancellation'):replay(data,0,corrupt)
    with pytest.raises(ValueError,match='moments'):independent_moments(data,0,corrupt)


def test_known_AND2_graph_with_unused_outputs_is_not_rejected(tmp_path):
    data=dict(format='cryptoqubo.hybrid-projected-carry-proposals.v1',inputs=26,outputs=4,
        input_words=list(range(4)),variants=[dict(output_codes=[0,0,0,1])])
    source=tmp_path/'teacher.json';source.write_text(json.dumps(data))
    result=run(source,0,tmp_path/'proof.json',seconds=10)
    assert result['status']=='zero_closure_inconclusive_NOT_feasible'
    assert result['wrong_words_tested']==32


def test_integer_affine_gate_inputs_are_transferred_without_changing_orientation():
    old=(1,(1,-1));expressions=((1,(-1,0)),(0,(1,1)))
    c,row=substitute_form(old,expressions)
    for x,y in((0,0),(0,1),(1,0),(1,1)):
        values=[a+sum(b*v for b,v in zip(r,(x,y)))for a,r in expressions]
        assert c+row[0]*x+row[1]*y==old[0]+sum(a*b for a,b in zip(old[1],values))


def test_all840_output_bases_include56_distinct_bases_per_even_kernel():
    from collections import Counter
    maps=parity_preserving_output_bases()
    assert len(maps)==840 and set(Counter(h for h,_ in maps).values())=={56}
    for h,rows in maps:
        outputs=[sum(((v&r).bit_count()&1)<<j for j,r in enumerate(rows))for v in range(32)]
        assert len(set(outputs))==16
        assert all((out.bit_count()^v.bit_count())%2==0 for v,out in enumerate(outputs))
    classes={(h,tuple(sorted(rows)))for h,rows in maps}
    for h in range(1,32):
        if h.bit_count()%2==0:assert(h,tuple(sorted(projection_rows(h))))in classes


def test_compact_shared_latents_reconstruct_exactly_the_materialized_teacher():
    rows=projection_rows(3);values=[0,31];codes=[sum(((v&r).bit_count()&1)<<i for i,r in enumerate(rows))for v in values]
    compact=dict(format='cryptoqubo.hybrid-projected-carry-proposals.v1',inputs=26,outputs=4,input_words=[0,1],
        latent_cases=[dict(latent_values=values,phase=[0]*27)],variants=[dict(latent_case_index=0,projection_rows=rows)])
    materialized=dict(compact,variants=[dict(output_codes=codes)])
    assert care_geometry(compact,0)[1:]==care_geometry(materialized,0)[1:]


def test_current_five_latent_functions_have_no_other_parent_affine_parity_escape():
    source=Path(__file__).resolve().parents[1]/'research_results/compact_campaign_20261001/round832/all_output_bases.json'
    data=json.loads(source.read_text());words=data['input_words'];values=data['latent_cases'][0]['latent_values']
    columns=tuple(sum((w>>i&1)<<j for j,w in enumerate(words))for i in range(data['inputs']))
    span=BinarySpan(((1<<len(words))-1,*columns))
    latent=tuple(sum((v>>i&1)<<j for j,v in enumerate(values))for i in range(5))
    relations=[]
    for mask in range(1,32):
        value=0
        for i,column in enumerate(latent):
            if mask>>i&1:value^=column
        if not span.reduce(value)[0]:relations.append(mask)
    assert len(set(values))==32 and not relations
