import itertools
import pytest
import numpy as np

from sat_qubo.ternary_radix_qubo import direct_power_three_affine_unit_product_qubo,ternary_majority_program
from sat_qubo.modular_qubo import qubo_energy
from scripts.polish_streaming_fixed_leaf import features
from scripts.verify_affine_streaming_leaf import verify_affine_leaf
from scripts.probe_centered_prime_square_labels import affine_solutions,hensel_lifts
from scripts.audit_dyadic_affine_pair_lift import binary_solve_with_trace,audit,legacy_record


def test_balanced_signed_square_identity_is_integer_exact_not_only_congruence():
    for a,b,c in itertools.product((0,1),repeat=3):
        s=1-2*a;t=b+c-1;majority=int(a+b+c>=2)
        assert s*t*t==1-2*a-b-c+2*majority


def test_two_balanced_ternary_digits_have_the_exact_mod3_four_majority_identity():
    for a,b,c,d,e in itertools.product((0,1),repeat=5):
        states=sum(int(a+v+w>=2) for v in (b,c) for w in (d,e))
        assert ((1-2*a)*(b+c-1)*(d+e-1)-(1+a-b-c-d-e+states))%3==0


@pytest.mark.parametrize('exponent,variables,zeros,units,cap',[(2,6,8,6,2),(3,11,32,18,3),(4,19,128,54,3)])
def test_finite_compiler_counts_and_all_required_semantics(exponent,variables,zeros,units,cap):
    problem,encoding=direct_power_three_affine_unit_product_qubo(exponent)
    assert problem.n==variables and encoding.nsubs==0
    assert max(map(abs,encoding.coefficients))==cap
    assert len(encoding.zero_witnesses)==zeros
    assert len({w[0] for w in encoding.zero_witnesses})==units
    assert all(problem.is_valid(bits) and qubo_energy(encoding.coefficients,bits)==0
               for _semantic,bits,_aux in encoding.zero_witnesses)


@pytest.mark.parametrize('exponent',[2,3])
def test_full_cube_independent_small_ternary_verification(exponent):
    problem,encoding=direct_power_three_affine_unit_product_qubo(exponent)
    record=dict(status='sat',modulus=problem.modulus,target=1,left_offset=problem.left_offset,
        right_offset=problem.right_offset,left_basis=problem.left_basis,right_basis=problem.right_basis,
        coefficients=encoding.coefficients,auxiliary_bits=0)
    audit_result=verify_affine_leaf(record)
    assert audit_result['minimum_invalid_energy']==1
    assert audit_result['zero_states']==len(encoding.zero_witnesses)


def test_all_19_variable_coefficients_equal_the_nonnegative_tile_sum():
    problem,encoding=direct_power_three_affine_unit_product_qubo(4);raw=7
    words=[0,*[1<<i for i in range(problem.n)],
           *[(1<<i)|(1<<j) for i in range(problem.n) for j in range(i+1,problem.n)]]
    bits,matrix=features(words,problem.n)
    expected=[]
    nodes=((0,1,2),(0,1,3),(raw,raw+1,raw+4),(raw,raw+2,raw+3),(0,2,4))
    for row in bits:
        energy=sum((int(row[i])-int(row[raw+i]))**2 for i in range(raw))
        for index,inputs in enumerate(nodes):
            s=sum(int(row[i]) for i in inputs);z=int(row[2*raw+index])
            energy+=(s-2*z)*(s-2*z-1)//2
        expected.append(energy)
    assert np.array_equal(matrix@np.asarray(encoding.coefficients),expected)


@pytest.mark.parametrize('target',[1,2,5,26,80])
def test_target_scaling_includes_the_affine_right_offset(target):
    problem,encoding=direct_power_three_affine_unit_product_qubo(4,target)
    assert all(problem.is_valid(bits) for _semantic,bits,_aux in encoding.zero_witnesses)
    for _semantic,bits,_aux in encoding.zero_witnesses:
        assert problem.residues(bits)[0]*problem.residues(bits)[1]%81==target%81


def test_finite_scope_and_nonunit_targets_are_explicitly_rejected():
    with pytest.raises(ValueError,match='finite verified'):direct_power_three_affine_unit_product_qubo(6)
    with pytest.raises(ValueError,match='unit'):direct_power_three_affine_unit_product_qubo(3,3)


def test_field_solution_enumerates_free_zero_and_nonzero_digits():
    matrix=np.array([[1,1]],dtype=np.int64);solutions=list(affine_solutions(matrix,np.array([0]),3))
    assert {tuple(x) for x in solutions}=={(0,0),(1,2),(2,1)}


def test_binary_solver_reports_a_reproducible_original_row_contradiction():
    solution,indices=binary_solve_with_trace([1,2,3],[0,0,1],2)
    assert solution is None and set(indices)=={0,1,2}
    solution,indices=binary_solve_with_trace([1,2,3],[1,0,1],2)
    assert solution==1 and indices is None


def test_dyadic_lift_has_a_positive_base_and_exact_four_row_width6_obstruction():
    assert audit(legacy_record(4))['status']=='sat'
    result=audit(legacy_record(64))
    assert result['status']=='exact_no_affine_equal_high_port_lift'
    assert len(result['contradiction_rows'])==4


def test_mixed_digit_multioutput_integer_control():
    from scripts.search_ternary_mixed_digit_cell import four_majority_control
    cell = four_majority_control()
    assert cell['verification']['assignments'] == 512
    assert len(cell['verification']['all_zero_words']) == 32
    assert cell['verification']['minimum_zero_aliases_per_input'] == 1
    assert cell['hidden_auxiliaries'] == 0


def test_mixed_digit_any_groups_are_not_all_alias_zero_constraints():
    from scripts.search_ternary_mixed_digit_cell import cell_table
    _, _, valid, groups = cell_table('product', 0)
    assert int(valid.sum()) == 72
    assert len(groups) == 32
    assert sorted(set(map(len, groups))) == [2, 3]


def test_mixed_digit_integer_oracle_rejects_invalid_zero_states():
    from scripts.search_ternary_mixed_digit_cell import cell_table, verify_integer_cell
    _, matrix, _, _ = cell_table('majority_residual', 0)
    assert verify_integer_cell([0] * matrix.shape[1], 'majority_residual', 0) is None


def test_compact_mixed_ternary_cell_is_independently_integer_verified():
    from sat_qubo.ternary_radix_qubo import TERNARY_MIXED_DIGIT_PRODUCT_CELL,ternary_mixed_digit_product_outputs
    from scripts.search_ternary_mixed_digit_cell import verify_integer_cell
    cell=verify_integer_cell(TERNARY_MIXED_DIGIT_PRODUCT_CELL,'product',0)
    assert cell['max_abs_coefficient']==6
    assert len(cell['verification']['all_zero_words'])==32
    assert len(ternary_mixed_digit_product_outputs())==32


@pytest.mark.parametrize('target',[1,2])
def test_compact_ternary81_compiler_covers_all_units_without_hidden_auxiliaries(target):
    from sat_qubo.ternary_radix_qubo import direct_ternary81_compact_affine_unit_product_qubo
    problem,encoding=direct_ternary81_compact_affine_unit_product_qubo(target)
    assert problem.n==18 and encoding.nsubs==0
    assert max(map(abs,encoding.coefficients))==6
    assert len(encoding.zero_witnesses)==128
    assert len({w[0] for w in encoding.zero_witnesses})==54
    assert all(problem.is_valid(bits) and qubo_energy(encoding.coefficients,bits)==0
               for _,bits,_ in encoding.zero_witnesses)


def test_two_port_singleton_alias_farkas_proof_is_exact_and_detects_tampering():
    from scripts.search_ternary_mixed_digit_cell import verify_forced_zero_farkas
    proof=dict(inequality_weights=[(0,2),(7,2),(25,2),(97,2)],
        forced_zero_weights=[(96,-1),(1,-3),(6,-1),(103,-1),(24,-1),(121,-1),(126,1),(31,-1)],
        positive_rhs=8)
    assert verify_forced_zero_farkas(proof,'product',2,2)
    assert not verify_forced_zero_farkas(dict(proof,positive_rhs=7),'product',2,2)


def test_alias_reuse_cell_covers_trit_semantics_not_all_redundant_raw_codes():
    from sat_qubo.ternary_radix_qubo import TERNARY_ALIAS_REUSE_CELL,ternary_alias_reuse_zero_bits
    from scripts.search_ternary_alias_reuse_cell import verify_alias_cell
    zeros=ternary_alias_reuse_zero_bits()
    assert len(zeros)==22 and len({word[:5] for word in zeros})<32
    semantic={(a,b+c-1,d+e-1) for a,b,c,d,e,*_ in zeros}
    assert len(semantic)==18
    assert verify_alias_cell(TERNARY_ALIAS_REUSE_CELL,2,(1,1,0,2,0,2,2,2)) is not None
    assert verify_alias_cell((0,)*37,2,(1,1,0,2,0,2,2,2)) is None


@pytest.mark.parametrize('target',[1,2,5,80])
def test_alias_ternary81_compiler_smaller_chart_preserves_every_unit_pair(target):
    from sat_qubo.ternary_radix_qubo import direct_ternary81_alias_affine_unit_product_qubo
    problem,encoding=direct_ternary81_alias_affine_unit_product_qubo(target)
    assert problem.n==17 and encoding.nsubs==0
    assert max(map(abs,encoding.coefficients))==5
    assert len(encoding.zero_witnesses)==88
    assert len({w[0] for w in encoding.zero_witnesses})==54
    assert all(problem.is_valid(bits) and qubo_energy(encoding.coefficients,bits)==0
               for _,bits,_ in encoding.zero_witnesses)
    assert all(problem.left_basis) and all(problem.right_basis)


def test_alias_ternary81_compiler_rejects_nonunit_target():
    from sat_qubo.ternary_radix_qubo import direct_ternary81_alias_affine_unit_product_qubo
    with pytest.raises(ValueError,match='unit'):direct_ternary81_alias_affine_unit_product_qubo(3)


def test_boolean_gauge_batch_rank_equals_every_exact_small_polynomial():
    from scripts.polish_affine_leaf_boolean_gauge import polish,gauge_record
    from scripts.polish_streaming_fixed_leaf import score
    problem,encoding=direct_power_three_affine_unit_product_qubo(2)
    source=dict(status='sat',modulus=9,target=1,auxiliary_bits=0,
        left_offset=problem.left_offset,left_basis=problem.left_basis,
        right_offset=problem.right_offset,right_basis=problem.right_basis,coefficients=encoding.coefficients)
    result=polish(source,batch=7)
    expected=min((*score(gauge_record(source,mask)['coefficients']),mask) for mask in range(64))
    selected=result['certificates'][0]
    assert (*selected['objective_rank'],selected['source_complement_mask'])==expected
    assert result['masks_enumerated']==64


def test_alias_cell_precision_audit_distinguishes_mod3_and_exact_product():
    from scripts.audit_ternary_alias_decoder_precision import audit
    result=audit()
    assert result['mod3_decoder_count']>0
    assert result['rational_feature_rank']<=result['rational_augmented_rank']
    assert all(len(decoder)==9 for decoder in result['mod9_decoders'])


@pytest.mark.parametrize('exponent,variables,mask_constant',[(2,6,0),(3,11,2),(4,19,2)])
def test_finite_ternary_q2_gauge_moves_all_decoders_with_broken_copy_mask(exponent,variables,mask_constant):
    from sat_qubo.ternary_radix_qubo import direct_power_three_affine_unit_product_qubo_q2
    problem,encoding=direct_power_three_affine_unit_product_qubo_q2(exponent,2)
    assert problem.n==variables and encoding.nsubs==0
    assert max(map(abs,encoding.coefficients))==2 and encoding.coefficients[-1]==mask_constant
    assert all(problem.is_valid(word) and qubo_energy(encoding.coefficients,word)==0
               for _,word,_ in encoding.zero_witnesses)


@pytest.mark.parametrize('exponent,variables',[(2,8),(3,13),(4,21)])
def test_finite_ternary_q2_full_residue_wrapper_exposes_only_genuine_ports(exponent,variables):
    from sat_qubo.ternary_radix_qubo import direct_power_three_wrapped_affine_unit_product_qubo_q2
    problem,encoding=direct_power_three_wrapped_affine_unit_product_qubo_q2(exponent,2)
    assert problem.n==variables and encoding.nsubs==0 and max(map(abs,encoding.coefficients))==2
    assert all(problem.is_valid(word) and qubo_energy(encoding.coefficients,word)==0
               for _,word,_ in encoding.zero_witnesses)


def test_higher_precision_alias_labels_are_complete_and_cover_semantics_before_solving():
    from scripts.search_ternary_alias_mod9_cell import decoder_candidates,relation_table
    decoders,enumeration=decoder_candidates()
    assert enumeration['enumeration_complete'] and enumeration['mod9_group_feasible']==len(decoders)==656
    assert enumeration['without_new_port_mod3_group_feasible']==0
    for decoder in decoders:
        matrix,valid,groups=relation_table(decoder)
        assert matrix.shape==(256,37) and len(groups)==18 and all(groups)
        assert all(valid[word] for group in groups for word in group)


def test_higher_precision_alias_integer_oracle_rejects_forged_or_float_coefficients():
    from scripts.search_ternary_alias_mod9_cell import decoder_candidates,verify_cell
    decoder=decoder_candidates()[0][0]
    assert verify_cell((0,)*37,decoder) is None
    assert verify_cell((0.5,)*37,decoder) is None
