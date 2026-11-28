from itertools import product
import numpy as np
from scripts.probe_popcount_cell_decomposition import cell_coefficients,enumerate_cells
from scripts.polish_streaming_fixed_leaf import features
from sat_qubo.shared_inverse_leaf import compile_shared_inverse_leaf
from sat_qubo.ternary_unit_chart import midpoint_unit81_leaf,UNIT81_MIDPOINT_PROGRAM,encode_unit81,canonical_unit81_state_bits,canonical_unit27_parent_leaf


def test_seven_literal_midpoint_cell_has_exact_three_four_root_set():
    n=7;B,F=features(range(1<<n),n)
    for mask in(0,7,13,63):
        negatives=tuple(mask>>i&1 for i in range(n))
        q=np.asarray(cell_coefficients(n,tuple(range(n)),negatives))
        E=F.astype(np.int64)@q
        counts=(B*(1-2*np.asarray(negatives))+np.asarray(negatives)).sum(axis=1)
        assert np.all(E>=0)
        assert np.array_equal(E==0,(counts==3)|(counts==4))
    assert max(map(abs,cell_coefficients(7,tuple(range(7)),(0,0,0,0,1,1,1))))==1


def test_unit81_requires_five_literal_midpoint_to_remove_known_six_ghosts():
    from tests.shared_inverse_ancestor_fixtures import ancestor81_Q2_10_variables
    from compiler.existential_literal_restriction import admissible_literals,restrict_literal
    from compiler.partial_alias_gauges import best_capped_gauge
    # This historical54-zero chart is the measured closure case. Later
    # encodings may intentionally permit MORE arithmetic-valid aliases.
    parent=ancestor81_Q2_10_variables()
    leaf=best_capped_gauge(restrict_literal(parent,admissible_literals(parent)[0]),cap=64)['candidate']
    assert leaf['variables']==9
    from sat_qubo.shared_inverse_leaf import verify_shared_leaf
    leaf['verification']=verify_shared_leaf(leaf)
    B,F=features(range(512),9);F=F.astype(np.int64)
    zeros=np.asarray(leaf['verification']['all_zero_words']);common=np.ones(512,bool)
    cells=enumerate_cells(B,zeros)
    for cell in cells:
        if len(cell['indices'])==3:common&=F@np.asarray(cell['coefficients'])==0
    extra=np.flatnonzero(common&~np.isin(np.arange(512),zeros))
    assert len(extra)==6
    x=(leaf['left_offset']+B.astype(np.int64)@np.asarray(leaf['left_weights']))%81
    y=(leaf['right_offset']+B.astype(np.int64)@np.asarray(leaf['right_weights']))%81
    assert set(map(int,(x[extra]*y[extra])%81))=={28}
    for cell in cells:
        if len(cell['indices'])==5:common&=F@np.asarray(cell['coefficients'])==0
    assert np.array_equal(np.flatnonzero(common),zeros)


def test_unit81_solver_free_midpoint_program_is_exact_and_keeps_extra_valid_aliases():
    leaf=midpoint_unit81_leaf();B,F=features(range(512),9)
    E=F.astype(np.int64)@np.asarray(leaf['coefficients'])
    explicit=np.zeros(512,dtype=np.int64)
    for ports,negations,weight in UNIT81_MIDPOINT_PROGRAM:
        count=(B[:,ports]*(1-2*np.asarray(negations))+np.asarray(negations)).sum(axis=1)
        d=len(ports)//2;term=weight*(count-d)*(count-d-1)//2
        assert np.all(term>=0);explicit+=term
    assert np.array_equal(E,explicit)
    assert np.count_nonzero(E==0)==72 and leaf['verification']['unit_pairs']==54
    assert leaf['metrics']['maxQ']==3 and leaf['metrics']['quadratic_terms']==18
    from sat_qubo.shared_inverse_leaf import shared_leaf_rank
    assert shared_leaf_rank(compile_shared_inverse_leaf(81))<=shared_leaf_rank(leaf)


def test_midpoint81_with_exact_binary_adapters_factors35_without_modular_aliases():
    from sat_qubo.shared_inverse_leaf import scaled_target,binary_binding_equations,residues
    canonical=midpoint_unit81_leaf();leaf=scaled_target(canonical,35)
    layout,equations=binary_binding_equations(leaf,3,3)
    assert ((1<<3)-1)**2<81
    factors=set();witnesses=0
    for word in canonical['verification']['all_zero_words']:
        bits=[word>>i&1 for i in range(9)];a,b=residues(leaf,bits)
        if not(2<=a<8 and 2<=b<8):continue
        assignment=[0]*len(equations[0][1]);assignment[:9]=bits
        for side,value in(('left',a),('right',b)):
            for i,port in enumerate(layout[side+'_factor']):assignment[port]=value>>i&1
            raw=leaf[side+'_offset']+sum(w*z for w,z in zip(leaf[side+'_weights'],bits))
            quotient=(raw-value)//81
            for i,port in enumerate(layout[side+'_quotient']):assignment[port]=quotient>>i&1
        assert all(c+sum(w*z for w,z in zip(weights,assignment))==0 for c,weights in equations)
        assert a*b==35
        factors.add((a,b));witnesses+=1
    assert factors=={(5,7),(7,5)} and witnesses>=2


def test_unit81_encoder_uses_only_trits_and_two_promised_MAJ5_states():
    from sat_qubo.shared_inverse_leaf import residues
    leaf=midpoint_unit81_leaf();words=set()
    for value in range(81):
        if value%3==0:continue
        bits=encode_unit81(value);words.add(bits)
        assert bits[7:]==canonical_unit81_state_bits(bits[:5])
        assert residues(leaf,bits)==(value,pow(value,-1,81))
        word=sum(b<<i for i,b in enumerate(bits))
        assert word in leaf['verification']['all_zero_words']
    assert len(words)==54 and leaf['promised_input_majority_circuit']['acyclic']


def test_canonical27_parent_is_retained_for_its_code_not_misranked_over_default():
    parent=canonical_unit27_parent_leaf();default=compile_shared_inverse_leaf(27)
    assert parent['variables']==default['variables']==5
    assert parent['metrics']['maxQ']==default['metrics']['maxQ']==1
    assert parent['metrics']['nnz']>default['metrics']['nnz']
    assert len(parent['verification']['all_zero_words'])==18
    assert len(default['verification']['all_zero_words'])==24
    core={w&31 for w in midpoint_unit81_leaf()['verification']['all_zero_words']}
    assert core==set(parent['verification']['all_zero_words'])


def test_promised_MAJ5_gates_have_Q2_cells_but_promise_cannot_be_omitted():
    from compiler.finite_relation_cells import FiniteRelationCellCatalog
    parent=canonical_unit27_parent_leaf();catalog=FiniteRelationCellCatalog()
    hz=hp=iz=ip=0
    for raw in parent['verification']['all_zero_words']:
        bits=[raw>>j&1 for j in range(5)];h,i=canonical_unit81_state_bits(bits)
        hz|=1<<(raw+(h<<5));hp|=1<<(raw+((1-h)<<5))
        other=sum(bits[j]<<k for k,j in enumerate((1,2,3,4)))+(h<<4)
        iz|=1<<(other+(i<<5));ip|=1<<(other+((1-i)<<5))
    for zero,positive in((hz,hp),(iz,ip)):
        cell=catalog.synthesize_partial(zero,positive,6)
        assert cell['status']=='verified'and cell['auxiliaries']==0 and cell['maxQ']<=2
    full=sum(1<<(w+((w.bit_count()>=3)<<5))for w in range(32))
    assert catalog.synthesize(full,6)['status']=='published-complete-catalog-infeasible'


def test_fixed_state_precision_obstruction_has_an_exact_independent_F3_witness():
    from sat_qubo.ternary_unit_chart import unit81_product_precision_certificate
    proof=unit81_product_precision_certificate();B=proof['matrix'];R=proof['left_inverse_mod3']
    for i in range(8):
        for j in range(8):assert sum(r*row[j]for r,row in zip(R[i],B))%3==int(i==j)
    a=proof['unique_affine_product_mod3'];target=proof['target_integer_product']
    assert all((sum(x*y for x,y in zip(row,a))-t)%3==0 for row,t in zip(B,target))
    defect=[((t-sum(x*y for x,y in zip(row,a)))//3)%3 for row,t in zip(B,target)]
    assert defect==proof['mod3_lift_defect']
    w=proof['left_null_witness_mod3']
    assert all(sum(v*row[j]for v,row in zip(w,B))%3==0 for j in range(8))
    assert sum(x*y for x,y in zip(w,defect))%3!=0
    assert proof['new_coordinates_or_different_radices_NOT_excluded']
