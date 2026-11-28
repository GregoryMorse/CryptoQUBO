from itertools import product
from scripts.probe_affine_root_product_carry import affine_and_penalty, literal, small_sum
from sat_qubo.modular_qubo import qubo_energy


def test_affine_AND_polynomial_matches_exact_integer_substitution_not_global_boolean_inputs():
    for first,second in (((-1,(2,-1,1)),(0,(1,1,-1))),((0,(1,0,0)),(1,(0,-1,0)))):
        q=affine_and_penalty(first,second,3,4)
        for bits in product((0,1),repeat=4):
            u=first[0]+sum(a*b for a,b in zip(first[1],bits))
            v=second[0]+sum(a*b for a,b in zip(second[1],bits))
            z=bits[3]
            assert qubo_energy(q,bits)==u*v-2*(u+v)*z+3*z
            if u in (0,1) and v in (0,1):
                assert qubo_energy(q,bits)>=0
                assert (qubo_energy(q,bits)==0)==(z==u*v)
    # Root inputs can leave their Boolean domain. A parent-domain repair
    # is necessary; the substituted polynomial must not claim positivity.
    q=affine_and_penalty((0,(2,0)),(0,(0,1)),2,3)
    assert qubo_energy(q,(1,0,1))<0


def test_literal_complement_is_exact_affine_integer_identity():
    form=(-2,(1,-1,3))
    for bits in product((-1,0,1,2),repeat=3):
        other=literal(form,1)
        assert other[0]+sum(a*b for a,b in zip(other[1],bits))==1-form[0]-sum(a*b for a,b in zip(form[1],bits))


def test_finite_XOR_search_recovers_exact_one_two_three_four_identities():
    bank={1<<i:dict(cost=i,index=i) for i in range(4)}
    for count in range(1,5):
        target=(1<<count)-1
        cells,proof=small_sum(bank,target,maximum=4,shortlist=4)
        assert cells is not None
        value=0
        for cell in cells:
            value^=1<<cell['index']
        assert value==target and len(cells)==count
    assert small_sum(bank,16,maximum=2)[0] is None


def test_affine_majority_penalty_is_exact_and_boolean_graph_only_on_care():
    from scripts.probe_affine_root_majority_carry import affine_majority_penalty
    forms=((-1,(2,-1,1)),(0,(1,1,-1)),(1,(-1,0,0)))
    q=affine_majority_penalty(forms,3,4)
    for bits in product((0,1),repeat=4):
        values=[c+sum(a*b for a,b in zip(row,bits)) for c,row in forms]
        a,b,c=values;y=bits[3]
        assert qubo_energy(q,bits)==a*b+a*c+b*c-2*y*(a+b+c)+3*y
        if all(v in (0,1) for v in values):
            assert qubo_energy(q,bits)>=0
            assert (qubo_energy(q,bits)==0)==(y==int(sum(values)>=2))


def test_fingerprint_is_XOR_linear_and_phase_recovery_minimizes_activated_ports():
    from scripts.probe_affine_root_majority_carry import fingerprint,minimum_activation_phase
    masks=(0b10110010,0b11100001,0b01101101,0b10010011)
    for a in range(32):
        for b in range(32):
            assert fingerprint(a^b,masks)==fingerprint(a,masks)^fingerprint(b,masks)
    g=dict(words=tuple(range(8)),columns=(0b10101010,0b11001100,0b11110000))
    base=dict(width=2,left_weights=(0,2))
    phase=minimum_activation_phase(base,g,g['columns'][0]^g['columns'][1])
    assert phase==(0,1,1,0)
    g['columns']=(g['columns'][1],g['columns'][1],g['columns'][2])
    assert minimum_activation_phase(base,g,g['columns'][0])==(0,0,1,0)


def test_old_pivot_literals_survive_root_pool_transport_even_with_zero_domain_polynomials():
    from scripts.probe_affine_root_product_carry import transport_root_pool
    from scripts.decompose_verified_root_cells import inverse_expressions,transfer_root
    derivation=dict(pivots=(0,1),forms=((0,(1,1,-1)),(0,(1,0,0))),
                    kept_old_axes=(2,0,1),retired_axes=())
    forms=transport_root_pool([],3,derivation)
    inverse=inverse_expressions(3,derivation)
    for j in range(3):
        original=(0,tuple(int(i==j) for i in range(3)))
        assert transfer_root(original,inverse) in forms
        assert original in forms
    assert any(sum(bool(a) for a in row)>1 for _,row in forms)


def test_full_fingerprint_synthesizer_recovers_one_and_two_majority_controls(monkeypatch,tmp_path):
    import scripts.probe_affine_root_majority_carry as module
    from scripts.derive_dyadic_quadratic_gate_lift import BinarySpan
    from pathlib import Path
    source_file=Path(__file__)
    for count in (3,4):
        words=tuple(range(1<<count))
        columns=tuple(sum((w>>i&1)<<w for w in words) for i in range(count))
        first=(columns[0]&columns[1])^(columns[0]&columns[2])^(columns[1]&columns[2])
        second=(columns[0]&columns[1])^(columns[0]&columns[3])^(columns[1]&columns[3]) if count==4 else 0
        roots=[(0,tuple(int(i==j) for i in range(count))) for j in range(count)]
        base=dict(width=count-1,modulus=128,left_weights=(2,)*(count-1),right_weights=(4,)*(count-1),
                  independent_active_cube_audit=dict(status='test_fixture_not_arithmetic_certificate'))
        g=dict(words=words,columns=columns,carry=first^second,modulus=256,
               span=BinarySpan(((1<<len(words))-1,*columns)))
        monkeypatch.setattr(module,'prepare_inputs',lambda *args:({},base,g,roots,columns))
        result=module.run(source_file,source_file,source_file,tmp_path/f'fixture{count}.json',seconds=10,and_shortlist=0)
        assert result['status']=='exact_affine_root_gate_carry_identity'
        assert len(result['cells'])==count-2
        assert all(kind=='majority' for kind,forms in result['cells'])
        assert result['root_input_auxiliary_states_added']==0
