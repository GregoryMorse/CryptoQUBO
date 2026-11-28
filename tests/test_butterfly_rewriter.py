import copy
import pytest
from compiler.affine_count_circuit import CountBuilder, expression, literal, verify
from compiler.butterfly_rewriter import apply, detect, contract, replay, program_for
from compiler.certified_cell_program import FORMAT, coefficients, restrict_atom
from compiler.majority_butterfly_cell import compile_rewrite
from sat_qubo.shared_inverse_leaf import complement_shared_leaf, inverse_leaf_fingerprint, verify_shared_leaf


def source(tiles=1, consumer=None, identified_boundary=False):
    builder = CountBuilder(7); all_roles = []
    a,b,c,d,t,u = [expression(0,[(i,1)]) for i in range(6)]
    if identified_boundary:
        c = a
    for j in range(tiles):
        start = builder.width
        e = builder.majority([literal(a,1),t,b])
        f = builder.majority([literal(u,1),literal(c,1),e])
        builder.majority([a,b,d]); builder.majority([a,literal(b,1),c])
        U = builder.majority([c,d,e]); V = builder.majority([a,b,f])
        all_roles.append(dict(zip(('a','b','c','d','t','u','e','f','p','q','U','V'),
            [0,1,0 if identified_boundary else 2,3,4,5,*range(start,start+6)])))
        if consumer is not None:
            builder.majority([U,V,d] if consumer == 'balanced' else [U,a,b])
    weights = [4]*builder.width; weights[0] = weights[1] = 2
    leaf = dict(modulus=8,target=1,variables=builder.width,auxiliary_bits=0,
        coefficients=builder.coefficients(),affine_count_dag=builder.proof_program(),
        left_offset=1,right_offset=1,left_weights=weights,right_weights=weights.copy())
    leaf['verification'] = verify(leaf)
    return leaf, all_roles


def projected(word, certificate, n):
    roles = certificate['roles']; U,V,B = (roles[k] for k in ('U','V','b'))
    z = ((word>>U[0]&1)^U[1]) + ((word>>V[0]&1)^V[1]) - ((word>>B[0]&1)^B[1])
    assert z in (0,1)
    keep = [i for i in range(n) if i not in (U[0],V[0])]
    return sum((word>>axis&1)<<j for j,axis in enumerate(keep)) | (z << len(keep))


def test_automatic_unsigned_detection_agrees_with_independent_reference():
    parent, roles = source(); matches = detect(parent)['matches']
    assert matches
    point = apply(parent, roles[0]); reference = compile_rewrite(parent, roles[0])
    assert inverse_leaf_fingerprint(point) == inverse_leaf_fingerprint(reference)
    assert replay(parent, point)
    assert verify_shared_leaf(point)['unit_pairs'] == 4
    assert any(apply(parent, r)['variables'] == parent['variables']-1 for r in matches)


def test_signed_ports_and_gauged_majorities_remain_visible_to_the_matcher():
    parent, roles = source(); n = parent['variables']; word = (1<<0)|(1<<4)|(1<<7)|(1<<11)
    aliases = [literal(expression(0,[(i,1)]), word>>i&1) for i in range(n)]
    gauged = complement_shared_leaf(parent, word)
    ir = program_for(parent)
    gauged['certified_cell_program'] = dict(format=FORMAT,variables=n,
        atoms=[restrict_atom(a, aliases) for a in ir['atoms']])
    assert coefficients(gauged['certified_cell_program']) == list(gauged['coefficients'])
    signed = {name:(axis,word>>axis&1) for name,axis in roles[0].items()}
    point = apply(gauged, signed)
    old = apply(parent, roles[0]); keep = [i for i in range(n) if i not in (roles[0]['U'],roles[0]['V'])]
    expected = complement_shared_leaf(old, sum((word>>axis&1)<<j for j,axis in enumerate(keep)))
    assert inverse_leaf_fingerprint(point) == inverse_leaf_fingerprint(expected)
    assert detect(gauged)['matches']
    assert verify_shared_leaf(point)['unit_pairs'] == 4


def test_repeated_contraction_after_non_count_cell_preserves_exact_zero_graph():
    parent, _ = source(tiles=2); report = contract(parent, seconds=10)
    assert len(report['records']) >= 2 and report['final_variables'] <= parent['variables']-2
    words = set(parent['verification']['all_zero_words'])
    for row in report['records']:
        assert replay(row['parent'],row['candidate'])
        words = {projected(w,row['candidate']['rewrite_certificate'],row['parent']['variables']) for w in words}
    audit = verify_shared_leaf(report['final_candidate'])
    assert words == set(audit['all_zero_words']) and audit['unit_pairs'] == 4


def test_asymmetric_consumers_and_tampered_ir_are_rejected():
    parent, roles = source(consumer='unbalanced')
    with pytest.raises(ValueError,match='quadratic-twin'):
        apply(parent, roles[0])
    parent, roles = source(); point = apply(parent, roles[0])
    bad = copy.deepcopy(point); bad['coefficients'][0] += 1
    with pytest.raises(ValueError):
        replay(parent,bad)


def test_identified_retained_ports_are_valid_boolean_restrictions_of_the_tile():
    parent, roles = source(identified_boundary=True)
    assert roles[0]['a'] == roles[0]['c']
    point = apply(parent,roles[0])
    assert replay(parent,point)
    matches = detect(parent)['matches']
    assert matches and any(len({p[0] for p in r.values()})<12 for r in matches)
    mapped = {projected(w,point['rewrite_certificate'],parent['variables'])
              for w in parent['verification']['all_zero_words']}
    audit = verify_shared_leaf(point)
    assert mapped == set(audit['all_zero_words']) and audit['unit_pairs']==4
    bad = dict(roles[0],a=roles[0]['U'])
    with pytest.raises(ValueError,match='alias retained'):
        apply(parent,bad)
    bad = copy.deepcopy(point); bad['certified_cell_program']['atoms'][-1]['coefficients'][0] += 1
    with pytest.raises(ValueError):
        replay(parent,bad)
