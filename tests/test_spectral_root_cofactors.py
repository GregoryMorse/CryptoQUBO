from scripts.analyze_spectral_root_cofactors import classify_cofactors


def test_arithmetic_cofactor_classes_distinguish_majority_from_XOR_and_missing_roots():
    size=4;P=(0b1010,0b1100);mask=15
    inherited=P[0]|(P[0]<<size)
    parity=P[0]|((P[0]^mask)<<size)
    monotone=0|(P[0]<<size)
    incomparable=P[0]|(P[1]<<size)
    rows,counts=classify_cofactors(P,(inherited,parity,monotone,incomparable),size)
    assert [r['kind']for r in rows]==['inherited_parent_root','new_digit_XOR_parent_root',
        'one_MAJ_comparable_parent_roots','incomparable_parent_root_cofactors']
    assert sum(counts.values())==4


def test_majority_cofactors_are_recognized_modulo_affine_parent_terms():
    a,b=0b1010,0b1100;size=4;mask=15
    # MAJ(u,a,b) has AND/OR cofactors, neither a parent root nor a literal.
    child=(a&b)|((a|b)<<size)
    rows,_=classify_cofactors((a,b),(child,child^(a|(a<<size))),size)
    assert all(r['affine_quotient_lift']=='one_MAJ_new_digit_parent_roots_mod_affine'for r in rows)
    assert rows[0]['kind']=='neither_cofactor_in_parent_root_family'
    # A complemented derivative is represented by an explicit new-digit XOR.
    phased=(a&b)|(((a|b)^mask)<<size)
    rows,_=classify_cofactors((a,b),(phased,),size)
    assert rows[0]['quotient_witness']['new_digit_phase']==1
