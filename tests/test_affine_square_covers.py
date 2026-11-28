from scripts.enumerate_affine_square_covers import enumerate_covers,rotate


def test_literal_complement_normalizes_arbitrary_affine_decoders():
    m=13;basis=[11,9,3];offset=7;raw={offset}
    for w in basis:raw|={(v+w)%m for v in tuple(raw)}
    normal=[]
    for w in basis:
        if w>m//2:offset=(offset+w)%m;w=m-w
        normal.append(w)
    after={offset}
    for w in normal:after|={(v+w)%m for v in tuple(after)}
    assert raw==after


def test_small_cover_census_and_modular_rotation():
    assert rotate((1<<0)|(1<<4),2,5)==(1<<2)|(1<<1)
    r=enumerate_covers(5,2)
    assert r['full_affine_nonzero_output_cover_space_enumerated']and r['affine_covers']
