import itertools
import numpy as np
from scripts.search_ternary_shareable_alias_cell import code_valid,decoder_candidates,relation_table,verify


def test_every_alias_rule_is_a_complete_single_code_per_sign_and_trit():
    for mode in ('forward','reverse','signed_forward','signed_reverse'):
        for a,t in itertools.product((0,1),(-1,0,1)):
            codes=[(b,c) for b,c in itertools.product((0,1),repeat=2) if b+c-1==t and code_valid(a,b,c,mode)]
            assert len(codes)==1


def test_exhaustive_labels_and_cube_rows_are_consistent():
    for first,second in itertools.product(('forward','signed_forward'),repeat=2):
        labels,report=decoder_candidates(first,second)
        assert report['complete'] and report['affine_field_labels']==6561
        assert len(labels)==report['Boolean_residual_decoders']
        for decoder in labels[:8]:
            bits,matrix,valid=relation_table(decoder,first,second)
            assert bits.shape==(256,8) and matrix.shape==(256,37) and valid.sum()==18
            assert verify((0,)*37,decoder,first,second) is None


def test_signed_alias_selector_is_itself_nonnegative_quadratic():
    for a,b,c in itertools.product((0,1),repeat=3):
        energy=b-b*c+a*(c-b)
        assert energy==int(not code_valid(a,b,c,'signed_forward'))


def test_shared_aliases_depend_on_neither_other_trit_nor_other_outputs():
    for first,second in itertools.product(('forward','signed_forward','signed_reverse'),repeat=2):
        labels,_report=decoder_candidates(first,second)
        if not labels:continue
        bits,_matrix,valid=relation_table(labels[0],first,second)
        codes={}
        for row in bits[valid]:
            a,b,c,d,e,*_rest=map(int,row)
            key=(a,b+c-1)
            assert key not in codes or codes[key]==(b,c)
            codes[key]=(b,c)
