from itertools import product

from compiler.ternary_shifted_series import _exposed_midpoint,_recycled_midpoint,_scalar_quadratic
from compiler.ternary_square_packet import balanced_carry_weights,check_midpoint_pairs,signed_square_packet


def test_packed_carry_covers_the_centered_interval():
    for r in range(1,15):
        w=balanced_carry_weights(r)
        assert len(w)==(2*r).bit_length()
        assert {sum(x*y for x,y in zip(v,w))-r for v in product((0,1),repeat=len(w))}==set(range(-r,r+1))


def test_four_trit_packet_reuses_one_carry_for_six_pairs():
    old_width=9
    coeff={i:1 if i%2==0 else -1 for i in range(1,old_width)}
    cell=signed_square_packet(old_width,0,0,coeff,4)
    assert cell['variables']==13 and cell['added']==4
    read_off,read=cell['readout']
    for a in (0,1):
        for args in product(((0,1),(1,0),(1-a,1-a)),repeat=4):
            values=[c-b for b,c in args]
            p=(2*a-1)*sum(values[i]*values[j] for i in range(4) for j in range(i+1,4))
            base=(a,*(v for bc in args for v in bc))
            found=False
            for state in product((0,1),repeat=cell['added']):
                row=base+state
                e=0
                for q,aliases in cell['atoms']:
                    word=sum((b+s*row[i])<<j for j,(i,b,s) in enumerate(aliases))
                    e+=_scalar_quadratic(q,len(aliases),word)
                assert e>=0
                if e==0:
                    found=True
                    square=read_off+sum(v*row[i] for i,v in read.items())
                    asserts=p-2*(square-(2*a-1)*sum(v*v for v in values))
                    assert asserts%3==0
            assert found


def test_leading_pair_count_survives_both_midpoint_constructions():
    for n,forms in ((11,_recycled_midpoint(11)),(12,_exposed_midpoint(12))):
        A,D=map(dict,forms)
        rows=check_midpoint_pairs(n,A,D)
        assert sum(bool(c) for _,_,c in rows)==(20 if n==11 else 25)
        assert all(c==3**(n-1) for i,j,c in rows if i+j==n-1)
