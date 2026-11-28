from itertools import combinations
import time
from scripts.synthesize_symplectic_counter_carry import (
    inverse_binary,counter_plane,counter_subtractions,counter_penalty,count_truths)
from scripts.probe_carry_quadratic_rank import matrix_rows,matrix_code,rank,wedge
from sat_qubo.modular_qubo import qubo_energy


def test_binary_symplectic_inverse_and_rank_six_counter_clique():
    width=7;roots=[(0,tuple(int(i==j)for i in range(width)))for j in range(width)]
    plane=counter_plane(tuple(range(7)),roots,width);rows=matrix_rows(plane,width)
    assert rank(rows)==6
    hits=list(counter_subtractions(rows,roots,deadline=time.monotonic()+2))
    assert len(hits)==1 and set(hits[0][0])==set(range(7))and hits[0][1]==plane
    small=matrix_rows(counter_plane(tuple(range(6)),roots[:6],width),width)[:6]
    inverse=inverse_binary(small)
    assert inverse==small


def test_counter_penalty_has_exact_unique_count_outputs_on_all128inputs():
    forms=[(0,tuple(int(i==j)for i in range(7)))for j in range(7)]
    q=counter_penalty(forms,7,9)
    for word in range(1<<9):
        bits=tuple(word>>i&1 for i in range(9));energy=qubo_energy(q,bits)
        expected=((sum(bits[:7])>>1)&1,(sum(bits[:7])>>2)&1)
        assert energy>=0 and (energy==0)==(bits[7:]==expected)


def test_reused_high_bit_is_an_existing_input_not_an_unreported_new_state():
    forms=[(0,tuple(int(i==j)for i in range(8)))for j in range(7)]
    high=(0,tuple(int(i==7)for i in range(8)));q=counter_penalty(forms,8,9,high_form=high)
    for word in range(1<<9):
        bits=tuple(word>>i&1 for i in range(9));energy=qubo_energy(q,bits)
        assert energy>=0
        if bits[7]==(sum(bits[:7])>>2)&1:
            assert (energy==0)==(bits[8]==((sum(bits[:7])>>1)&1))
