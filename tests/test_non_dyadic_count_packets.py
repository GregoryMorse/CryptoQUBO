from itertools import product
import pytest
from compiler.non_dyadic_count_packets import (zero_codes,packet,three_count_bridge,
    three_count_adjacent_packet,three_count_middle_signature)


def test_all_two_output_weights_have_safe_parity_even_when_codes_are_nonunique():
    for weights in product(range(2, 9), repeat=2):
        for S in range(-2, sum(weights)+4):
            codes = zero_codes(S, weights)
            assert len({code.bit_count() & 1 for code in codes}) <= 1
            for code in range(4):
                residual = S-weights[0]*(code & 1)-weights[1]*(code >> 1)
                value = residual*(residual-1)//2
                assert value >= 0 and ((value == 0) == (code in codes))


@pytest.mark.parametrize('weights', [(2, 3), (3, 3)])
def test_scalar_and_packed_output_and_domain_match_every_small_count(weights):
    packed = [0]*5
    expected, invalid = 0, 0
    for index, (a, b, wire) in enumerate(product(range(4), range(4), range(2))):
        bits = [a & 1, a >> 1, b & 1, b >> 1, wire]
        codes = zero_codes(a+b+wire, weights)
        value = next(iter({c.bit_count() & 1 for c in codes}), 0)
        actual, bad = packet(*bits, weights, 1)
        assert bad == int(not codes)
        if codes:
            assert actual == value
            expected |= value << index
        invalid |= int(not codes) << index
        for j, bit in enumerate(bits):
            packed[j] |= bit << index
    result, bad = packet(*packed, weights, (1 << 32)-1)
    assert bad == invalid and (result & ~invalid) == expected


def test_23_relation_is_not_the_binary_counter_and_ambiguous_codes_are_safe():
    assert zero_codes(3, (2, 3)) == (1, 2)
    assert zero_codes(5, (2, 3)) == (3,)
    assert zero_codes(2, (3, 3)) == ()
    assert zero_codes(3, (3, 3)) == (1, 2)
    with pytest.raises(ValueError):
        packet(0, 0, 0, 0, 0, (2, 3), 5)


@pytest.mark.parametrize('gap',[2,3,4,5])
def test_three_count_packet_matches_all_scalar_and_packed_combinations(gap):
    packed=[0]*7;want=0;bad_want=0
    for i,(a,b,c,w)in enumerate(product(range(4),range(4),range(4),range(2))):
        bits=[a&1,a>>1,b&1,b>>1,c&1,c>>1,w]
        S=a+b+c+w+gap-4
        out,bad=three_count_adjacent_packet(*bits,1,gap=gap)
        codes=zero_codes(S,(gap,gap+1))
        assert bad==int(not codes)
        if codes:
            parity=next(iter({code.bit_count()%2 for code in codes}))
            assert out==parity
            want|=parity<<i
        bad_want|=int(not codes)<<i
        for j,bit in enumerate(bits):packed[j]|=bit<<i
    out,bad=three_count_adjacent_packet(*packed,(1<<128)-1,gap=gap)
    assert bad==bad_want and out&~bad==want


def test_global_count_and_wire_complement_is_only_a_reflection_of_the_same_cell():
    for a,b,c,w in product(range(4),range(4),range(4),range(2)):
        S=a+b+c+w-2
        reflected=(3-a)+(3-b)+(3-c)+(1-w)-2
        assert reflected==6-S
        original=zero_codes(S,(2,3));other=zero_codes(reflected,(2,3))
        assert bool(original)==bool(other)
        assert {v.bit_count()%2 for v in original}=={v.bit_count()%2 for v in other}


def test_middle_signature_and_unavoidable_q2_domain_are_scalar_and_packed_exact():
    packed=[0]*6;expected=invalid=0
    for i,(a,b,c)in enumerate(product(range(4),repeat=3)):
        bits=[a&1,a>>1,b&1,b>>1,c&1,c>>1]
        G,bad=three_count_middle_signature(*bits,1)
        U=a+b+c
        assert G==int(3<=U<=6)
        assert bad==int(U in(0,9))
        for w in(0,1):
            for q in range(3,8):
                codes=zero_codes(U+w+q-4,(q,q+1))
                if codes:assert {v.bit_count()%2 for v in codes}=={G}
        expected|=G<<i;invalid|=bad<<i
        for j,value in enumerate(bits):packed[j]|=value<<i
    G,bad=three_count_middle_signature(*packed,(1<<64)-1)
    assert G==expected and bad==invalid
    reflected=[v^((1<<64)-1)for v in packed]
    assert three_count_middle_signature(*reflected,(1<<64)-1)==(G,bad)
