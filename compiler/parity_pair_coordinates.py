"""All two-bit encoders of a three-state parity, modulo output symmetries.

Let t=(u,v,w), p=u XOR v XOR w, and f ANY Boolean function on t.
The two outputs (f(t),p XOR f(t)) preserve a half-modulus readout.
Output swap replaces f by f XOR p; complementing BOTH replaces f by
NOT f. These four actions partition all256 tables into64 exact classes.
An optional shared physical input XOR on BOTH outputs preserves parity
but may change quadratic encodability, so it is not pruned as a free gauge.
"""
PARITY=0x96


def representatives():
    return tuple(t for t in range(256) if t==min(t,t^255,t^PARITY,t^PARITY^255))


def encode(table,old_word,shared_phase=0):
    if type(table)is not int or not 0<=table<256 or type(old_word)is not int or not 0<=old_word<8 or shared_phase not in (0,1):
        raise ValueError('exact three-state truth table and Boolean phase required')
    first=(table>>old_word&1)^shared_phase
    return first|((first^(old_word.bit_count()%2))<<1)
