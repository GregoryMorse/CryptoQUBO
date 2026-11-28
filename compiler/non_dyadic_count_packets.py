"""Bit-sliced non-dyadic two-output adjacent-root packets.

For integera,b>=2,the zeros ofP(S-a*u-b*v) have a well-defined parity:
the parity0count intervals[0,1],[a+b,a+b+1] never overlap the parity1
intervals[a,a+1],[b,b+1]. Same-parity codes MAY overlap. This does not
make the outputs binary digits ofS and does not prove a compact leaf.
"""


def zero_codes(total, weights):
    if (len(weights) != 2 or any(type(v) is not int or not 2 <= v <= 8 for v in weights)
            or type(total) is not int):
        raise ValueError('two reviewed integer weights2..8 and an integer count required')
    a, b = weights
    return tuple(code for code in range(4) if total-a*(code & 1)-b*(code >> 1) in (0, 1))


def sum_planes(a0, a1, b0, b1, wire):
    low = a0 ^ b0 ^ wire
    carry = (a0 & b0) ^ (a0 & wire) ^ (b0 & wire)
    middle = a1 ^ b1 ^ carry
    high = (a1 & b1) ^ (a1 & carry) ^ (b1 & carry)
    return low, middle, high


def packet(a0, a1, b0, b1, wire, weights, full_mask):
    if (weights not in ((2, 3), (3, 3)) or type(full_mask) is not int or full_mask <= 0
            or full_mask.bit_length() > 8192 or full_mask & (full_mask+1)):
        raise ValueError('reviewed non-dyadic packet and bounded complete row mask required')
    low, middle, high = sum_planes(a0, a1, b0, b1, wire)
    if weights == (2, 3):
        output = (middle ^ high) ^ (high & ~middle & low)
        invalid = low & middle & high  # S=7;allowed counts0..6.
    else:
        output = (low & middle & ~high) | (~low & ~middle & high)
        invalid = (~low & middle & ~high) | (low & ~middle & high)  # S=2or5.
    return output & full_mask, invalid & full_mask


def three_count_bridge(a0,a1,b0,b1,c0,c1,wire,full_mask):
    return three_count_adjacent_packet(a0,a1,b0,b1,c0,c1,wire,full_mask,gap=2)


def three_count_middle_signature(a0,a1,b0,b1,c0,c1,full_mask):
    """Return1[3<=A+B+C<=6] and rows excluding ANY q2 wire.

    q>=3 adjacent packets have this output independently of the admissible
    wire. q2 MUST NOT be rejected using that output; only its unavoidable
    domain failures U0/9 are returned in the second mask.
    """
    if(type(full_mask)is not int or full_mask<=0 or full_mask.bit_length()>8192
       or full_mask&(full_mask+1)):
        raise ValueError('bounded complete row mask required')
    low,middle,high=sum_planes(a0,a1,b0,b1,0)
    carry0=low&c0
    low^=c0
    carry1=(middle&c1)^(middle&carry0)^(c1&carry0)
    middle^=c1^carry0
    top=high&carry1
    high^=carry1
    signature=(high^(middle&low))&~top&full_mask
    q2_bad=((~top&~high&~middle&~low)|(top&low))&full_mask
    return signature,q2_bad


def three_count_adjacent_packet(a0,a1,b0,b1,c0,c1,wire,full_mask,*,gap=2):
    """For T=A+B+C+wire,recognize S=T+gap-4 with outputs(gap,gap+1).

    Three old count centers3 plus a Boolean center1 minus2 give center6.
    This is a candidate circuit rewrite,NOT a universal retirement identity.
    The resulting parity must still be compared to all old states/affine
    phases on complete care before any two-output cell can be accepted.
    """
    if(type(gap)is not int or not 2<=gap<=5 or type(full_mask)is not int or full_mask<=0 or full_mask.bit_length()>8192
       or full_mask&(full_mask+1)):
        raise ValueError('bounded complete row mask required')
    low,middle,high=sum_planes(a0,a1,b0,b1,wire)
    carry0=low&c0
    low=low^c0
    carry1=(middle&c1)^(middle&carry0)^(c1&carry0)
    middle=middle^c1^carry0
    top=high&carry1
    high=high^carry1
    # In every adjacent packet,output1 iff T4..6. The allowed outside
    # levels differ: q3/q4 can admit extrema that the q2 band cannot.
    if gap==2:
        invalid=(~top&~high&~middle)|(top&(high|middle|low))
    else:
        allowed={4,5,6,4-gap,5-gap,gap+5,gap+6}
        invalid=0
        planes=(low,middle,high,top)
        for value in range(11):
            if value in allowed:continue
            rows=full_mask
            for bit,plane in enumerate(planes):rows&=plane if value>>bit&1 else~plane
            invalid|=rows
    output=~top&high&~(middle&low)
    return output&full_mask,invalid&full_mask
