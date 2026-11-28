"""Packed parity of binary2/4counter on A+B+w, A,B in0..3.

With U=A+B, H=bit1(U+w)^bit2(U+w)=G(U)^D(U)*w.
G=bit1(U)^bit2(U); D=1[U in{1,5}]. Both output ports cost one.
"""
from compiler.non_dyadic_count_packets import sum_planes


def signature(a0, a1, b0, b1, full):
    if (type(full) is not int or full <= 0 or full & (full+1) or full.bit_length() > 8192
            or any(type(v) is not int or v < 0 or v & ~full for v in (a0, a1, b0, b1))):
        raise ValueError('bounded packed count planes required')
    low, middle, high = sum_planes(a0, a1, b0, b1, 0)
    return (middle ^ high) & full, (low & ~middle) & full


def blocks(parent_ports, total_form, wire_form, remaining):
    if (type(parent_ports) is not int or not 1 <= parent_ports <= 40
            or any(len(f) != parent_ports+1 for f in (total_form, wire_form, *remaining))
            or any(type(v) is not int for f in (total_form, wire_form, *remaining) for v in f)):
        raise ValueError('literal parent-only count and Boolean readout forms required')
    result = [dict(form=[a+b for a, b in zip(total_form, wire_form)], weights=[2, 4])]
    available = parent_ports+2
    for form in remaining:
        result.append(dict(form=[*form, *([0]*(available-parent_ports))], weights=[2])); available += 1
    return result
