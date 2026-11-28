"""Exact symmetry screen for joint two-output adjacent-root cells.

For P(S-2u-4v)=0, S is an integer in0..7 and the half-weight readout
is t=u XOR v=parity(floor(S/2)). On a complement-closed input chart,
affine S obeys S(x)+S(!x)=C. If t(!x)=1-t(x), the allowed values
force t to be a threshold of S (or give no allowed values), for EVERY C.
Thus a proved non-threshold odd target cannot use this ONE-root/two-output
shortcut without changing its output gauge. This is not a bound on arbitrary
two-output QUBOs, other encodings, or compact inverse leaves.

For an odd three-state parity p, choose an odd physical/virtual gauge g.
Then t=p XOR g is even. A self-dual f of the three states supplies
u=f, v=f XOR t; both outputs are odd and their binary K=u+2v maps to3-K.
Consequently an affine count S with complement sum7 is symmetry-compatible.
Only8 f tables remain up to simultaneous complement of BOTH new outputs.
Output swapping is NOT silently pruned in this restricted count grammar.
"""


def count_parity(s):
    if type(s)is not int or not 0<=s<=7:raise ValueError('two-output count range0..7 required')
    return ((s//2)&1)^((s//4)&1)


def odd_reflection_profile():
    result=[]
    for C in range(15):
        allowed=[s for s in range(8)if 0<=C-s<=7 and count_parity(C-s)==1-count_parity(s)]
        if C<7:
            assert all(count_parity(s)==int(s>=2)for s in allowed)
            separator=dict(slope=2,constant=-3)
        elif C>7:
            assert all(count_parity(s)==int(s<=5)for s in allowed)
            separator=dict(slope=-2,constant=11)
        else:
            assert not allowed
            separator=None
        result.append(dict(complement_sum=C,allowed_counts=allowed,integer_threshold_separator=separator))
    return result


def selfdual_three_state_encoders():
    return tuple(t for t in range(128)if all(((t>>w)&1)!=((t>>(w^7))&1)for w in range(8)))
