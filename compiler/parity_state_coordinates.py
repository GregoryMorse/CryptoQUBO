"""Small exact parity-preserving state-coordinate transformations.

These are codebook transformations,NOT free physical gates. A proposed
encoder still needs its own quadratic-separator and composition proofs.
"""
from itertools import combinations


def apply_five_state_shear(word,descriptor):
    pair=tuple(descriptor['flipped_axes']);controls=tuple(descriptor['control_axes']);kind=descriptor['kind']
    if (type(word)is not int or not 0<=word<32 or len(pair)!=2 or len(set(pair))!=2
            or kind not in('and','majority')or len(controls)!=(2 if kind=='and'else 3)
            or len(set(controls))!=len(controls)or set(pair)&set(controls)
            or any(type(i)is not int or not 0<=i<5 for i in(*pair,*controls))):
        raise ValueError('two distinct flipped axes and disjoint Boolean control axes required')
    bits=tuple(word>>i&1 for i in controls)
    active=all(bits)if kind=='and'else sum(bits)>=2
    return word^((sum(1<<i for i in pair))if active else 0)


def five_state_shears():
    answer=[]
    for pair in combinations(range(5),2):
        others=tuple(i for i in range(5)if i not in pair)
        answer.append(dict(kind='majority',flipped_axes=pair,control_axes=others))
        answer.extend(dict(kind='and',flipped_axes=pair,control_axes=control)for control in combinations(others,2))
    return tuple(answer)


def canonical_four_output_truth(codes):
    """Quotient ONLY output permutations/NOTs,not arbitrary input relabeling."""
    if len(codes)!=32 or any(type(v)is not int or not 0<=v<16 for v in codes):
        raise ValueError('complete32-row,four-bit output table required')
    mask=(1<<32)-1
    columns=tuple(sum((v>>i&1)<<j for j,v in enumerate(codes))for i in range(4))
    return tuple(sorted(min(c,c^mask)for c in columns))
