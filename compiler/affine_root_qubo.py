"""Exact adjacent-root penalties with integer-affine Boolean care inputs.

For integer t,t(t-1)/2 is globally nonnegative. If U,V are Boolean on
an already certified parent-zero domain, t=U+V-2y enforces y=AND(U,V).
With three Boolean inputs the same formula enforces y=MAJ(U,V,W).

Inputs are affine forms in existing variables,not newly allocated states.
Outside the parent domain the inputs need not be Boolean:nonnegativity still
holds. Adding the gate penalty to a nonnegative parent needs NO parent
multiplier. This is a cell construction,not an all-width carry existence
theorem or an automatic bounded-coefficient/sparsity claim.
"""
from itertools import combinations


def adjacent_root_penalty(constant,coefficients):
    coefficients=tuple(coefficients)
    if type(constant) is not int or any(type(a) is not int for a in coefficients):
        raise ValueError('exact integer affine coefficients required')
    return tuple([constant*a+a*(a-1)//2 for a in coefficients]+
        [a*b for a,b in combinations(coefficients,2)]+[constant*(constant-1)//2])


def affine_count_gate_penalty(forms,output,width):
    """Two inputs give AND2;three give MAJ3,provided inputs are Boolean.

Each form is (constant,coefficient_tuple). Its tuple contains only existing
input coordinates. A fresh counted output y is the only additional state.
The returned polynomial is globally nonnegative even off that Boolean care.
"""
    forms=tuple((c,tuple(row)) for c,row in forms)
    if (len(forms) not in (2,3) or type(width) is not int or type(output) is not int
            or not 0<=output<width or not forms or
            any(len(row)!=len(forms[0][1]) for _,row in forms) or len(forms[0][1])>output
            or any(type(v) is not int for c,row in forms for v in (c,*row))):
        raise ValueError('two/three aligned exact affine inputs and a fresh output required')
    row=[0]*width
    for _,values in forms:
        for i,a in enumerate(values):row[i]+=a
    row[output]=-2
    return adjacent_root_penalty(sum(c for c,_ in forms),row)
