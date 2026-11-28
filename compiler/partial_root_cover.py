"""Globally nonnegative cells from partial constraints sharing ONE output.

Let S_j be integer-affine functions of existing inputs and h the desired
output. On care require(1-2h)*S_j in{0,1},and sum_j(1-2h)*S_j>=1.
Then T_j=S_j+h are Boolean on the correct graph. The sum of adjacent-root
penalties T_j(T_j-1)/2 vanishes there and has wrong-output energy exactly
sum_j(1-2h)*S_j. For EVERY native Boolean assignment each T_j is integer,
so the expanded QUBO is nonnegative on its entire native Boolean cube.
The unreduced root expression is also nonnegative for integer inputs,but
the Boolean reduction x_i**2=x_i must not be used outside that cube.
Thus a proved parent is added ONCE,with no large multiplier. Root count is
not output-variable count;coefficient size and density must still be measured.
"""
from itertools import combinations
from math import gcd
from compiler.affine_root_qubo import adjacent_root_penalty


def partial_root_cell(forms):
    forms=tuple(tuple(form)for form in forms)
    if(not forms or len({len(form)for form in forms})!=1 or len(forms[0])<2
            or any(type(v)is not int for form in forms for v in form)):
        raise ValueError('nonempty aligned exact integer affine forms required')
    n=len(forms[0])-1;width=n+1;total=[0]*(width*(width+1)//2+1)
    for c,*row in forms:
        term=adjacent_root_penalty(c,(*row,1));total=[a+b for a,b in zip(total,term)]
    return tuple(total)


def verify_cover(forms,inputs,targets,coefficients=None):
    forms=tuple(tuple(form)for form in forms);q=partial_root_cell(forms);n=len(forms[0])-1
    if coefficients is not None and tuple(coefficients)!=q:raise ValueError('cell differs from explicit integer-root sum')
    inputs=tuple(tuple(row)for row in inputs);targets=tuple(targets)
    if len(inputs)!=len(targets)or not inputs:raise ValueError('complete nonempty care required')
    minimum=None
    for bits,h in zip(inputs,targets):
        if len(bits)!=n or h not in(0,1)or any(v not in(0,1)for v in bits):raise ValueError('Boolean care required')
        values=[form[0]+sum(a*b for a,b in zip(form[1:],bits))for form in forms]
        covered=[(1-2*h)*v for v in values]
        if any(v not in(0,1)for v in covered)or sum(covered)<1:raise ValueError('a required output is not covered by partial roots')
        def energy(out):
            b=(*bits,out)
            return q[-1]+sum(a*v for a,v in zip(q,b))+sum(a*b[i]*b[j]for(i,j),a in zip(combinations(range(n+1),2),q[n+1:-1]))
        if energy(h)!=0 or energy(1-h)!=sum(covered):raise ValueError('independent scalar graph/coverage identity failed')
        minimum=sum(covered)if minimum is None else min(minimum,sum(covered))
    return dict(integer_root_summands=len(forms),new_output_variables=1,extra_input_variables=0,
                global_native_Boolean_nonnegativity_by_integer_root_identity=True,
                complete_care_rows=len(inputs),minimum_wrong_output_energy=minimum,
                conditional_on_verified_parent_care=True,parent_multiplier_sufficient=1,
                coefficient_max=max(map(abs,q)),nonzero_coefficients=sum(v!=0 for v in q))


def extract_output_partial_roots(coefficients,inputs,targets):
    """Try primitive output-dependent roots hidden in a quadratic relation.

    This is a proposal rule,not a decomposition theorem. Candidate forms
    come from the last bit's linear/coupling coefficients divided by their
    gcd. They are accepted ONLY if S+h is Boolean on EVERY supplied good
    row. Integer adjacent-root positivity is then global on native bits.
    The input quadratic need not itself be nonnegative.
    """
    q=tuple(coefficients);inputs=tuple(tuple(row)for row in inputs);targets=tuple(targets)
    if not inputs or len(inputs)!=len(targets):raise ValueError('nonempty aligned complete care required')
    n=len(inputs[0])+1
    if(len(q)!=n*(n+1)//2+1 or any(type(v)is not int for v in q)
            or any(len(row)!=n-1 or any(v not in(0,1)for v in row)for row in inputs)or any(h not in(0,1)for h in targets)):
        raise ValueError('integer quadratic and Boolean last-output care required')
    positions={ij:n+k for k,ij in enumerate(combinations(range(n),2))}
    output=[q[n-1],*(q[positions[i,n-1]]for i in range(n-1))];divisor=gcd(*output)
    if not divisor:return []
    result=[]
    for sign in(1,-1):
        form=tuple(sign*v//divisor for v in output);covered=[];valid=True
        for index,(row,h)in enumerate(zip(inputs,targets)):
            S=form[0]+sum(a*b for a,b in zip(form[1:],row));value=S+h
            if value not in(0,1):valid=False;break
            if(1-2*h)*S:covered.append(index)
        if valid and covered:
            root=partial_root_cell((form,));active={i for i,v in enumerate(root[:n])if v}
            for(i,j),v in zip(combinations(range(n),2),root[n:-1]):
                if v:active.update((i,j))
            result.append(dict(form=form,coefficients=root,covered_rows=tuple(covered),
                source_output_gcd=divisor,source_orientation=sign,coefficient_max=max(map(abs,root)),
                native_active_variables=len(active),
                full_native_Boolean_nonnegativity_by_integer_root_identity=True,NOT_a_complete_output_cover=True))
    return result
