"""Polynomial GF2 reduction for three-count + ANY affine Boolean wire cells.

Fix U=sum of three oriented current0..3 counts. For S=U+w+q-4 and
outputs(q,q+1),q2..5,domain constraints fix some Boolean w rows.
For q>=3,the output is1[3<=U<=6] regardless the admissible w.
For q2,it is1[4<=U<=6] XOR w*1[U in{3,6}].

An integer-unimodular minor makes w=C*b, b Boolean. Eliminating the
free output affine phase yields LINEAR GF2 equations in b and retired
state selectors. Surviving b still need the exact full-care0/1 check.
This is a finite circuit grammar,not all counts/cells or a linear compiler.
"""
import numpy as np
from itertools import combinations,combinations_with_replacement,product
from compiler.gray_count_range import validate
from compiler.non_dyadic_count_packets import zero_codes


def count_recipes(forms,*,repeated_only=False,mass=3,primitive=False):
    forms=tuple(tuple(f)for f in forms)
    if(not 1<=len(forms)<=8 or not forms or not 2<=len(forms[0])<=49
       or mass not in(3,5)or(repeated_only and mass!=3)or(primitive and mass!=5)
       or any(len(f)!=len(forms[0])or any(type(v)is not int for v in f)
              or 2*f[0]+sum(f[1:])!=3 or sum(map(abs,f))>=2**20 for f in forms)):
        raise ValueError('bounded centered integer count forms required')
    def canonical(form):
        return min(form,(3*mass-form[0],*[-v for v in form[1:]]))
    def combine(indices,flips):
        parts=[forms[j]if not flip else(3-forms[j][0],*[-v for v in forms[j][1:]])for j,flip in zip(indices,flips)]
        return tuple(sum(p[i]for p in parts)for i in range(len(forms[0])))
    old_keys=({canonical(combine(indices,(0,*flips)))for indices in combinations(range(len(forms)),3)
               for flips in product((0,1),repeat=2)}if repeated_only else set())
    if primitive:
        for recipe in count_recipes(forms):
            inherited=list(recipe['total_form']);inherited[0]+=3
            old_keys.add(canonical(tuple(inherited)))
    recipes={}
    oriented=[(j,flip)for j in range(len(forms))for flip in(0,1)]
    for picks in combinations_with_replacement(range(len(oriented)),mass):
        indices,flips=map(tuple,zip(*(oriented[j]for j in picks)))
        form=combine(indices,flips);key=canonical(form)
        if(repeated_only or primitive)and key in old_keys:continue
        if form!=key:flips=tuple(1-f for f in flips)
        recipes.setdefault(key,dict(count_indices=list(indices),count_complements=list(flips),total_form=list(key)))
    return list(recipes.values())


def linear_space(equations,variables):
    if not 1<=variables<=64:raise ValueError('bounded exact GF2 parameter space required')
    basis={}
    for index,(mask,rhs)in enumerate(equations):
        if type(mask)is not int or not 0<=mask<1<<variables or type(rhs)is not int or rhs not in(0,1):
            raise ValueError('literal binary equation required')
        provenance=1<<index
        while mask:
            pivot=mask.bit_length()-1
            if pivot not in basis:
                basis[pivot]=(mask,rhs,provenance);break
            row,value,proof=basis[pivot]
            mask^=row;rhs^=value;provenance^=proof
        if not mask and rhs:
            support=[j for j in range(index+1)if provenance>>j&1]
            a=b=0
            for j in support:a^=equations[j][0];b^=equations[j][1]
            if a or b!=1:raise ValueError('GF2 contradiction failed independent XOR replay')
            return dict(status='exact_GF2_contradiction',proof_equation_indices=support,
                        exact_equation_xor=[0,1],rank=len(basis),nullity=None)
    free=[j for j in range(variables)if j not in basis]
    def finish(value,homogeneous):
        for pivot in sorted(basis):
            row,rhs,_=basis[pivot]
            bit=((row&value).bit_count()&1)^(0 if homogeneous else rhs)
            value|=bit<<pivot
        return value
    particular=finish(0,False)
    nullspace=[finish(1<<j,True)for j in free]
    for value,homogeneous in[(particular,False),*((v,True)for v in nullspace)]:
        if any(((mask&value).bit_count()&1)!=(0 if homogeneous else rhs)for mask,rhs in equations):
            raise ValueError('GF2 affine solution basis failed every original equation')
    return dict(status='exact_GF2_affine_space',particular=particular,nullspace=nullspace,
                free_coordinates=free,rank=len(basis),nullity=len(free))


def context(problem,old):
    old=np.asarray(old)
    if(old.ndim!=2 or len(old)!=len(problem['A'])or not 3<=old.shape[1]<=8
       or np.any((old!=0)&(old!=1))):raise ValueError('bounded Boolean old-state columns required')
    validate(problem,old[:,0])
    C=problem['C'];d=C.shape[1];k=old.shape[1]
    if d+k>64:raise ValueError('wire/old linear parameter guard reached')
    rows=[sum((int(v)&1)<<j for j,v in enumerate(row))for row in C]
    delta=old^((C%2)@old[problem['minor_rows']]%2)
    delta_rows=[sum(int(v)<<j for j,v in enumerate(row))for row in delta]
    center=2*problem['numerator'][0]+problem['numerator'][1:].sum(axis=0)
    center_row=sum((int(v)&1)<<j for j,v in enumerate(center))
    return dict(problem=problem,old=old.astype(np.int64),rows=rows,delta=delta_rows,
                center_row=center_row,minor=problem['minor_rows'],d=d,k=k)


def geometry(ctx,U,gap,*,total_mass=3):
    U=np.asarray(U)
    if(type(gap)is not int or not 2<=gap<=7 or total_mass not in(3,5,7)or U.shape!=(len(ctx['rows']),)
       or U.dtype.kind not in'iu'or np.any((U<0)|(U>3*total_mass))):
        raise ValueError('exact odd-mass count total and gap2..7 required')
    shift=(3*total_mass-1)//2
    allowed={}
    for u in range(3*total_mass+1):
        allowed[u]=tuple(w for w in(0,1)if zero_codes(u+w+gap-shift,(gap,gap+1)))
    for i,u in enumerate(map(int,U)):
        if not allowed[u]:
            return dict(status='exact_no_domain_completion_at_source_row',row=i,U=u,gap=gap)
    D=((U==shift-1)|(U==shift+2)).astype(np.int64)if gap==2 else np.zeros(len(U),dtype=np.int64)
    G=((shift<=U)&(U<=shift+2)).astype(np.int64)if gap==2 else((shift-1<=U)&(U<=shift+2)).astype(np.int64)
    Dminor=sum(int(v)<<j for j,v in enumerate(D[ctx['minor']]))
    Gminor=sum(int(v)<<j for j,v in enumerate(G[ctx['minor']]))
    equations=[(ctx['center_row'],1)]
    for i,(row,delta)in enumerate(zip(ctx['rows'],ctx['delta'])):
        wire=(row if D[i]else 0)^(row&Dminor)
        rhs=int(G[i])^((row&Gminor).bit_count()&1)
        equations.append((wire|(delta<<ctx['d']),rhs))
        choices=allowed[int(U[i])]
        if len(choices)==1:equations.append((row,choices[0]))
    result=linear_space(equations,ctx['d']+ctx['k'])
    result.update(gap=gap,total_mass=total_mass,equations=len(equations),coefficient_cap_imposed=False,
                  scope='Necessary GF2 completion for THIS three-count total and ANY affineBooleanwire,phase,oldsubset.')
    if result['status']=='exact_GF2_affine_space':
        subsets={result['particular']>>ctx['d']}
        for vector in result['nullspace']:
            v=vector>>ctx['d']
            subsets|={s^v for s in tuple(subsets)}
        result['possible_old_subsets']=sorted(subsets)
        result['productive_old_subsets']=[s for s in sorted(subsets)if s.bit_count()>=3]
    return result


def witness(ctx,U,gap,word,*,total_mass=3):
    d=ctx['d'];problem=ctx['problem'];old=ctx['old']
    if type(word)is not int or not 0<=word<1<<(d+ctx['k']):raise ValueError('aligned binary completion word required')
    selected=[j for j in range(ctx['k'])if word>>(d+j)&1]
    if len(selected)<3:return None
    minor=np.asarray([word>>j&1 for j in range(d)],dtype=np.int64)
    values=problem['C']@minor
    if np.any((values!=0)&(values!=1)):return None
    wire=problem['numerator']@minor
    if 2*wire[0]+sum(wire[1:])!=1:return None
    if total_mass not in(3,5,7):raise ValueError('reviewed odd total count mass required')
    S=np.asarray(U,dtype=np.int64)+values+gap-(3*total_mass-1)//2
    parities={}
    for s in set(map(int,S)):
        codes=zero_codes(s,(gap,gap+1))
        if not codes:return None
        labels={v.bit_count()&1 for v in codes}
        if len(labels)!=1:raise ValueError('adjacent packet lost parity consistency')
        parities[s]=next(iter(labels))
    output=np.asarray([parities[int(s)]for s in S],dtype=np.int64)
    target=old[:,selected].sum(axis=1)%2
    phase=problem['numerator']@(target[ctx['minor']]^output[ctx['minor']])%2
    if np.any(output^target^(problem['A']@phase%2)):
        raise ValueError('linear wire completion failed exact full-care output-phase replay')
    return dict(wire_form=list(map(int,wire)),selected=selected,affine_delta=list(map(int,phase)))
