"""Finite solver-free balanced-ternary unit-inverse QUBOs at9,27,81,243.

With s=1-2a and t=b+c-1, the exact identity
  s*t**2 = 1-2a-b-c+2*majority(a,b,c)
turns the first nonlinear ternary inverse digit into ONE existing-port cell.
For u=d+e-1, modulo3,
  s*t*u = 1+a-b-c-d-e + sum majority(a,v,w),
where v ranges over b,c and w over d,e. These formulas and the finite
geometric series for (s+3T)**-1 give the explicit charts below. They do NOT
yet supply a uniform linear-state recurrence at arbitrary powers of3.
"""
from __future__ import annotations
import itertools
import math
from functools import lru_cache

from .modular_qubo import (AffineModularMultiplicationProblem,ExistentialModularMultiplicationProblem,
    ModularQuboEncoding,_assemble_coefficients,qubo_energy)


def ternary_majority_program(exponent):
    if exponent==2:return ()
    if exponent==3:return ((0,1,2),)
    if exponent==4:return ((0,1,2),(0,1,3),(0,1,4),(0,2,3),(0,2,4))
    raise ValueError('finite verified balanced-ternary charts cover exponents2,3,4 only')


def direct_power_three_affine_unit_product_qubo(exponent:int,target:int=1):
    """Compile a finite aux-free unit leaf; every added state is a radix port."""
    if exponent==5:
        return direct_ternary243_recharted_affine_unit_product_qubo(target)
    gates=ternary_majority_program(exponent);m=3**exponent;target%=m
    if math.gcd(target,m)!=1:raise ValueError('target must be a unit modulo the power of3')
    raw=2*exponent-1
    left=tuple([m-2,*[3**digit for digit in range(1,exponent) for _ in (0,1)]])
    lo=(1-sum(3**digit for digit in range(1,exponent)))%m
    if exponent==2:
        ro=4;right=(7,6,6)
    elif exponent==3:
        ro=22;right=(7,15,15,18,18,18)
    else:
        ro=49;right=(34,69,69,18,18,54,54,18,54,54,54,54)
    problem=AffineModularMultiplicationProblem(m,target,lo,left,target*ro%m,
        tuple(target*w%m for w in right),_coverage_proved=True)
    linear=[0]*problem.n;pairs={}
    def add_pair(a,b,value):
        key=tuple(sorted((a,b)));pairs[key]=pairs.get(key,0)+value
    for i in range(raw):
        linear[i]+=1;linear[raw+i]+=1;add_pair(i,raw+i,-2)
    # Use both already-required operand copies to reduce degree and pair
    # accumulation. No extra fanout variables and no solver are introduced.
    if exponent==4:
        inputs=((0,1,2),(0,1,3),(raw,raw+1,raw+4),(raw,raw+2,raw+3),(0,2,4))
    else:inputs=gates
    for index,nodes in enumerate(inputs):
        output=2*raw+index;linear[output]+=3
        for a,b in itertools.combinations(nodes,2):add_pair(a,b,1)
        for node in nodes:add_pair(node,output,-2)
    q=_assemble_coefficients(problem.n,0,linear,pairs,0)
    if max(map(abs,q))>3:raise AssertionError('finite ternary cell assembly exceeded maxQ3')
    witnesses=[];covered=set()
    for bits in itertools.product((0,1),repeat=raw):
        states=tuple(int(sum(bits[i] for i in nodes)>=2) for nodes in gates)
        original=(*bits,*bits,*states)
        semantic=problem.residues(original)
        if semantic[0]*semantic[1]%m!=target or qubo_energy(q,original)!=0:
            raise AssertionError('exact balanced-ternary inverse identity failed')
        covered.add(semantic);witnesses.append((semantic,original,()))
    expected={(u,target*pow(u,-1,m)%m) for u in range(m) if math.gcd(u,m)==1}
    if covered!=expected:raise AssertionError('balanced-ternary chart omitted a unit inverse pair')
    return problem,ModularQuboEncoding(n=problem.n,nsubs=0,coefficients=q,status='sat',
        message='finite balanced-ternary inverse series plus nonnegative copy/majority cells',
        zero_witnesses=tuple(witnesses))


def direct_power_three_affine_unit_product_qubo_q2(exponent:int,target:int=1,*,wrapper_ready=False):
    """Finite maxQ2 gauges at9/27/81, compiled without coefficient solving.

    Masks were selected by an exhaustive Boolean-gauge census of the verified
    copy/majority polynomial. A broken-copy mask is allowed; ALL radix labels
    and offsets move with it. Ising ranges and graph do not improve. Selecting
    wrapper_ready reserves room for the constant+1 of the two-port adapter.
    These masks are finite certificates, NOT an arbitrary-power recurrence.
    """
    if exponent not in (2,3,4):
        raise ValueError('finite maxQ2 ternary charts cover exponents2,3,4 only')
    old,encoding=direct_power_three_affine_unit_product_qubo(exponent,target)
    mask=({2:0,3:97,4:213894} if wrapper_ready else {2:0,3:225,4:82310})[exponent]
    bits=tuple(mask>>i&1 for i in range(old.n));signs=tuple(1-2*b for b in bits)
    linear=list(encoding.coefficients[:old.n]);constant=encoding.coefficients[-1]+sum(v*b for v,b in zip(linear,bits))
    pairs={};cursor=old.n
    for i,j in itertools.combinations(range(old.n),2):
        value=encoding.coefficients[cursor];cursor+=1
        linear[i]+=value*bits[j];linear[j]+=value*bits[i];constant+=value*bits[i]*bits[j]
        pairs[i,j]=value*signs[i]*signs[j]
    q=_assemble_coefficients(old.n,0,[v*s for v,s in zip(linear,signs)],pairs,constant)
    split=len(old.left_basis);m=old.modulus
    problem=AffineModularMultiplicationProblem(m,old.target,
        (old.left_offset+sum(v*b for v,b in zip(old.left_basis,bits[:split])))%m,
        tuple(v*s%m for v,s in zip(old.left_basis,signs[:split])),
        (old.right_offset+sum(v*b for v,b in zip(old.right_basis,bits[split:])))%m,
        tuple(v*s%m for v,s in zip(old.right_basis,signs[split:])),_coverage_proved=True)
    witnesses=[]
    for semantic,word,aux in encoding.zero_witnesses:
        changed=tuple(v^b for v,b in zip(word,bits))
        if aux or problem.residues(changed)!=semantic or qubo_energy(q,changed)!=0:
            raise AssertionError('finite ternary Boolean gauge witness identity failed')
        witnesses.append((semantic,changed,()))
    if max(map(abs,q))>2 or (wrapper_ready and constant>1):
        raise AssertionError('finite ternary gauge did not retain its coefficient bound')
    return problem,ModularQuboEncoding(n=problem.n,nsubs=0,coefficients=q,status='sat',
        message='finite balanced-ternary cell compiler plus exact Boolean complement gauge',
        zero_witnesses=tuple(witnesses))


def direct_power_three_wrapped_affine_unit_product_qubo_q2(exponent:int,target:int=1):
    """Finite full-residue zero-offset maxQ2 leaves at9/27/81 (8/13/21 ports)."""
    old,encoding=direct_power_three_affine_unit_product_qubo_q2(exponent,target,wrapper_ready=True)
    left=(old.left_offset,*old.left_basis);right=(old.right_offset,*old.right_basis)
    # The constructor independently checks the full residue interface.
    problem=ExistentialModularMultiplicationProblem(old.modulus,old.target,left,right)
    split=len(old.left_basis);positions=[i+1 if i<split else i+2 for i in range(old.n)]
    linear=[0]*problem.n;pairs={(0,split+1):-1}
    for i,v in enumerate(encoding.coefficients[:old.n]):linear[positions[i]]=v
    cursor=old.n
    for i,j in itertools.combinations(range(old.n),2):
        pairs[positions[i],positions[j]]=encoding.coefficients[cursor];cursor+=1
    q=_assemble_coefficients(problem.n,0,linear,pairs,encoding.coefficients[-1]+1)
    witnesses=[]
    for semantic,word,aux in encoding.zero_witnesses:
        changed=(1,*word[:split],1,*word[split:])
        if aux or problem.residues(changed)!=semantic or qubo_energy(q,changed)!=0:
            raise AssertionError('finite maxQ2 ternary wrapper witness identity failed')
        witnesses.append((semantic,changed,()))
    if max(map(abs,q))>2:raise AssertionError('finite ternary wrapper exceeded literal maxQ2')
    return problem,ModularQuboEncoding(n=problem.n,nsubs=0,coefficients=q,status='sat',
        message='finite maxQ2 ternary gauge plus exact two genuine radix ports',zero_witnesses=tuple(witnesses))


# Exact merged correction W=s*(2tu+3u^2+6tv) modulo9, constant LAST.
# Physical order a,b,c,d,e,f,g,Mt,Mu,Ztu,H1,H2. The first three
# states retain the22-zero ANY low-product chart. H1/H2 encode a JOINT
# correction, not separately evaluated products. Full4096-cell and8388608
# leaf audits are archived in compact_campaign_20261001/round175.
# Assembled-leaf lex refinement in round187 preserves the entire zero chart,
# maxQ16 and85 nonzeros, reducing L1 from293 to289.
TERNARY243_MERGED_CORRECTION_CELL=(
    2,4,-1,6,0,-1,3,16,4,6,4,0,
    6,3,4,2,-2,-2,-6,-5,-4,3,-3,6,3,-1,-3,-3,-12,-2,-5,
    6,-3,-2,1,1,-3,-11,5,-3,4,1,2,-4,0,0,-8,-5,2,-4,0,0,
    4,-4,-4,0,0,0,0,4,4,-3,5,4,0,0,-4,2,-3,0,-7,-1,3,-2,4,-2,4,-5,1)
TERNARY243_MERGED_CORRECTION_DECODER=(5,8,0,7,6,4,0,0,7,4,2,3,3)


@lru_cache(maxsize=1)
def ternary243_merged_correction_zero_bits():
    """Independently audit the complete tiny cell, without a solver."""
    prefix=set(ternary_alias_reuse_zero_bits());zeros=[];covered=set()
    for bits in itertools.product((0,1),repeat=12):
        a,b,c,d,e,f,g,mt,mu,z,h1,h2=bits
        s,t,u,v=1-2*a,b+c-1,d+e-1,f+g-1
        decoder=TERNARY243_MERGED_CORRECTION_DECODER
        valid=((a,b,c,d,e,mt,mu,z) in prefix and
            (decoder[0]+sum(w*b for w,b in zip(decoder[1:],bits))-s*(2*t*u+3*u*u+6*t*v))%9==0)
        energy=qubo_energy(TERNARY243_MERGED_CORRECTION_CELL,bits)
        if energy<0 or (not valid and energy<1):
            raise AssertionError('merged ternary cell failed exact entire-cube separation')
        if energy==0:
            zeros.append(bits);covered.add((a,t,u,v))
    expected=set(itertools.product((0,1),(-1,0,1),(-1,0,1),(-1,0,1)))
    if covered!=expected or len(zeros)!=64:
        raise AssertionError('merged ternary cell loses shared inverse semantic coverage')
    return tuple(zeros)


def direct_ternary243_merged_affine_unit_product_qubo(target:int=1):
    """Finite23-port unit inverse; offsets essential, not a uniform recurrence.

    X=s+3t+9u+27v+81w and
    Y=s-30t-9u-27v-81w+90*s*t^2+27*W (mod243).
    Mt supplies s*t^2=1-2a-b-c+2Mt. Nine copy penalties and the
    verified joint W cell provide256 raw zeros covering all162 unit pairs.
    """
    m=243;target%=m
    if math.gcd(target,m)!=1:
        raise ValueError('target must be a unit modulo243')
    raw=9;n=23;nodes=(*range(raw,raw+7),*range(18,23))
    left=(241,3,3,9,9,27,27,81,81)
    right=(34,123,69,153,99,216,216,162,162,126,108,54,81,81)
    problem=AffineModularMultiplicationProblem(m,target,124,left,target*130%m,
        tuple(target*w%m for w in right),_coverage_proved=True)
    linear=[1]*18+[0]*5;pairs={(i,raw+i):-2 for i in range(raw)}
    cell=TERNARY243_MERGED_CORRECTION_CELL
    for node,value in zip(nodes,cell[:12]):
        linear[node]+=value
    for (i,j),value in zip(itertools.combinations(nodes,2),cell[12:-1]):
        pairs[i,j]=pairs.get((i,j),0)+value
    q=_assemble_coefficients(n,0,linear,pairs,cell[-1]);witnesses=[];covered=set()
    for state in ternary243_merged_correction_zero_bits():
        for h,i in itertools.product((0,1),repeat=2):
            original=(*state[:7],h,i);bits=(*original,*original,*state[7:])
            semantic=problem.residues(bits)
            if semantic[0]*semantic[1]%m!=target or qubo_energy(q,bits)!=0:
                raise AssertionError('finite243 inverse polynomial or copy assembly failed')
            covered.add(semantic);witnesses.append((semantic,bits,()))
    if covered!={(u,target*pow(u,-1,m)%m) for u in range(m) if math.gcd(u,m)==1}:
        raise AssertionError('finite243 constructor omitted a unit inverse pair')
    return problem,ModularQuboEncoding(n=n,nsubs=0,coefficients=q,status='sat',
        message='finite solver-free weighted-correction ternary243 cell plus nine copy penalties',
        zero_witnesses=tuple(witnesses))


# Exact rechart H1'=H1+c-Mt; original constants stay unchanged for old proofs.
# This finite23-port chart lowers maxQ16to12/maxJ3to2.25, not a width lift.
TERNARY243_RECHARTED_CORRECTION_CELL=(
    2,4,0,6,0,-1,3,12,5,6,3,0,6,0,4,2,
    -2,-2,-3,-5,-4,3,-3,0,4,-1,-3,-3,-6,-3,-5,6,
    -3,-4,1,3,1,-8,7,-1,-4,5,3,-4,0,2,-9,-6,
    2,-4,0,0,4,-5,-4,0,0,0,-2,4,4,-2,4,0,
    0,0,-4,2,-5,-2,1,-5,4,-2,4,-2,4,-4,1)
TERNARY243_RECHARTED_CORRECTION_DECODER=(5,8,0,4,6,4,0,0,1,4,2,3,3)


@lru_cache(maxsize=1)
def ternary243_recharted_correction_zero_bits():
    """Integer-audit the recharted4096-word W cell, without a solver."""
    prefix=set(ternary_alias_reuse_zero_bits());zeros=[];covered=set()
    for bits in itertools.product((0,1),repeat=12):
        a,b,c,d,e,f,g,mt,mu,z,h1,h2=bits
        s,t,u,v=1-2*a,b+c-1,d+e-1,f+g-1
        decoder=TERNARY243_RECHARTED_CORRECTION_DECODER
        valid=((a,b,c,d,e,mt,mu,z) in prefix and
            (decoder[0]+sum(w*b for w,b in zip(decoder[1:],bits))-s*(2*t*u+3*u*u+6*t*v))%9==0)
        energy=qubo_energy(TERNARY243_RECHARTED_CORRECTION_CELL,bits)
        if energy<0 or (not valid and energy<1):
            raise AssertionError('recharted ternary cell failed entire integer cube separation')
        if energy==0:
            zeros.append(bits);covered.add((a,t,u,v))
    if covered!=set(itertools.product((0,1),(-1,0,1),(-1,0,1),(-1,0,1))) or len(zeros)!=64:
        raise AssertionError('recharted cell omitted a shared inverse semantic fiber')
    return tuple(zeros)


def direct_ternary243_recharted_affine_unit_product_qubo(target:int=1):
    """Preferred finite23-port leaf; H1'=H1+c-Mt, no added variable."""
    m=243;target%=m
    if math.gcd(target,m)!=1:
        raise ValueError('target must be a unit modulo243')
    raw=9;n=23;nodes=(*range(9,16),*range(18,23))
    left=(241,3,3,9,9,27,27,81,81)
    right=(34,123,231,153,99,216,216,162,162,207,108,54,81,81)
    problem=AffineModularMultiplicationProblem(m,target,124,left,target*130%m,
        tuple(target*w%m for w in right),_coverage_proved=True)
    linear=[1]*18+[0]*5;pairs={(i,raw+i):-2 for i in range(raw)}
    cell=TERNARY243_RECHARTED_CORRECTION_CELL
    for node,value in zip(nodes,cell[:12]):linear[node]+=value
    for (i,j),value in zip(itertools.combinations(nodes,2),cell[12:-1]):
        pairs[i,j]=pairs.get((i,j),0)+value
    q=_assemble_coefficients(n,0,linear,pairs,cell[-1]);witnesses=[];covered=set()
    for state in ternary243_recharted_correction_zero_bits():
        for h,i in itertools.product((0,1),repeat=2):
            raw_bits=(*state[:7],h,i);bits=(*raw_bits,*raw_bits,*state[7:])
            semantic=problem.residues(bits)
            if semantic[0]*semantic[1]%m!=target or qubo_energy(q,bits)!=0:
                raise AssertionError('recharted243 arithmetic or copy assembly failed')
            witnesses.append((semantic,bits,()));covered.add(semantic)
    if covered!={(u,target*pow(u,-1,m)%m) for u in range(m) if math.gcd(u,m)==1}:
        raise AssertionError('recharted243 constructor omitted a unit inverse pair')
    return problem,ModularQuboEncoding(n=n,nsubs=0,coefficients=q,status='sat',
        message='finite solver-free integer-state-recharted ternary243 leaf plus nine copy penalties',
        zero_witnesses=tuple(witnesses))


# Independently integer-audited 5-input/3-output relation, constant LAST.
# (1-2a)*(b+c-1)*(d+e-1) == u+v+w (mod3), ANY output alias.
# Discovered in round150; all256 rows checked, all32 input fibers covered.
TERNARY_MIXED_DIGIT_PRODUCT_CELL=(
    0,-3,6,1,-3,-3,5,6,
    0,0,0,0,1,-6,5,-5,-1,3,4,4,1,3,-1,-1,-4,-4,0,2,-2,-4,4,2,-2,0,-4,-4,3)


def ternary_mixed_digit_product_outputs():
    """Return the audited tiny cell's outputs; never call a coefficient solver."""
    outputs={}
    for bits in itertools.product((0,1),repeat=8):
        a,b,c,d,e=bits[:5]
        valid=((1-2*a)*(b+c-1)*(d+e-1)-sum(bits[5:]))%3==0
        energy=qubo_energy(TERNARY_MIXED_DIGIT_PRODUCT_CELL,bits)
        if energy<0 or (not valid and energy<1):
            raise AssertionError('mixed ternary cell failed integer cube audit')
        if energy==0:
            if bits[:5] in outputs:raise AssertionError('finite compiler requires the recorded unique cell outputs')
            outputs[bits[:5]]=bits[5:]
    if len(outputs)!=32:raise AssertionError('mixed ternary cell omitted an input fiber')
    return outputs


def direct_ternary81_compact_affine_unit_product_qubo(target:int=1):
    """Finite18-port alternative: replace four majority states with three.

    maxQ is minimized only over finite existing-copy placements and zero-word
    complement gauges of this VERIFIED cell assembly. This is not a global
    optimum or an arbitrary-width recurrence. The19-port maxQ3 compiler is
    preserved as the lower-coefficient alternative.
    """
    m=81;target%=m
    if math.gcd(target,m)!=1:raise ValueError('target must be a unit modulo81')
    raw=7;n=18;cell_outputs=ternary_mixed_digit_product_outputs()
    left=(79,3,3,9,9,27,27);right=(61,42,42,72,72,54,54,18,54,54,54)
    base_words=[]
    for bits in itertools.product((0,1),repeat=raw):
        state=(int(sum(bits[:3])>=2),*cell_outputs[bits[:5]])
        base_words.append((*bits,*bits,*state))
    # High two raw bits participate only in isolated copy penalties, whose
    # polynomial is unchanged by complementing BOTH copies.32 gauges suffice.
    gauges=[word for word in base_words if not word[5] and not word[6]]
    cell_pairs=list(itertools.combinations(range(8),2));best=None
    for placement in range(32):
        cell_nodes=(*(i+raw*((placement>>i)&1) for i in range(5)),15,16,17)
        for majority_placement in range(8):
            linear=[1]*14+[0]*4;pairs={(i,raw+i):-2 for i in range(raw)}
            def add_pair(i,j,value):
                pair=tuple(sorted((i,j)));pairs[pair]=pairs.get(pair,0)+value
            majority_nodes=tuple(i+raw*((majority_placement>>i)&1) for i in range(3))
            linear[14]+=3
            for i,j in itertools.combinations(majority_nodes,2):add_pair(i,j,1)
            for i in majority_nodes:add_pair(i,14,-2)
            for i,value in enumerate(TERNARY_MIXED_DIGIT_PRODUCT_CELL[:8]):linear[cell_nodes[i]]+=value
            for (i,j),value in zip(cell_pairs,TERNARY_MIXED_DIGIT_PRODUCT_CELL[8:-1]):
                if value:add_pair(cell_nodes[i],cell_nodes[j],value)
            constant=TERNARY_MIXED_DIGIT_PRODUCT_CELL[-1]
            for mask_bits in gauges:
                updated=list(linear);new_constant=constant+sum(v*b for v,b in zip(linear,mask_bits))
                signed=[1-2*b for b in mask_bits];new_pairs={}
                for (i,j),value in pairs.items():
                    updated[i]+=value*mask_bits[j];updated[j]+=value*mask_bits[i]
                    new_constant+=value*mask_bits[i]*mask_bits[j]
                    new_pairs[i,j]=value*signed[i]*signed[j]
                new_linear=[v*s for v,s in zip(updated,signed)]
                q=_assemble_coefficients(n,0,new_linear,new_pairs,new_constant)
                rank=(max(map(abs,q)),sum(v!=0 for v in q),sum(map(abs,q)))
                if best is None or rank<best[0]:best=(rank,q,mask_bits)
    _rank,q,mask_bits=best
    lo=(43+sum(w*b for w,b in zip(left,mask_bits[:raw])))%m
    ro=(76+sum(w*b for w,b in zip(right,mask_bits[raw:])))%m
    left=tuple(w*(1-2*b)%m for w,b in zip(left,mask_bits[:raw]))
    right=tuple(w*(1-2*b)%m for w,b in zip(right,mask_bits[raw:]))
    problem=AffineModularMultiplicationProblem(m,target,lo,left,target*ro%m,
        tuple(target*w%m for w in right),_coverage_proved=True)
    witnesses=[];covered=set()
    for word in base_words:
        bits=tuple(a^b for a,b in zip(word,mask_bits));semantic=problem.residues(bits)
        if semantic[0]*semantic[1]%m!=target or qubo_energy(q,bits)!=0:
            raise AssertionError('compact ternary81 inverse identity failed')
        witnesses.append((semantic,bits,()));covered.add(semantic)
    if covered!={(u,target*pow(u,-1,m)%m) for u in range(m) if math.gcd(u,m)==1}:
        raise AssertionError('compact ternary81 compiler omitted a unit inverse pair')
    return problem,ModularQuboEncoding(n=n,nsubs=0,coefficients=q,status='sat',
        message='finite ternary81 inverse plus one majority and one three-output mixed-digit cell',
        zero_witnesses=tuple(witnesses))


# This relation deliberately covers TRIT semantics, not every redundant bit
# code. Both majority coordinates and Z are exposed operand radix ports.
# Decoder: s*t*u == 1+a-c-e+2*Mt+2*Mu+Z (mod3).
TERNARY_ALIAS_REUSE_CELL=(
    0,1,0,1,0,5,6,7,
    2,1,2,2,-2,-3,-2,3,1,-1,-5,0,-2,-1,1,-4,4,-4,
    3,0,-5,-2,4,-5,-4,-3,0,0,0)


TERNARY_PRECISION_CARRY_DECODER=(1,-2,0,-1,0,-1,-1,-1,1,3)


def ternary_precision_carry_product_coefficients():
    """Compile an INTEGER signed-trit product on the existing ANY chart.

    H=Maj(a,Mt,Mu), and F=1-2a-c-e-Mt-Mu+Z+3H exactly. This upgrades
    precision with one existing-port majority cell, no coefficient solve.
    The input-alias contract is unchanged: independently sharing raw trit
    bits with another ANY cell is NOT automatically safe.
    """
    n=9;linear=[*TERNARY_ALIAS_REUSE_CELL[:8],0]
    pairs={pair:value for pair,value in zip(itertools.combinations(range(8),2),TERNARY_ALIAS_REUSE_CELL[8:-1])}
    linear[8]+=3;nodes=(0,5,6)
    for i,j in itertools.combinations(nodes,2):pairs[i,j]=pairs.get((i,j),0)+1
    for node in nodes:pairs[node,8]=pairs.get((node,8),0)-2
    return tuple(_assemble_coefficients(n,0,linear,pairs,TERNARY_ALIAS_REUSE_CELL[-1]))


def ternary_precision_carry_zero_bits():
    """Independently audit all512 words and the exact integer decoder."""
    q=ternary_precision_carry_product_coefficients();old=set(ternary_alias_reuse_zero_bits())
    zeros=[];covered=set()
    for bits in itertools.product((0,1),repeat=9):
        a,b,c,d,e,mt,mu,z,h=bits
        correct=bits[:8] in old and h==int(a+mt+mu>=2)
        energy=qubo_energy(q,bits)
        if energy<0 or (not correct and energy<1) or (correct and energy):
            raise AssertionError('precision-carry circuit failed entire integer cube audit')
        if energy==0:
            target=(1-2*a)*(b+c-1)*(d+e-1)
            decoded=TERNARY_PRECISION_CARRY_DECODER[0]+sum(v*x for v,x in zip(TERNARY_PRECISION_CARRY_DECODER[1:],bits))
            if target!=decoded:raise AssertionError('precision-carry INTEGER identity failed')
            zeros.append(bits);covered.add((a,b+c-1,d+e-1))
    if len(zeros)!=22 or len(covered)!=18:raise AssertionError('precision-carry cell omitted a trit semantic')
    return tuple(zeros)


def ternary_alias_reuse_zero_bits():
    """Audit all256 words and all18(a,t,u) groups, retaining ANY raw alias."""
    zeros=[];covered=set()
    for bits in itertools.product((0,1),repeat=8):
        a,b,c,d,e,mt,mu,z=bits
        t=b+c-1;u=d+e-1
        valid=(mt==int(a+b+c>=2) and mu==int(a+d+e>=2)
            and ((1-2*a)*t*u-(1+a-c-e+2*mt+2*mu+z))%3==0)
        energy=qubo_energy(TERNARY_ALIAS_REUSE_CELL,bits)
        if energy<0 or (not valid and energy<1):
            raise AssertionError('alias-reuse cell failed integer cube audit')
        if energy==0:
            zeros.append(bits);covered.add((a,t,u))
    if covered!=set(itertools.product((0,1),(-1,0,1),(-1,0,1))):
        raise AssertionError('alias-reuse cell omitted a trit semantic fiber')
    if len(zeros)!=22:raise AssertionError('recorded alias-reuse zero chart changed')
    return tuple(zeros)


def direct_ternary81_alias_affine_unit_product_qubo(target:int=1):
    """Compile a17-port finite81 leaf, allowing redundant trit codes to fail.

    Every unit inverse pair has a zero, but not every raw input bit pattern
    does. This is a relational leaf, not an arbitrary-input product circuit.
    The mod3 decoder is NOT an exact integer product or a uniform lift.
    """
    m=81;target%=m
    if math.gcd(target,m)!=1:raise ValueError('target must be a unit modulo81')
    raw=7;n=17;cell_zeros=ternary_alias_reuse_zero_bits()
    left=(79,3,3,9,9,27,27);right=(34,42,69,72,18,54,54,45,27,54)
    base_words=[];gauges=[]
    for cell_bits in cell_zeros:
        for high in itertools.product((0,1),repeat=2):
            bits=(*cell_bits[:5],*high)
            word=(*bits,*bits,*cell_bits[5:]);base_words.append(word)
            if high==(0,0):gauges.append(word)
    best=None
    for placement in range(32):
        nodes=(*(i+raw*((placement>>i)&1) for i in range(5)),14,15,16)
        linear=[1]*14+[0]*3;pairs={(i,raw+i):-2 for i in range(raw)}
        for i,value in enumerate(TERNARY_ALIAS_REUSE_CELL[:8]):linear[nodes[i]]+=value
        for (i,j),value in zip(itertools.combinations(range(8),2),TERNARY_ALIAS_REUSE_CELL[8:-1]):
            if value:
                key=tuple(sorted((nodes[i],nodes[j])));pairs[key]=pairs.get(key,0)+value
        for mask_bits in gauges:
            updated=list(linear);constant=TERNARY_ALIAS_REUSE_CELL[-1]+sum(v*b for v,b in zip(linear,mask_bits))
            signs=[1-2*b for b in mask_bits];new_pairs={}
            for (i,j),value in pairs.items():
                updated[i]+=value*mask_bits[j];updated[j]+=value*mask_bits[i]
                constant+=value*mask_bits[i]*mask_bits[j]
                new_pairs[i,j]=value*signs[i]*signs[j]
            q=_assemble_coefficients(n,0,[v*s for v,s in zip(updated,signs)],new_pairs,constant)
            rank=(max(map(abs,q)),sum(v!=0 for v in q),sum(map(abs,q)))
            if best is None or rank<best[0]:best=(rank,q,mask_bits)
    _rank,q,mask_bits=best
    lo=(43+sum(w*b for w,b in zip(left,mask_bits[:raw])))%m
    ro=(49+sum(w*b for w,b in zip(right,mask_bits[raw:])))%m
    left=tuple(w*(1-2*b)%m for w,b in zip(left,mask_bits[:raw]))
    right=tuple(w*(1-2*b)%m for w,b in zip(right,mask_bits[raw:]))
    problem=AffineModularMultiplicationProblem(m,target,lo,left,target*ro%m,
        tuple(target*w%m for w in right),_coverage_proved=True)
    witnesses=[];covered=set()
    for word in base_words:
        bits=tuple(a^b for a,b in zip(word,mask_bits));semantic=problem.residues(bits)
        if semantic[0]*semantic[1]%m!=target or qubo_energy(q,bits)!=0:
            raise AssertionError('alias-aware ternary81 inverse identity failed')
        witnesses.append((semantic,bits,()));covered.add(semantic)
    if covered!={(u,target*pow(u,-1,m)%m) for u in range(m) if math.gcd(u,m)==1}:
        raise AssertionError('alias-aware ternary81 compiler omitted a unit inverse pair')
    return problem,ModularQuboEncoding(n=n,nsubs=0,coefficients=q,status='sat',
        message='finite ternary81 inverse plus an ANY-trit-alias majority-reuse cell',
        zero_witnesses=tuple(witnesses))
