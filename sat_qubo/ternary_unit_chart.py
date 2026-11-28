"""Small solver-free affine unit charts, with redundant semantic aliases."""
from .shared_inverse_leaf import verify_shared_leaf, metrics, restrict_coefficients, complement_shared_leaf
from .modular_cache import _zero_auxiliary_vector
from itertools import combinations


def free_signed_unit9_leaf():
    """All8 Boolean words encode the6 inverse pairs modulo9, at zero energy.

    With s=1-2z and u=x-y, A=s+3u and B=s-3u satisfy AB=1-9u^2.
    The two zero encodings of u are deliberately BOTH legal. Three physical
    bits are optimal by cardinality: two bits cannot cover six distinct pairs.
    This is a finite mod9 constructor, not an all-width unit-inverse family.
    """
    leaf=dict(modulus=9,target=1,variables=3,auxiliary_bits=0,
        left_offset=1,left_weights=(7,3,6),right_offset=1,right_weights=(7,6,3),
        coefficients=(0,)*7,source_variables=8,
        source_variable_count_meaning='equivalent disjoint COPY-and-two-offset realization;not a source radix row',
        interface='two_overlapping_linear_residue_decoders',legacy_disjoint_radix_entry=False,
        construction_type='solver_free_signed_unit9_affine_cube',
        physical_information_lower_bound=3,physical_variable_minimum_proved=True,
        uniform_linear_recurrence_proved=False)
    leaf['verification']=verify_shared_leaf(leaf);leaf['metrics']=metrics(leaf)
    if leaf['verification']['unit_pairs']!=6 or len(leaf['verification']['all_zero_words'])!=8:
        raise ValueError('signed unit9 cube failed exact semantic verification')
    return leaf


def compact_signed_unit27_leaf():
    """Optimal five-coordinate unit27 chart with a single maxQ1 relation.

    Let s=1-2a,t=b-c,u=d-e. On E=a-ab-ac+bc=0, each (s,t) has a
    representative and s*t^2=b+c-2a. Therefore
      X=s+3t+9u,
      Y=s-3t+9*(b+c-2a-u)
    are inverse modulo27. E is nonnegative on all8 low-bit assignments;
    it admits6 codes, and the two high bits supply every high trit. All32
    words are audited, including the8 deliberately invalid raw codes.
    Five coordinates meet the information bound ceil(log2(phi(27)))=5.
    """
    n=5; q=[0]*(n*(n+1)//2+1);q[0]=1
    at=n
    for i in range(n):
        for j in range(i+1,n):
            q[at]=-1 if(i,j)in((0,1),(0,2))else(1 if(i,j)==(1,2)else 0);at+=1
    leaf=dict(modulus=27,target=1,variables=n,auxiliary_bits=0,
        left_offset=1,left_weights=(25,3,24,9,18),
        right_offset=1,right_weights=(7,6,12,18,9),coefficients=tuple(q),
        source_variables=12,
        source_variable_count_meaning='equivalent zero-offset disjoint COPY-and-two-offset realization',
        interface='two_overlapping_linear_residue_decoders',legacy_disjoint_radix_entry=False,
        construction_type='signed_ternary_square_with_existing_input_coordinate_reuse',
        physical_information_lower_bound=5,physical_variable_minimum_proved=True,
        coefficient_minimum_for_this_integer_decoder_chart=1,
        global_coefficient_minimality_proved=False,uniform_linear_recurrence_proved=False)
    leaf['verification']=verify_shared_leaf(leaf);leaf['metrics']=metrics(leaf)
    if leaf['verification']['unit_pairs']!=18 or len(leaf['verification']['all_zero_words'])!=24:
        raise ValueError('compact signed unit27 chart failed exact semantic verification')
    return leaf


UNIT81_MIDPOINT_PROGRAM=(
    ((0,1,7),(0,0,1),2),
    ((0,3,7),(0,1,1),1),
    ((0,4,8),(0,0,0),1),
    ((2,3,7),(0,0,0),1),
    ((2,3,8),(0,1,1),1),
    ((2,4,7),(0,0,0),1),
    ((0,1,2,3,8),(0,0,0,1,1),1),
    ((1,2,4,7,8),(0,0,1,1,1),1))


def canonical_unit81_state_bits(low_bits):
    """Two MAJ5 gates on the promised five-bit signed-ternary input code.

    The input domain is NAE(a,b,c) AND NAE(a,NOT d,e). These18 codes
    represent the18 units modulo27 uniquely. This is a finite promised-input
    circuit, not a claim that arbitrary QUBO constraints evaluate as a DAG.
    """
    if len(low_bits)!=5 or any(b not in(0,1)for b in low_bits):
        raise ValueError('five Boolean canonical trit-code ports required')
    a,b,c,d,e=low_bits
    if len({a,b,c})==1 or len({a,1-d,e})==1:
        raise ValueError('input is outside the canonical signed-ternary code')
    h=int(a+b+(1-c)+(1-d)+(1-e)>=3)
    i=int(b+c+(1-d)+(1-e)+(1-h)>=3)
    return h,i


def canonical_unit27_parent_leaf():
    """A five-bit Q1 parent with ONE zero per unit, not the NNZ-best parent.

    NAE(a,b,c)+NAE(a,NOT d,e) gives18 canonical codes. The ordinary27
    default has fewer nonzeros and24 aliases, and must NOT be replaced by
    this research parent. This code face is the input promise of the81
    two-MAJ5 circuit, demonstrating why useful parent portfolios matter.
    """
    q=tuple(_zero_auxiliary_vector(1,[-1,-1,-1,1,0],{
        (0,1):1,(0,2):1,(1,2):1,(0,3):-1,(0,4):1,(3,4):-1}))
    leaf=dict(modulus=27,target=1,variables=5,auxiliary_bits=0,
        left_offset=17,left_weights=(2,24,3,9,9),
        right_offset=17,right_weights=(20,12,6,18,18),coefficients=q,
        source_variables=12,
        source_variable_count_meaning='equivalent zero-offset disjoint COPY-and-two-offset realization',
        interface='two_overlapping_linear_residue_decoders',legacy_disjoint_radix_entry=False,
        construction_type='two_signed_NAE3_canonical_trit_code_parent',
        physical_information_lower_bound=5,physical_variable_minimum_proved=True,
        research_parent_NOT_a_replacement_for_the_lower_NNZ_default=True,
        uniform_linear_recurrence_proved=False)
    leaf['verification']=verify_shared_leaf(leaf);leaf['metrics']=metrics(leaf)
    if leaf['verification']['unit_pairs']!=18 or len(leaf['verification']['all_zero_words'])!=18:
        raise ValueError('canonical27 parent failed its bijective zero-code check')
    return leaf


def encode_unit81(value):
    """Construct a nine-port witness by trit extraction and two MAJ5 gates.

    No inverse oracle, lookup table or QUBO solve is used. The RIGHT affine
    decoder of midpoint_unit81_leaf then gives value**(-1) modulo81. This
    is a finite81 circuit, not an arbitrary-power inversion algorithm.
    """
    if type(value)is not int or not 0<=value<81 or value%3==0:
        raise ValueError('canonical unit residue modulo81 required')
    s=1 if value%3==1 else-1;a=(s+1)//2;quotient=(value-s)//3;trits=[]
    for _ in range(3):
        t=quotient%3;t=t if t!=2 else-1;trits.append(t);quotient=(quotient-t)//3
    t,u,v=trits
    b,c=(1,0)if t==-1 else((0,1)if t==1 else(1-a,1-a))
    d,e=(0,0)if u==-1 else((1,1)if u==1 else(a,1-a))
    f,g=(1,0)if v==-1 else((0,1)if v==1 else(0,0))
    h,i=canonical_unit81_state_bits((a,b,c,d,e))
    return a,b,c,d,e,f,g,h,i


def unit81_product_precision_certificate():
    """Exact fixed-basis reason the two current states cannot just lift.

    On the18 canonical input codes, s*t*u has a UNIQUE affine readout
    modulo3 in (1,a,b,c,d,e,h,i), but NO affine readout modulo9. Return
    an explicit left inverse over F3 and a left-null defect witness. This
    concerns only these existing coordinates, not other radix/state families.
    """
    inputs=canonical_unit27_parent_leaf()['verification']['all_zero_words']
    B=[];target=[]
    for raw in inputs:
        bits=[raw>>i&1 for i in range(5)];h,i=canonical_unit81_state_bits(bits)
        B.append([1,*bits,h,i]);a,b,c,d,e=bits
        target.append((2*a-1)*(c-b)*(d+e-1))
    rows=len(B);columns=8
    augmented=[[v%3 for v in row]+[int(i==j)for j in range(rows)]for i,row in enumerate(B)]
    pivot=0
    for column in range(columns):
        found=next((r for r in range(pivot,rows)if augmented[r][column]),None)
        if found is None:raise ValueError('fixed coordinate basis lost full F3 column rank')
        augmented[pivot],augmented[found]=augmented[found],augmented[pivot]
        scale=pow(augmented[pivot][column],-1,3)
        augmented[pivot]=[v*scale%3 for v in augmented[pivot]]
        for r in range(rows):
            if r==pivot:continue
            coefficient=augmented[r][column]
            augmented[r]=[(a-coefficient*b)%3 for a,b in zip(augmented[r],augmented[pivot])]
        pivot+=1
    left_inverse=[row[columns:]for row in augmented[:columns]]
    affine=[sum(a*b for a,b in zip(row,target))%3 for row in left_inverse]
    difference=[v-sum(a*b for a,b in zip(row,affine))for row,v in zip(B,target)]
    if any(v%3 for v in difference):raise ValueError('mod3 product readout disappeared')
    defect=[v//3%3 for v in difference]
    witness=next((row[columns:]for row in augmented[columns:]
        if sum(a*b for a,b in zip(row[columns:],defect))%3),None)
    if witness is None:raise ValueError('fixed-state product now lifts modulo9; old obstruction no longer applies')
    if(any(sum(w*row[j]for w,row in zip(witness,B))%3 for j in range(columns))
            or not sum(w*r for w,r in zip(witness,defect))%3):raise ValueError('exact left-null witness failed')
    return dict(status='exact_fixed_coordinate_affine_product_mod9_lift_obstruction',
        input_words=inputs,coordinate_order=('1','a','b','c','d','e','h','i'),
        matrix=B,target_integer_product=target,left_inverse_mod3=left_inverse,
        unique_affine_product_mod3=affine,mod3_lift_defect=defect,left_null_witness_mod3=witness,
        witness_defect_pairing_mod3=sum(w*r for w,r in zip(witness,defect))%3,
        proof='Any mod9 coefficients reduce to the unique mod3 vector; their next digit would solve B*z=defect mod3,contradicted by the left-null witness.',
        scope='only the current five raw input coordinates and two promised MAJ5 states',
        new_coordinates_or_different_radices_NOT_excluded=True,uniform_linear_compiler_NOT_disproved=True)


def signed_trit_product_states(low_bits):
    """Three bounded-fanin states give an EXACT signed integer trit product.

    On the canonical code, s=2a-1,t=c-b,u=d+e-1. With the two MAJ5
    states h,i and C=MAJ3(a,NOT c,e),
      s*t*u = -1-a+c-e-h+i+3*C,
    as an integer, not merely modulo3. The new MAJ3 carry repairs the
    fixed-basis precision obstruction exported above.
    """
    h,i=canonical_unit81_state_bits(low_bits);a,b,c,d,e=low_bits
    carry=int(a+(1-c)+e>=2)
    if(2*a-1)*(c-b)*(d+e-1)!=-1-a+c-e-h+i+3*carry:
        raise ValueError('exact signed-trit product identity failed')
    return h,i,carry


def _embed_quadratic(q,ports,n):
    return restrict_coefficients(q,[(i,0,1)for i in ports],n)


def _product_core7():
    source=midpoint_unit81_leaf()
    aliases=[(i,0,1)for i in range(5)]+[(None,0,0),(None,0,0),(5,0,1),(6,0,1)]
    return restrict_coefficients(source['coefficients'],aliases,7)


def _carry_majority4():
    # Output C=MAJ3(a,NOT c,e), in the order a,c,e,C.
    return tuple(_zero_auxiliary_vector(0,[1,0,1,1],{
        (0,1):-1,(0,2):1,(0,3):-2,(1,2):-1,(1,3):2,(2,3):-2}))


def _scalar_quadratic(q,n,word):
    b=[word>>i&1 for i in range(n)]
    return q[-1]+sum(c*z for c,z in zip(q[:n],b))+sum(
        c*b[i]*b[j]for(i,j),c in zip(combinations(range(n),2),q[n:-1]))


def signed_trit_product_cell():
    """Eight literal ports: five coded inputs, three explicit output states.

    A reusable, fully cube-verified relation cell, not a general arbitrary
    integer-affine substitution rule. All state ports participate in the
    exact product readout; there are no hidden internal coordinates.
    """
    q1=_embed_quadratic(_product_core7(),tuple(range(7)),8)
    q2=_embed_quadratic(_carry_majority4(),(0,2,4,7),8)
    q=tuple(a+b for a,b in zip(q1,q2));zeros=[]
    for word in range(256):
        b=[word>>i&1 for i in range(8)];a,x,c,d,e=b[:5]
        domain=len({a,x,c})>1 and len({a,1-d,e})>1
        expected=domain and tuple(b[5:])==signed_trit_product_states(b[:5])
        E=_scalar_quadratic(q,8,word)
        if E<0 or(E==0)!=expected:raise ValueError('signed-trit cell failed its complete Boolean cube')
        if not E:zeros.append(word)
    return dict(variables=8,input_ports=(0,1,2,3,4),output_state_ports=(5,6,7),
        coefficients=q,product_offset=-1,product_weights=(-1,0,1,0,-1,-1,1,3),
        output_state_bits=3,hidden_coordinates=0,maxQ=max(map(abs,q)),
        nnz=sum(bool(v)for v in q),L1=sum(map(abs,q)),
        full_cube_assignments_verified=256,all_zero_words=zeros,
        formula='s*t*u=-1-a+c-e-h+i+3*MAJ3(a,NOT c,e)',
        input_domain_promise_enforced_by_energy=True,arbitrary_affine_substitution_NOT_claimed=True)


def midpoint_unit243_leaf(*,gauge=True):
    """Finite14-coordinate inverse243: four MAJ5 gates and one MAJ3 carry.

    Use s=2a-1,t=c-b,u=d+e-1,v=f+g-1,w=k-j and
      X=s+3t+9u+27v+81w,
      Y=s-30t-9u-27v-81w+90*s*t^2+81*s*u^2
        +54*s*t*u+162*s*t*v   (mod243).
    The squares are affine on the canonical trit domains. The tu product
    is exact via the MAJ3 carry; tv is needed only modulo3. Share ONE
    NAE(a,b,c) penalty instead of charging it in both product cells.
    This is a finite constructor, not an all-exponent linear recurrence.
    """
    core=_product_core7();prefix=tuple(_zero_auxiliary_vector(1,[-1,-1,-1],{
        (0,1):1,(0,2):1,(1,2):1}))
    prefix7=_embed_quadratic(prefix,(0,1,2),7)
    residual=tuple(a-b for a,b in zip(core,prefix7))
    if any(_scalar_quadratic(residual,7,w)<0 for w in range(128)):
        raise ValueError('shared-prefix subtraction is not Boolean-nonnegative')
    pieces=[_embed_quadratic(core,(0,1,2,3,4,9,10),14),
            _embed_quadratic(core,(0,1,2,5,6,12,13),14),
            tuple(-v for v in _embed_quadratic(prefix,(0,1,2),14)),
            _embed_quadratic(_carry_majority4(),(0,2,4,11),14)]
    q=tuple(sum(row)for row in zip(*pieces))
    leaf=dict(modulus=243,target=1,variables=14,auxiliary_bits=0,
        left_offset=206,left_weights=(2,240,3,9,9,27,27,162,81,0,0,0,0,0),
        right_offset=44,right_weights=(128,120,33,153,18,216,54,81,162,189,54,162,81,162),
        coefficients=q,source_variables=23,
        source_variable_count_meaning='equivalent affine disjoint COPY realization; both offsets retained',
        equivalent_zero_offset_copy_variables=25,
        interface='two_overlapping_linear_residue_decoders',legacy_disjoint_radix_entry=False,
        construction_type='finite_signed_trit_product_circuit_with_shared_prefix',
        product_cell_ports=((0,1,2,3,4,9,10),(0,1,2,5,6,12,13)),
        carry_cell_ports=(0,2,4,11),shared_prefix_ports=(0,1,2),
        prefix_residual_nonnegative_assignments_checked=128,
        constructive_gate_counts=dict(MAJ5=4,MAJ3=1),energy_free_high_input_ports=(7,8),
        circuit_and_cell_coordinates_are_before_selected_complement=True,
        global_minimality_proved=False,global_coefficient_minimality_proved=False,
        uniform_linear_recurrence_proved=False)
    if gauge:leaf=complement_shared_leaf(leaf,1<<12)
    leaf['verification']=verify_shared_leaf(leaf);leaf['metrics']=metrics(leaf)
    if(leaf['verification']['unit_pairs']!=162 or len(leaf['verification']['all_zero_words'])!=216
            or leaf['metrics']['maxQ']!=5 or leaf['metrics']['quadratic_terms']!=36):
        raise ValueError('finite circuit243 constructor failed full-cube audit')
    return leaf


def encode_unit243(value,*,gauge=True):
    """Solver-free finite243 witness from trits and five small majority gates."""
    if type(value)is not int or not 0<=value<243 or value%3==0:
        raise ValueError('canonical unit residue modulo243 required')
    s=1 if value%3==1 else-1;a=(s+1)//2;quotient=(value-s)//3;digits=[]
    for _ in range(4):
        t=quotient%3;t=t if t!=2 else-1;digits.append(t);quotient=(quotient-t)//3
    t,u,v,w=digits
    b,c=(1,0)if t==-1 else((0,1)if t==1 else(1-a,1-a))
    d,e=(0,0)if u==-1 else((1,1)if u==1 else(a,1-a))
    f,g=(0,0)if v==-1 else((1,1)if v==1 else(a,1-a))
    j,k=(1,0)if w==-1 else((0,1)if w==1 else(0,0))
    h1,i1,C=signed_trit_product_states((a,b,c,d,e))
    h2,i2=canonical_unit81_state_bits((a,b,c,f,g))
    result=[a,b,c,d,e,f,g,j,k,h1,i1,C,h2,i2]
    if gauge:result[12]^=1
    return tuple(result)


def signed_trit_square_product_state(low_bits):
    """One MAJ3 gives the next carry readout t^2*u modulo3.

    With the existing exact product states h,i,C, let G=MAJ3(a,b,e).
      t^2*u = -1+a-b+c+e-h-i+C+G  (mod3).
    This adds ONE explicit state, not an inverse oracle or hidden variable.
    """
    h,i,C=signed_trit_product_states(low_bits);a,b,c,d,e=low_bits
    G=int(a+b+e>=2)
    if((c-b)**2*(d+e-1)-(-1+a-b+c+e-h-i+C+G))%3:
        raise ValueError('signed square-product carry identity failed')
    return G


def collective_ternary_precision_bits(low_bits):
    """Two coordinates replace THREE precision carries for the mod729 readout.

    For two canonical products sharing (a,b,c), let C1,C2 be their exact
    MAJ3 carries and G=MAJ3(a,b,e). Then P=C1 and Q=1+C1-C2-G are Boolean,
    and -C1+6*C2-3*G = 6+5*P+3*Q (mod9). No inverse oracle is used.
    This is a local carry-compression identity, not an all-width recurrence.
    """
    if len(low_bits)!=7:raise ValueError('seven canonical signed-trit input ports required')
    a,b,c,d,e,f,g=low_bits
    _h1,_i1,C1=signed_trit_product_states((a,b,c,d,e))
    _h2,_i2,C2=signed_trit_product_states((a,b,c,f,g))
    G=signed_trit_square_product_state((a,b,c,d,e))
    P=C1;Q=1+C1-C2-G
    if Q not in(0,1)or(-C1+6*C2-3*G-(6+5*P+3*Q))%9:
        raise ValueError('collective two-state precision identity failed')
    return P,Q


def collective_ternary_precision_cell():
    """Thirteen-port relation retiring Ctv and G collectively, with one new Q.

    Order a,b,c,d,e,f,g,h1,i1,h2,i2,P,Q. The input promise and the four
    existing MAJ5 states are ENFORCED by this nonnegative energy. All8192
    words are checked. There are54 zeros, no hidden carry coordinates.
    The finite coefficient vector was found after feasibility, by LP/ILP.
    Reusing this technology cell does not need an optimizer.
    """
    q=(6,2,0,0,0,0,-3,1,0,-2,6,4,-3,
        6,-1,-4,3,-4,1,-3,-3,-4,-1,-6,4,2,-1,0,-1,-1,-2,-2,-2,-5,-3,5,
        0,-1,-1,1,1,-1,2,-4,2,0,-1,0,0,3,3,0,-1,1,0,0,0,1,0,0,0,-3,1,
        0,0,0,4,2,0,0,0,0,3,1,0,1,0,0,0,-1,-1,0,-1,4,0,0,0,1,0,-3,-2,6)
    zeros=[]
    for word in range(8192):
        b=[word>>i&1 for i in range(13)];a,x,c,d,e,f,g=b[:7]
        domain=len({a,x,c})>1 and len({a,1-d,e})>1 and len({a,1-f,g})>1
        expected=(domain and tuple(b[7:9])==canonical_unit81_state_bits((a,x,c,d,e))
            and tuple(b[9:11])==canonical_unit81_state_bits((a,x,c,f,g))
            and tuple(b[11:])==collective_ternary_precision_bits(b[:7]))
        E=_scalar_quadratic(q,13,word)
        if E<0 or(E==0)!=expected:raise ValueError('collective precision cell failed its complete Boolean cube')
        if not E:zeros.append(word)
    if len(zeros)!=54:raise ValueError('collective precision cell lost a canonical input triple')
    P=(0,)*12+(1,0,0);Q=(1,)+(0,)*11+(1,-1,-1)
    return dict(variables=13,coefficients=q,decoder_mod9=(6,)+(0,)*11+(5,3),
        output_basis_coefficients=(P,Q),output_state_ports=(11,12),hidden_coordinates=0,
        all_zero_words=zeros,full_cube_assignments_checked=8192,
        input_promise_and_existing_MAJ5_states_enforced=True,
        precision_identity='H=-Ctu+6*Ctv-3*G=6+5*P+3*Q mod9; Q=1+Ctu-Ctv-G',
        primitive_gate_DAG_NOT_claimed=True)


def _unit729_unverified_record():
    """Internal algebraic assembly; callers MUST perform full-cube auditing."""
    n=22;core=_product_core7()
    prefix=tuple(_zero_auxiliary_vector(1,[-1,-1,-1],{(0,1):1,(0,2):1,(1,2):1}))
    prefix7=_embed_quadratic(prefix,(0,1,2),7)
    if any(_scalar_quadratic(tuple(a-b for a,b in zip(core,prefix7)),7,w)<0 for w in range(128)):
        raise ValueError('shared prefix residual lost global nonnegativity')
    pieces=[_embed_quadratic(core,(0,1,2,3,4,11,12),n),
        _embed_quadratic(_carry_majority4(),(0,2,4,13),n),
        _embed_quadratic(core,(0,1,2,5,6,14,15),n),
        _embed_quadratic(_carry_majority4(),(0,2,6,16),n),
        _embed_quadratic(core,(0,1,2,7,8,17,18),n),
        restrict_coefficients(core,((0,0,1),(3,1,-1),(4,0,1),(5,0,1),(6,0,1),(19,0,1),(20,0,1)),n),
        tuple(-2*v for v in _embed_quadratic(prefix,(0,1,2),n))]
    majority=tuple(_zero_auxiliary_vector(0,[0,0,0,3],{
        (0,1):1,(0,2):1,(1,2):1,(0,3):-2,(1,3):-2,(2,3):-2}))
    pieces.append(_embed_quadratic(majority,(0,1,4,21),n))
    q=tuple(map(sum,zip(*pieces)))
    # Integer inverse series truncated at valuation6. All port mappings
    # remain literal/complement substitutions, never general affine Boolean
    # substitutions into a technology cell.
    left=[2,-3,3,9,9,27,27,81,81,-243,243]+[0]*11;lo=-118
    right=[2,273,-273,-9,-9,-27,-27,-81,-81,243,-243]+[0]*11;ro=116
    def add(scale,constant,terms):
        nonlocal ro
        ro+=scale*constant
        for port,weight in terms.items():right[port]+=scale*weight
    add(90,-2,{0:2,1:1,2:1})       # s*t^2
    add(81,-1,{0:2,3:-1,4:1})      # s*u^2
    add(297,-1,{0:-1,2:1,4:-1,11:-1,12:1,13:3}) # exact s*t*u
    add(162,-1,{0:-1,2:1,6:-1,14:-1,15:1,16:3}) # exact s*t*v
    add(486,-1,{0:-1,2:1,8:-1,17:-1,18:1})       # s*t*w mod3
    add(486,-1,{0:-1,4:1,6:-1,19:-1,20:1})       # s*u*v mod3
    add(-243,-1,{0:1,1:-1,2:1,4:1,11:-1,12:-1,13:1,21:1}) # t^2*u mod3
    left=tuple(w%729 for w in left);right=tuple(w%729 for w in right)
    auxiliaries=sum(not a and not b for a,b in zip(left,right))
    if auxiliaries:raise ValueError('finite729 assembly contains a hidden auxiliary')
    return dict(modulus=729,target=1,variables=n,auxiliary_bits=0,
        left_offset=lo%729,left_weights=left,right_offset=ro%729,right_weights=right,coefficients=q,
        source_variables=sum(bool(w)for w in left)+sum(bool(w)for w in right),
        source_variable_count_meaning='equivalent affine disjoint COPY realization; both offsets retained',
        interface='two_overlapping_linear_residue_decoders',legacy_disjoint_radix_entry=False,
        construction_type='finite_signed_trit_product_and_square_product_circuit729',
        constructive_gate_counts=dict(MAJ5=8,MAJ3=3),
        energy_free_high_input_ports=(9,10),
        product_core_ports=((0,1,2,3,4,11,12),(0,1,2,5,6,14,15),(0,1,2,7,8,17,18)),
        complemented_product_core_ports=((0,0),(3,1),(4,0),(5,0),(6,0),(19,0),(20,0)),
        precision_carry_ports=((0,2,4,13),(0,2,6,16)),square_product_carry_ports=(0,1,4,21),
        shared_prefix_ports=(0,1,2),shared_prefix_duplicates_removed=2,
        circuit_and_cell_coordinates_are_before_selected_complement=True,
        global_minimality_proved=False,global_coefficient_minimality_proved=False,
        uniform_linear_recurrence_proved=False)


def coupled_signed_trit_products_cell():
    """A verified12-port, five-output relation cell recovered from Q3 unit243.

    Raw order a,b,c,d,e,f,g,h1,i1,C1,h2,i2. The two product graphs share
    their coded first trit. This is one coupled separator, NOT a sum of
    independent gate penalties. The raw chart has maxQ5; complementing
    h2 gives maxQ3. No hidden coordinates. The 4096-word cube is checked.
    """
    q=(5,5,2,2,-1,0,-2,-1,1,1,-1,-1,
        3,0,-2,1,-3,1,-2,-2,-3,-2,-1,2,-1,-1,-2,-1,-2,-2,-1,-2,-3,-3,
        0,-1,-1,2,-3,3,0,-3,0,0,0,2,2,-2,0,0,0,0,2,1,-1,0,0,0,0,0,0,
        3,3,0,0,0,2,3,0,0,0,0,3,-1,0,-1,0,3,4)
    zeros=[]
    for word in range(4096):
        b=[word>>i&1 for i in range(12)];a,x,c,d,e,f,g=b[:7]
        domain=len({a,x,c})>1 and len({a,1-d,e})>1 and len({a,1-f,g})>1
        expected=(domain and tuple(b[7:10])==signed_trit_product_states(b[:5])
            and tuple(b[10:])==canonical_unit81_state_bits((a,x,c,f,g)))
        E=_scalar_quadratic(q,12,word)
        if E<0 or(E==0)!=expected:raise ValueError('coupled product cell failed its complete cube')
        if not E:zeros.append(word)
    if len(zeros)!=54:raise ValueError('coupled product cell lost a coded trit triple')
    return dict(variables=12,input_ports=tuple(range(7)),output_state_ports=(7,8,9,10,11),
        hidden_coordinates=0,coefficients=q,all_zero_words=zeros,
        full_cube_assignments_checked=4096,independent_gate_energy_decomposition_NOT_claimed=True,
        first_product_exact_integer=True,second_product_modulus=3,
        source='finite_mod243_Q3_separator_restricted_to_its_twelve_low_ports')


def _unit729_coupled_unverified_record():
    """Use a coupled two-product cell and a promised-input MAJ resubstitution."""
    leaf=_unit729_unverified_record();n=22;core=_product_core7()
    block=coupled_signed_trit_products_cell()
    prefix=tuple(_zero_auxiliary_vector(1,[-1,-1,-1],{(0,1):1,(0,2):1,(1,2):1}))
    majority=tuple(_zero_auxiliary_vector(0,[0,0,0,3],{
        (0,1):1,(0,2):1,(1,2):1,(0,3):-2,(1,3):-2,(2,3):-2}))
    pieces=[_embed_quadratic(block['coefficients'],(0,1,2,3,4,5,6,11,12,13,14,15),n),
        _embed_quadratic(_carry_majority4(),(0,2,6,16),n),
        tuple(a-b for a,b in zip(_embed_quadratic(core,(0,1,2,7,8,17,18),n),_embed_quadratic(prefix,(0,1,2),n))),
        restrict_coefficients(core,((0,0,1),(3,1,-1),(4,0,1),(5,0,1),(6,0,1),(19,0,1),(20,0,1)),n),
        _embed_quadratic(majority,(1,4,13,21),n)]
    leaf.update(coefficients=tuple(map(sum,zip(*pieces))),
        construction_type='finite_unit729_coupled_product_cell_and_promised_majority_resubstitution',
        coupled_product_cell_ports=(0,1,2,3,4,5,6,11,12,13,14,15),
        square_product_carry_ports=(1,4,13,21),shared_prefix_duplicates_removed=1,
        promised_resubstitution='On NAE(a,b,c), MAJ3(a,b,e)=MAJ3(b,e,MAJ3(a,NOT c,e))',
        independent_gate_energy_decomposition_NOT_claimed=True)
    # These fields described the old energy assembly, not merely the DAG.
    leaf['source_separate_energy_program']={name:leaf.pop(name)for name in(
        'product_core_ports','precision_carry_ports')}
    return leaf


def _unit729_precision21_unverified_record(cell):
    """Literal-compose a verified two-output precision cell, retiring one port.

    A caller MUST verify the supplied13-port cell and the resulting21-port
    leaf. The current carry readout is H=6+5*P+3*Q mod9. No retired carry
    remains as a physical variable in this record.
    """
    decoder=cell['decoder_mod9']
    if len(decoder)!=14 or len(cell['coefficients'])!=92:
        raise ValueError('a thirteen-port precision cell and its affine mod9 readout are required')
    old=_unit729_unverified_record();n=21;core=_product_core7()
    prefix=tuple(_zero_auxiliary_vector(1,[-1,-1,-1],{(0,1):1,(0,2):1,(1,2):1}))
    ports=(0,1,2,3,4,5,6,11,12,13,14,19,20)
    pieces=[_embed_quadratic(cell['coefficients'],ports,n),
        tuple(a-b for a,b in zip(_embed_quadratic(core,(0,1,2,7,8,15,16),n),_embed_quadratic(prefix,(0,1,2),n))),
        restrict_coefficients(core,((0,0,1),(3,1,-1),(4,0,1),(5,0,1),(6,0,1),(17,0,1),(18,0,1)),n)]
    old_to_new={**{i:i for i in range(11)},11:11,12:12,14:13,15:14,17:15,18:16,19:17,20:18}
    left=[0]*n;right=[0]*n
    for before,after in old_to_new.items():
        left[after]=old['left_weights'][before];right[after]=old['right_weights'][before]
    for port,weight in zip(ports,decoder[1:]):right[port]+=81*weight
    left=tuple(w%729 for w in left);right=tuple(w%729 for w in right)
    if any(not a and not b for a,b in zip(left,right)):
        raise ValueError('this precision chart has an unused decoder port; explicit orbit repair required')
    return dict(modulus=729,target=1,variables=n,auxiliary_bits=0,
        left_offset=old['left_offset'],left_weights=left,
        right_offset=(old['right_offset']+81*decoder[0])%729,right_weights=right,
        coefficients=tuple(map(sum,zip(*pieces))),
        source_variables=sum(bool(w)for w in left)+sum(bool(w)for w in right),
        source_variable_count_meaning='equivalent affine disjoint COPY realization; both offsets retained',
        interface='two_overlapping_linear_residue_decoders',legacy_disjoint_radix_entry=False,
        construction_type='finite_unit729_collective_two_output_precision_cell',
        precision_cell_ports=ports,precision_cell=cell,retired_physical_carry_ports=1,
        precision_cell_coordinates_are_before_selected_complement=True,
        energy_free_high_input_ports=(9,10),
        retired_carries_may_be_evaluated_classically_by_the_witness_encoder=True,
        native_primitive_gate_DAG_NOT_claimed=True,
        global_minimality_proved=False,global_coefficient_minimality_proved=False,
        uniform_linear_recurrence_proved=False)


def precision_unit729_leaf(*,gauge_word=0):
    """Solver-free finite21-port unit729 leaf using the verified precision cell."""
    leaf=_unit729_precision21_unverified_record(collective_ternary_precision_cell())
    if gauge_word:leaf=complement_shared_leaf(leaf,gauge_word)
    leaf['verification']=verify_shared_leaf(leaf);leaf['metrics']=metrics(leaf)
    if leaf['verification']['unit_pairs']!=486 or len(leaf['verification']['all_zero_words'])!=648:
        raise ValueError('finite21-port unit729 leaf failed its complete semantic cube')
    return leaf


def encode_unit729_precision21(value,cell,*,gauge_word=0):
    """Construct a21-port witness; retired states are NOT physical QUBO bits."""
    if type(gauge_word)is not int or not 0<=gauge_word<1<<21:
        raise ValueError('bounded21-port complement gauge required')
    old=encode_unit729(value)
    B=(1,*old[:7],old[11],old[12],old[14],old[15],old[13],old[16],old[21])
    extra=[sum(w*b for w,b in zip(row,B))for row in cell['output_basis_coefficients']]
    if len(extra)!=2 or any(b not in(0,1)for b in extra):raise ValueError('precision states are not Boolean')
    bits=(*old[:11],old[11],old[12],old[14],old[15],old[17],old[18],old[19],old[20],*extra)
    return tuple(b^(gauge_word>>i&1)for i,b in enumerate(bits))


def coupled_unit729_leaf(*,gauge_word=0):
    """Finite729 circuit using a coupled relation cell rather than independent gates."""
    leaf=_unit729_coupled_unverified_record()
    if gauge_word:leaf=complement_shared_leaf(leaf,gauge_word)
    leaf['verification']=verify_shared_leaf(leaf);leaf['metrics']=metrics(leaf)
    if leaf['verification']['unit_pairs']!=486 or len(leaf['verification']['all_zero_words'])!=648:
        raise ValueError('coupled finite729 circuit failed complete-cube semantic audit')
    return leaf


def midpoint_unit729_leaf(*,gauge_word=0):
    """Finite22-coordinate inverse729 circuit, independently cube-verified.

    X=s+3t+9u+27v+81w+243z. Its inverse modulo729 is
      s-273t-9u-27v-81w-243z+90*s*t^2+81*s*u^2
        +297*s*t*u+162*s*t*v+486*s*t*w+486*s*u*v-243*t^2*u.
    The four product cores and three small precision carries compile this
    finite formula. No all-width linear bound or optimality is claimed.
    """
    leaf=_unit729_unverified_record()
    if gauge_word:leaf=complement_shared_leaf(leaf,gauge_word)
    leaf['verification']=verify_shared_leaf(leaf);leaf['metrics']=metrics(leaf)
    if leaf['verification']['unit_pairs']!=486 or len(leaf['verification']['all_zero_words'])!=648:
        raise ValueError('finite729 circuit failed complete-cube semantic audit')
    return leaf


def encode_unit729(value,*,gauge_word=0):
    """Finite solver-free witness using balanced trits and eleven gates."""
    if type(value)is not int or not 0<=value<729 or value%3==0:
        raise ValueError('canonical unit residue modulo729 required')
    if type(gauge_word)is not int or not 0<=gauge_word<1<<22:
        raise ValueError('bounded finite729 complement gauge required')
    s=1 if value%3==1 else-1;a=(s+1)//2;quotient=(value-s)//3;digits=[]
    for _ in range(5):
        digit=quotient%3;digit=digit if digit!=2 else-1
        digits.append(digit);quotient=(quotient-digit)//3
    t,u,v,w,z=digits
    b,c=(1,0)if t==-1 else((0,1)if t==1 else(1-a,1-a))
    def sum_pair(digit):return(0,0)if digit==-1 else((1,1)if digit==1 else(a,1-a))
    d,e=sum_pair(u);f,g=sum_pair(v);h,j=sum_pair(w)
    k,l=(1,0)if z==-1 else((0,1)if z==1 else(0,0))
    h1,i1,C1=signed_trit_product_states((a,b,c,d,e))
    h2,i2,C2=signed_trit_product_states((a,b,c,f,g))
    h3,i3=canonical_unit81_state_bits((a,b,c,h,j))
    h4,i4=canonical_unit81_state_bits((a,1-d,e,f,g))
    G=signed_trit_square_product_state((a,b,c,d,e))
    bits=(a,b,c,d,e,f,g,h,j,k,l,h1,i1,C1,h2,i2,C2,h3,i3,h4,i4,G)
    return tuple(b^(gauge_word>>i&1)for i,b in enumerate(bits))


def midpoint_unit81_leaf():
    """Finite solver-free nine-coordinate inverse81 from eight midpoint cells.

    For each program row let T be the sum of its indicated literals and let
    d=floor(arity/2). Add weight*(T-d)*(T-d-1)/2. Each summand is an exact
    nonnegative integer on every Boolean word, with roots d and d+1. The
    resulting72 zero words cover all54 unit pairs, including redundant
    encodings. No hidden state, optimizer, or all-width recurrence is used.
    """
    n=9;linear=[0]*n;pairs={};constant=0
    for ports,negations,weight in UNIT81_MIDPOINT_PROGRAM:
        d=len(ports)//2;base=sum(negations)
        constant+=weight*(base-d)*(base-d-1)//2
        for i,negation in zip(ports,negations):
            sign=1-2*negation
            linear[i]+=weight*(1+(2*base-2*d-1)*sign)//2
        for a,b in combinations(range(len(ports)),2):
            key=ports[a],ports[b]
            pairs[key]=pairs.get(key,0)+weight*(1-2*negations[a])*(1-2*negations[b])
    leaf=dict(modulus=81,target=1,variables=n,auxiliary_bits=0,
        left_offset=71,left_weights=(2,78,3,9,9,54,27,0,0),
        right_offset=17,right_weights=(47,39,33,72,18,27,54,27,54),
        coefficients=tuple(_zero_auxiliary_vector(constant,linear,pairs)),
        source_variables=18,
        source_variable_count_meaning='equivalent zero-offset disjoint COPY-and-two-offset realization',
        interface='two_overlapping_linear_residue_decoders',legacy_disjoint_radix_entry=False,
        construction_type='finite_positive_three_and_five_literal_midpoint_program',
        midpoint_cells=[dict(ports=p,negations=b,weight=w)for p,b,w in UNIT81_MIDPOINT_PROGRAM],
        promised_input_majority_circuit=dict(input_domain_NAE=[((0,1,2),(0,0,0)),((0,3,4),(0,1,0))],
            gates=[dict(output=7,kind='MAJ5',ports=(0,1,2,3,4),negations=(0,0,1,1,1)),
                   dict(output=8,kind='MAJ5',ports=(1,2,3,4,7),negations=(0,0,1,1,1))],
            energy_free_input_ports=(5,6),acyclic=True,domain_promise_is_required=True),
        cell_program_is_NOT_a_circuit_DAG_claim=True,
        uniform_linear_recurrence_proved=False,global_minimality_proved=False)
    leaf['verification']=verify_shared_leaf(leaf);leaf['metrics']=metrics(leaf)
    if(leaf['verification']['unit_pairs']!=54 or len(leaf['verification']['all_zero_words'])!=72
            or leaf['metrics']['maxQ']!=3 or leaf['metrics']['quadratic_terms']!=18):
        raise ValueError('finite midpoint81 constructor failed independent full-cube audit')
    zero_set=set(leaf['verification']['all_zero_words'])
    for word in range(512):
        bits=tuple(word>>i&1 for i in range(n));a,b,c,d,e=bits[:5]
        domain=len({a,b,c})>1 and len({a,1-d,e})>1
        expected=domain and bits[7:]==canonical_unit81_state_bits(bits[:5])
        if (word in zero_set)!=expected:raise ValueError('promised MAJ5 circuit and midpoint zero relation differ')
    return leaf
