"""Two independent affine tangent shifts of a certified dyadic inverse chart.

For M=D*T and D divisible by T, replace (L,R) by (L+D*f,R+D*g).
The old product is preserved iff R*f+L*g=0 mod T. If f mod T is
constant on each low L mod D fiber, the change permutes every residue
fiber. The change of the next carry is (R*f+L*g)/T mod 2 up to affine
high-weight lifts: if D==T, the extra term f*g equals f mod 2 because
the old-product congruence implies f==g mod 2. The odd-width fringe
T=2D uses the exact linearized congruence and separate affine parity
classes. Unlike a trace shear, g need not be -f.
"""
from itertools import combinations
import time

import numpy as np

from compiler.current_care_technology import pack
from sat_qubo.modular_cache import _zero_auxiliary_terms, _zero_auxiliary_vector
from sat_qubo.shared_inverse_leaf import inverse_leaf_fingerprint
from scripts.derive_dyadic_quadratic_gate_lift import BinarySpan


FORMAT = 'cryptoqubo.dyadic-tangent-port-lift.v1'
MATERIAL = ('modulus','target','variables','auxiliary_bits','coefficients',
            'left_offset','left_weights','right_offset','right_weights')


def kernel_mod_power_two(a, modulus, *, output_multiplier=2):
    """Complete integer-kernel generators modulo a reviewed power-of-two block times T."""
    raw = np.asarray(a)
    if (type(modulus) is not int or not 2<=modulus<=256 or modulus&(modulus-1)
            or type(output_multiplier) is not int or output_multiplier not in (2,4,8,16,32)
            or raw.dtype.kind not in 'biu' or raw.ndim!=2
            or not 1<=raw.shape[0]<=65536 or not 1<=raw.shape[1]<=98):
        raise ValueError('bounded exact 2-adic congruence matrix required')
    A = (raw%modulus).astype(np.int32)
    n = A.shape[1]
    K = np.eye(n,dtype=np.int64)
    ring=modulus*output_multiplier
    pivots = []
    while len(pivots)<n:
        at = len(pivots)
        live = A[:,at:]
        k = 1
        hits = (live & k)!=0
        while not hits.any() and k<modulus//2:
            k *= 2
            hits = (live & k)!=0
        if not hits.any():break
        where = int(hits.argmax())
        row, idx = divmod(where,live.shape[1])
        idx += at
        if idx!=at:
            A[:,[at,idx]]=A[:,[idx,at]]
            K[:,[at,idx]]=K[:,[idx,at]]
        multiple = modulus//k
        v = pow(int(A[row,at]//k),-1,multiple)
        c = ((A[row,at+1:]//k)*v % multiple).astype(np.int32)
        A[:,at+1:] -= A[:,at,None]*c[None,:]
        A[:,at+1:] %= modulus
        K[:,at+1:] -= K[:,at,None]*c[None,:]
        K[:,at+1:] %= ring
        # The cleared pivot row forces this new coordinate to be a
        # multiple of T/k. That multiple clears its entire column.
        A[:,at] = 0
        K[:,at] = K[:,at]*multiple % ring
        pivots.append(multiple)
    if np.any(A):
        raise AssertionError('incomplete congruence elimination')
    return K,tuple(pivots)


def stage(context, D):
    """Find every allowed next-carry shift at this scale, modulo affine bits."""
    G = context['B']
    L,R = context['L'],context['R']
    m = context['modulus']
    if type(D) is not int or D<=0 or D&(D-1) or m%D:
        raise ValueError('scale must divide the source modulus')
    T = m//D
    fringe = T==2*D and D>=4
    if T<2 or (D%T and not fringe):
        raise ValueError('scale must be at or above the square root, or the odd-width fringe')
    A = np.column_stack((np.ones(len(G),dtype=np.int8),G)).astype(np.int64)
    d = A.shape[1]
    first={}
    repeat=[]
    for j,value in enumerate(L%D):
        k=int(value)
        if k in first:repeat.append((j,first[k]))
        else:first[k]=j
    constraints = np.empty((len(G)+len(repeat),2*d),dtype=np.int32)
    # At M=2D^2, f*g is f modulo 2 on every solution. Thus the
    # otherwise nonlinear congruence is exactly the linear one below.
    constraints[:len(G),:d] = ((R[:,None]+(D if fringe else 0))*A)%T
    constraints[:len(G),d:] = (L[:,None]*A)%T
    if repeat:
        fiber_later,fiber_first=np.asarray(repeat).T
        constraints[len(G):,:d] = A[fiber_later]-A[fiber_first]
    constraints[len(G):,d:] = 0
    K,pivots = kernel_mod_power_two(constraints,T)
    anchors=()
    if fringe:
        # Split the kernel into the parity classes of f's coefficients.
        # After Gauss-Jordan pivoting, doubling each pivot column leaves
        # generators of precisely the parity-zero submodule.
        at=0
        for j in range(d):
            i=next((i for i in range(at,2*d) if K[j,i]&1),None)
            if i is None:continue
            K[:,[at,i]]=K[:,[i,at]]
            odd=np.flatnonzero(K[j]&1)
            odd=odd[odd!=at]
            K[:,odd]=(K[:,odd]-K[:,at,None])%(2*T)
            at+=1
        anchors=tuple(K[:,:at].T.copy())
        K[:,:at]=2*K[:,:at]%(2*T)
    f = A@K[:d]
    g = A@K[d:]
    # Replay both mathematical premises on each generator, independently.
    delta = R[:,None]*f+L[:,None]*g
    if fringe:
        delta += D*f*g
    if (np.any(delta%T) or np.any((f-g)&1) or (fringe and np.any(f&1))
            or (repeat and np.any((f[fiber_later]-f[fiber_first])%T))):
        raise ValueError('congruence generator fails complete-care tangent replay')
    ordinary = [(1<<len(G))-1,*map(pack,G.T)]
    next_delta = ((delta//T) + (f if D==T else 0)) & 1
    columns = [*ordinary,*map(pack,next_delta.T)]
    span = BinarySpan(tuple(columns))
    affine = BinarySpan(tuple(ordinary))
    carries = pack(context['labels'])
    return dict(D=D,T=T,A=A,K=K,parity_anchors=anchors,span=span,ordinary=ordinary,columns=columns,carries=carries,
        residue=span.reduce(carries)[0],report=dict(D=D,T=T,congruence_rows=len(constraints),
            dimensions=len(K),pivots=len(pivots),pivot_divisors=pivots,
            affine_rank=len(affine.basis),tangent_rank=len(span.basis)-len(affine.basis),
            half_scale_self_product_replayed_as_affine=D==T,
            fringe_parity_dimension=len(anchors),
            new_carry_in_affine_tangent_span=not span.reduce(carries)[0]))


def combine(stages):
    """All dyadic increments are triangular, so their sum is also bijective."""
    first=stages[0]
    d=len(first['ordinary'])
    if any(g['ordinary']!=first['ordinary'] or g['carries']!=first['carries'] for g in stages):
        raise ValueError('one common certified chart required')
    columns=[*first['ordinary'],*(a for g in stages for a in g['columns'][d:])]
    span=BinarySpan(tuple(columns))
    return dict(first,span=span,columns=columns,source_stages=stages,
        residue=span.reduce(first['carries'])[0],
        report=dict(combined_scales=[g['D'] for g in stages],
                    tangent_rank=len(span.basis)-len(BinarySpan(tuple(first['ordinary'])).basis),
                    new_carry_in_affine_tangent_span=not span.reduce(first['carries'])[0]))


def cell_column(cell, columns):
    _,*values = columns
    args=[values[i] for i in cell]
    if len(args)==2:return args[0]&args[1]
    value=0
    for a,b in combinations(args,2):value^=a&b
    return value


def fringe_branches(context, regular, *, maximum_branches=4):
    """Filter fringe parity classes by exact quadratic reachability.

    Between same-scale shifts the next carry cross term is a product of
    their two affine parities, hence quadratic. Modulo *all* degree <=2
    columns, the map of parity choices to the residual is therefore linear.
    Within a chosen parity class, the homogeneous carry span is exact.
    """
    m=context['modulus']
    if m.bit_length()%2 or not 1<=maximum_branches<=8:
        raise ValueError('odd exponent and bounded parity-branch budget required')
    D=1<<((m.bit_length()-2)//2)
    low=stage(context,D)
    joint=combine([low,*regular])
    d=len(joint['ordinary'])
    A=low['A']
    L,R=context['L'],context['R']
    anchors=low['parity_anchors']

    def carry(v):
        f,g=A@v[:d],A@v[d:]
        delta=R*f+L*g+D*f*g
        if np.any(delta%low['T']) or np.any((f+g)%4):
            raise ValueError('fringe parity class failed complete-care carry replay')
        return pack((delta//low['T'])&1)

    Q=BinarySpan(tuple([*joint['columns'],
        *(cell_column(c,joint['ordinary']) for c in combinations(range(d-1),2))]))
    remainder=Q.reduce(joint['carries'])[0]
    raw_anchors=[carry(v) for v in anchors]
    signature=[Q.reduce(x)[0] for x in raw_anchors]
    choices=BinarySpan(tuple(signature))
    residual,particular=choices.reduce(remainder)
    free=[]
    for j,col in enumerate(signature):
        tail,mask=BinarySpan(tuple(signature[:j])).reduce(col)
        if not tail:free.append(mask^(1<<j))
    census=dict(fringe_scale=D,fringe_parity_dimension=len(anchors),
        fringe_homogeneous_tangent_rank=joint['report']['tangent_rank'],
        quadratic_reachable_fringe_classes=0 if residual else (1<<len(free)),
        complete_quadratic_parity_filter=True)
    if residual:return [],census
    # Quotient out redundant parity classes before paying for a full
    # literal join. An anchor pair contributes (f_i mod 2)*(f_j mod 2)
    # to the next bit, since g_i=-f_i and g_j=-f_j modulo 4.
    joint_span=joint['span']
    exact_quotient=len(free)<=10
    if exact_quotient:
        masks=[particular]
        for direction in free:masks+= [a^direction for a in masks]
    else:
        masks=[particular]+[particular^u for u in free]
    parities=[pack((A@v[:d])&1) for v in anchors]
    cross={(i,j):joint_span.reduce(parities[i]&parities[j])[0]
           for i,j in combinations(range(len(anchors)),2)}
    linear=[joint_span.reduce(c)[0] for c in raw_anchors]
    representatives={}
    for mask in masks:
        active=[j for j in range(len(anchors)) if (mask>>j)&1]
        remainder=joint['residue']
        for i in active:remainder^=linear[i]
        for ij in combinations(active,2):remainder^=cross[ij]
        old=representatives.get(remainder)
        if old is None or (mask.bit_count(),mask)<(old.bit_count(),old):
            representatives[remainder]=mask
    offset=len(joint['columns'])
    ordered=sorted(representatives.items(),key=lambda row:(
        (Q.reduce(row[0])[1]>>offset).bit_count(),row[1].bit_count(),row[1]))
    graphs=[]
    for residual,mask in ordered[:maximum_branches]:
        v=sum((a for j,a in enumerate(anchors) if (mask>>j)&1),np.zeros(2*d,dtype=np.int64))%(2*low['T'])
        target=joint['carries']^carry(v)
        if joint_span.reduce(target)[0]!=residual or Q.reduce(target)[0]:
            raise AssertionError('quadratic parity branch must replay')
        graphs.append(dict(joint, carries=target, fixed_fringe=v,
            residue=residual,
            report=dict(joint['report'],fringe_parity_class=mask,
                        new_carry_in_affine_tangent_span=not residual)))
    return graphs,dict(census,examined_branch_candidates=len(graphs),
        parity_classes_scored=len(masks),distinct_literal_join_targets=len(representatives),
        complete_literal_target_quotient=exact_quotient)


def _elementary_polynomial(graph, target, *, deadline, trials=20):
    """Fast exact constructive fallback: randomized basis order, no solver."""
    ordinary=graph['ordinary']
    n=len(ordinary)-1
    span=graph['span']
    pairs=list(combinations(range(n),2))
    reduced=[span.reduce(cell_column(c,ordinary))[0] for c in pairs]
    rng=np.random.default_rng(17731)
    order = list(range(len(pairs)))
    best = None
    for t in range(trials):
        ids=order if t==0 else rng.permutation(len(order)).tolist()
        B=BinarySpan(tuple(reduced[j] for j in ids))
        rem,mask=B.reduce(target)
        if rem:break
        selected=tuple(sorted(pairs[j] for i,j in enumerate(ids) if (mask>>i)&1))
        if best is None or (len(selected),selected)<(len(best),best):best=selected
        if best is not None and len(best)<=1:break
        if time.monotonic()>=deadline:break
    return best


def three_xor(codes, target, *, deadline, max_trials):
    """Streaming exact three-cell check; no stored pair table."""
    by_code={x:i for i,x in enumerate(codes)}
    count=0
    for i,a in enumerate(codes):
        tail=target^a
        for j in range(i+1,len(codes)):
            count+=1
            if count>max_trials or (count&16383==0 and time.monotonic()>=deadline):
                return None,count-1,False
            k=by_code.get(tail^codes[j])
            if k is not None and k>j:
                return (i,j,k),count,False
    return None,count,True


def _hub_bank(graph, hub):
    n=len(graph['ordinary'])-1
    if type(hub) is not int or not 0<=hub<n or n>48:
        raise ValueError('bounded single native majority hub required')
    target=graph['residue'];bank={}
    for a,b in combinations(range(n),2):
        if hub in (a,b):continue
        cell=tuple(sorted((hub,a,b)))
        value=graph['span'].reduce(cell_column(cell,graph['ordinary']))[0]
        if value:bank.setdefault(value,cell)
    setup=BinarySpan(tuple(bank))
    coordinates=BinarySpan(tuple(v for v,_ in setup.basis.values()))
    r,t=coordinates.reduce(target)
    return tuple(bank.values()),[coordinates.reduce(x)[1] for x in bank],r,t


def recognize_hub_five(graph, hub, *, seconds=30, maximum_pairs=150000):
    """Exact 2+3 join for five fresh majority cells sharing one physical input."""
    if not 1<=seconds<=80:raise ValueError('bounded single-hub deadline required')
    stop=time.monotonic()+seconds
    cells,codes,r,t=_hub_bank(graph,hub)
    N=len(cells)
    report=dict(hub=hub,distinct_nonzero_cells=N,
        possible_cell_pairs=N*(N-1)//2,possible_cell_triples=N*(N-1)*(N-2)//6,
        exact_five_complete=False)
    if r:
        return None,dict(report,status='target_outside_complete_single_hub_span',exact_five_complete=True)
    if report['possible_cell_pairs']>maximum_pairs:
        return None,dict(report,status='bounded_hub_pair_allocation_refused')
    pairs={}
    for i,j in combinations(range(N),2):
        pairs.setdefault(codes[i]^codes[j],[]).append((i,j))
    checks=0
    # Count batches by inner iteration; no list of all triples is stored.
    for i,a in enumerate(codes):
        a ^= t
        for j in range(i+1,N):
            q=a^codes[j]
            if time.monotonic()>=stop:
                return None,dict(report,status='deadline_hub_five_partial',triples_checked=checks)
            for k in range(j+1,N):
                checks+=1
                f=pairs.get(q^codes[k])
                if f is None:continue
                for s,u in f:
                    # Each unordered solution is considered when these
                    # are its two smallest indices.
                    if u<i:
                        return tuple(cells[z] for z in (s,u,i,j,k)),dict(
                            report,status='five_same_hub_tangent_lift',triples_checked=checks)
    return None,dict(report,status='complete_five_same_hub_no_match',
                     triples_checked=checks,exact_five_complete=True)


def recognize_hub_six(graph, hub, *, seconds=30, maximum_triples=3400000):
    """Bounded exact 3+3 join for a single majority hub."""
    if not 1<=seconds<=80 or not 1<=maximum_triples<=3400000:
        raise ValueError('bounded exact triple-table guard required')
    stop=time.monotonic()+seconds
    cells,codes,r,t=_hub_bank(graph,hub)
    size=len(cells)
    total=size*(size-1)*(size-2)//6
    report=dict(hub=hub,distinct_nonzero_cells=size,possible_cell_triples=total,
                exact_six_complete=False)
    if r:
        return None,dict(report,status='target_outside_complete_single_hub_span',exact_six_complete=True)
    if not t:return (),dict(report,status='already_affine')
    if total>maximum_triples:
        return None,dict(report,status='bounded_triple_allocation_refused')
    table={}
    checked=0
    for i,a in enumerate(codes):
        for j in range(i+1,size):
            x=a^codes[j]
            if time.monotonic()>=stop:
                return None,dict(report,status='deadline_hub_six_partial',triples_checked=checked)
            for k in range(j+1,size):
                value=x^codes[k]
                prev=table.get(value^t)
                checked+=1
                if prev is not None:
                    pick=sorted(set((i,j,k)).symmetric_difference(prev))
                    return tuple(cells[z] for z in pick),dict(
                        report,status='six_same_hub_tangent_lift',triples_checked=checked)
                table.setdefault(value,(i,j,k))
    return None,dict(report,status='complete_six_same_hub_no_match',
                     triples_checked=checked,exact_six_complete=True,
                     peak_distinct_triple_keys=len(table))


def recognize(graph, *, seconds=5, maximum_pairs=35000, three_trials=0, four_bucket=0):
    """Exact zero/one/two-cell screen, with bounded three/four-cell passes."""
    started=time.monotonic()
    target=graph['residue'];span=graph['span'];ordinary=graph['ordinary']
    n=len(ordinary)-1
    if not target:
        return (),dict(status='affine_tangent_lift',distinct_nonzero_cells=0)
    bank={}
    for arity in (2,3):
        for cell in combinations(range(n),arity):
            signature=span.reduce(cell_column(cell,ordinary))[0]
            if signature:bank.setdefault(signature,cell)
    if target in bank:
        return (bank[target],),dict(status='one_cell_tangent_lift',distinct_nonzero_cells=len(bank))
    for key,cell in bank.items():
        other=bank.get(target^key)
        if other is not None:
            return (cell,other),dict(status='two_cell_tangent_lift',distinct_nonzero_cells=len(bank))
    # Compressed coordinates reduce the width of a potential three/four
    # XOR join from the care-row count to at most the quadratic rank.
    incremental=BinarySpan(tuple(bank))
    independent=tuple(vector for vector,_ in incremental.basis.values())
    coordinates=BinarySpan(independent)
    rem,target_code=coordinates.reduce(target)
    if rem:
        return None,dict(status='carry_outside_this_quadratic_span',distinct_nonzero_cells=len(bank))
    cells=tuple(bank.values())
    codes=[coordinates.reduce(x)[1] for x in bank]
    three_info={}
    if three_trials:
        indices,tries,complete=three_xor(codes,target_code,deadline=started+seconds,max_trials=three_trials)
        three_info=dict(three_pairs_checked=tries,three_census_complete=complete)
        if indices is not None:
            return tuple(cells[k] for k in indices),dict(
                status='three_cell_tangent_lift',distinct_nonzero_cells=len(bank),**three_info)
    if four_bucket:
        from scripts.bounded_xor_four_sum import four_xor
        indices,decision=four_xor(codes,target_code,maximum_pairs=four_bucket,deadline=started+seconds)
        three_info['four_bucket_decision']=decision
        if indices is not None:
            return tuple(cells[k] for k in indices),dict(
                status='four_cell_tangent_lift',distinct_nonzero_cells=len(bank),**three_info)
    if len(codes)*(len(codes)-1)//2<=maximum_pairs:
        mapped={v:i for i,v in enumerate(codes)}
        paired={}
        for i,j in combinations(range(len(codes)),2):
            value=codes[i]^codes[j]
            k=mapped.get(target_code^value)
            if k is not None:
                return (cells[i],cells[j],cells[k]),dict(status='three_cell_tangent_lift',distinct_nonzero_cells=len(bank))
            prev=paired.get(target_code^value)
            if prev is not None:
                return (cells[i],cells[j],cells[prev[0]],cells[prev[1]]),dict(
                    status='four_cell_tangent_lift',distinct_nonzero_cells=len(bank),
                    minimum_in_this_literal_bank_not_proved=True)
            paired.setdefault(value,(i,j))
    fallback=_elementary_polynomial(graph,target,deadline=started+seconds)
    return fallback,dict(status='literal_pair_basis_fallback' if fallback is not None else 'no_fallback',
        distinct_nonzero_cells=len(bank),completed_one_and_two_cell_checks=True,
        exact_three_four_census_if_below_pair_cap=len(codes)*(len(codes)-1)//2<=maximum_pairs,
        fallback_cells=None if fallback is None else len(fallback),**three_info)


def recover(graph,cells):
    target=graph['carries']
    for cell in cells:target^=cell_column(cell,graph['ordinary'])
    rem,mask=graph['span'].reduce(target)
    if rem:raise ValueError('cell lift lost exact tangent carry')
    d = len(graph['ordinary'])
    phase=[(mask>>i)&1 for i in range(d)]
    translations=[]
    for k,g in enumerate(graph.get('source_stages',[graph])):
        start=d+2*d*k
        shift=g['K']@np.asarray([(mask>>(i+start))&1 for i in range(2*d)],dtype=np.int64)
        if graph.get('fixed_fringe') is not None and g['T']==2*g['D']:
            shift+=graph['fixed_fringe']
        shift=[int(v%(2*g['T'])) for v in shift]
        if any(shift):translations.append(dict(D=g['D'],left_shift=shift[:d],right_shift=shift[d:]))
    spec=dict(translations=translations,phase=phase,cells=[list(c) for c in cells])
    if any(len(c)>3 for c in cells):
        shapes=[graph.get('range_cells',{}).get(tuple(c),(0,0)) for c in cells]
        spec['literal_masks']=[p for p,_ in shapes]
        spec['count_offsets']=[q for _,q in shapes]
    return spec


def _literal_masks(spec):
    cells=spec['cells']
    masks=spec.get('literal_masks',[0]*len(cells))
    if (len(masks)!=len(cells)
            or any(type(p) is not int or not 0<=p<1<<len(c) for p,c in zip(masks,cells))):
        raise ValueError('one bounded input polarity mask per tangent cell required')
    return masks


def _count_offsets(spec):
    cells=spec['cells']
    values=spec.get('count_offsets',[0]*len(cells))
    if (len(values)!=len(cells) or any(type(v) is not int or not 0<=v<=max(0,len(c)-3)
                                      for v,c in zip(values,cells))):
        raise ValueError('invalid bounded lower endpoint for tangent count cell')
    return values


def _atom(width,output,cell,mask,offset):
    if len(cell)<=3:
        from compiler.zero_chart_dyadic_lift import cell_q
        return cell_q(width,output,dict(kind='and' if len(cell)==2 else 'majority',inputs=cell,phase=mask))
    from compiler.affine_count_circuit import expression,root_coefficients
    terms=[(i,1-2*((mask>>j)&1)) for j,i in enumerate(cell)]
    return root_coefficients(expression(mask.bit_count()-offset,[*terms,(output,-2)]),width)


def construct(parent,spec):
    """Build the child polynomial and exact (possibly shifted) affine ports."""
    n,m=parent['variables'],parent['modulus']
    cells=spec['cells'];phase=list(spec['phase'])
    if (not 1<=n<=48 or not 8<=m<=65536 or m&(m-1) or parent['target']!=1
            or len(phase)!=n+1 or any(type(v) is not int or v not in (0,1) for v in phase)
            or n+len(cells)+1>62 or len(spec['translations'])>8):
        raise ValueError('finite certified tangent lift bounds exceeded')
    for action in spec['translations']:
        D=action['D']
        if (type(D) is not int or D<=0 or D&(D-1) or m%D or not 2<=m//D<=256
                or (D%(m//D) and not (D>=4 and m//D==2*D))):
            raise ValueError('invalid dyadic tangent scale')
        if any(len(action[side])!=n+1 or any(type(v) is not int or not 0<=v<2*(m//D)
               for v in action[side]) for side in ('left_shift','right_shift')):
            raise ValueError('bounded canonical affine shift coefficients required')
    if (len(set(map(tuple,cells)))!=len(cells)
            or any(not 2<=len(c)<=7 or list(c)!=sorted(set(c))
                   or any(type(i) is not int or not 0<=i<n for i in c) for c in cells)):
        raise ValueError('reviewed literal count cells required')
    width=n+len(cells)+1
    c,linear,pairs=_zero_auxiliary_terms(parent['coefficients'],n)
    vector=list(_zero_auxiliary_vector(c,[*linear,*([0]*(width-n))],pairs))
    for j,(cell,mask,offset) in enumerate(zip(cells,_literal_masks(spec),_count_offsets(spec))):
        extra=_atom(width,n+j,cell,mask,offset)
        vector=[int(a+b) for a,b in zip(vector,extra)]
        # Signed and unsigned AND/MAJ have identical GF(2) quadratic
        # monomials. Replay their affine difference at 0 and unit inputs.
        at_zero=((mask.bit_count()-offset)//2)&1
        phase[0]^=at_zero
        for k,i in enumerate(cell):phase[i+1]^=at_zero^((((mask^(1<<k)).bit_count()-offset)//2)&1)
    child=dict(modulus=2*m,target=1,variables=width,auxiliary_bits=0,coefficients=vector,
               interface='two_overlapping_linear_residue_decoders',legacy_disjoint_radix_entry=False,
               uniform_linear_recurrence_proved=False)
    for j,side in enumerate(('left','right')):
        coeff=[parent[f'{side}_offset'],*parent[f'{side}_weights']]
        coeff=[(a+sum(q['D']*q[f'{side}_shift'][i] for q in spec['translations'])
                +(m*phase[i] if j==0 else 0))%(2*m) for i,a in enumerate(coeff)]
        child[f'{side}_offset']=coeff[0]
        child[f'{side}_weights']=[*coeff[1:],*([m if j==0 else 0]*len(cells)),m]
    # An equal top weight on both operands changes only the free orbit.
    for i,(a,b) in enumerate(zip(child['left_weights'],child['right_weights'])):
        if a==b==0:child['left_weights'][i]=child['right_weights'][i]=m
    return child


def attach(parent,child,spec):
    anchor = {k:parent[k] for k in (*MATERIAL,'affine_count_dag','free_high_orbit','affine_port_lift') if k in parent}
    return dict(child,affine_port_lift=dict(format=FORMAT,parent=anchor,spec=spec))


def verify(leaf,*,deadline=None,proof_depth=0):
    from sat_qubo.shared_inverse_leaf import verify_shared_leaf,verify_shared_leaf_certificate
    from compiler.zero_chart_dyadic_lift import energy
    if not 0<=proof_depth<=4 or leaf['affine_port_lift']['format']!=FORMAT:
        raise ValueError('bounded tangent certificate ancestry required')
    def timed():
        if deadline is not None and time.monotonic()>=deadline:
            raise TimeoutError('tangent certificate replay unfinished')
    timed()
    record=leaf['affine_port_lift'];parent=record['parent'];spec=record['spec']
    m,n=parent['modulus'],parent['variables']
    if inverse_leaf_fingerprint(leaf)!=inverse_leaf_fingerprint(construct(parent,spec)):
        raise ValueError('whole tangent polynomial or affine ports changed')
    if parent['variables']<=24:
        # Stop at the unchanged native-cube oracle, rather than widening
        # the generic typed certificate recursion guard.
        proof=verify_shared_leaf(parent,deadline=deadline)
    elif parent.get('affine_port_lift',{}).get('format')==FORMAT:
        proof=verify(parent,deadline=deadline,proof_depth=proof_depth+1)
    else:
        proof=verify_shared_leaf_certificate(parent,deadline=deadline,_proof_depth=proof_depth+1)
    zeros=proof['all_zero_words']
    if len(zeros)!=m//2 or len(set(zeros))!=len(zeros):
        raise ValueError('unique parent inverse transversal required')
    # Independently prove each atom is nonnegative and has a unique output,
    # using both children for every local Boolean input.
    signed=list(zip(spec['cells'],_literal_masks(spec),_count_offsets(spec)))
    for cell,mask,offset in signed:
        count=len(cell)
        atom=_atom(count+1,count,list(range(count)),mask,offset)
        for w in range(1<<(count+1)):
            wt=((w&((1<<count)-1))^mask).bit_count()-offset
            e=energy(atom,count+1,w)
            t=wt-2*(w>>count)
            if e!=t*(t-1)//2 or e<0 or (e==0)!=(0<=wt<=3 and wt//2==w>>count):
                raise ValueError('local tangent atom does not certify its Boolean relation')
    # Independent polynomial identity on a full quadratic basis, using the
    # adjacent-integer formula rather than the AND/majority emitter.
    size=leaf['variables']
    points=[0,*(1<<i for i in range(size)),
            *((1<<i)|(1<<j) for i,j in combinations(range(size),2))]
    base=(1<<n)-1
    for word in points:
        value=energy(parent['coefficients'],n,word&base)
        for index,(cell,mask,offset) in enumerate(signed,n):
            t=sum(((word>>i)&1)^((mask>>j)&1) for j,i in enumerate(cell))-offset-2*((word>>index)&1)
            value+=t*(t-1)//2
        if energy(leaf['coefficients'],size,word)!=value:
            raise ValueError('independent tangent quadratic-basis replay failed')
    if (any((a,b)!=(m,m) for a,b in zip(leaf['left_weights'][-1:],leaf['right_weights'][-1:]))
            or any(type(v) is not int for v in leaf['coefficients'])):
        raise ValueError('integer tangent certificate and one shared free orbit required')
    timed()
    raw=np.asarray(zeros,dtype=np.uint64)
    B=((raw[:,None]>>np.arange(n,dtype=np.uint64))&1).astype(np.int64)
    A=np.column_stack((np.ones(len(B),dtype=np.int64),B))
    X,Y=[parent[f'{side}_offset']+B@np.asarray(parent[f'{side}_weights'],dtype=np.int64)
         for side in ('left','right')]
    for action in spec['translations']:
        f,g=[A@np.asarray(action[f'{side}_shift'],dtype=np.int64) for side in ('left','right')]
        D=action['D'];T=m//D
        if np.any((Y*f+X*g+D*f*g)%T):
            raise ValueError('tangent shifts fail original complete-care congruence')
        by={}
        for low,v in zip(X%D,f%T):
            if by.setdefault(int(low),int(v))!=v:raise ValueError('tangent translation not constant on a low fiber')
    counts=[np.sum(B[:,cell]^np.asarray([(mask>>j)&1 for j in range(len(cell))]),axis=1)-offset
            for cell,mask,offset in signed]
    if any(np.any((value<0)|(value>3)) for value in counts):
        raise ValueError('count cell range fails on the complete parent zero chart')
    outputs=[value//2 for value in counts]
    C = np.column_stack((B,*outputs,np.zeros(len(B),dtype=np.int64)))
    if C.shape[1]!=leaf['variables']:raise ValueError('incomplete tangent extension')
    x,y=[(leaf[f'{side}_offset']+C@np.asarray(leaf[f'{side}_weights'],dtype=np.int64))%(2*m)
         for side in ('left','right')]
    if np.any((x*y)%(2*m)!=1) or len(set(map(int,x%m)))!=m//2:
        raise ValueError('composed tangent zero chart is not the exact inverse')
    words=tuple(map(int,C.astype(np.uint64)@(np.uint64(1)<<np.arange(C.shape[1],dtype=np.uint64))))
    timed()
    return dict(status='exact_tangent_shift_unique_cell_lift_verified',
                all_zero_words=sorted([*words,*(w|(1<<(C.shape[1]-1)) for w in words)]),
                unit_pairs=m,invalid_semantic_gap_lower_bound=1,
                no_explicit_full_child_cube=True,independent_basis_points=len(points),
                parent_fingerprint=inverse_leaf_fingerprint(parent))
