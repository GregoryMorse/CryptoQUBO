"""Decoder-only opposite/common half-modulus gauges for odd inverse leaves.

For M divisible by4 and odd x,y,adding M/2*t to BOTH operands preserves
xy modulo M. Native even weights and odd offsets guarantee that parity on
the whole Boolean cube. The gauge moves each inverse pair within the free
opposite-shift orbit;it does not change the QUBO polynomial.
"""


def normalize_common_half(case):
    m=case['modulus'];n=case['width'];L=tuple(case['left_weights']);R=tuple(case['right_weights'])
    if (type(m)is not int or not 128<=m<=1<<20 or m&(m-1)or len(L)!=n or len(R)!=n
            or not case['left_offset']%2 or not case['right_offset']%2
            or any(type(v)is not int or not 0<=v<m or v%2 for v in (*L,*R))):
        raise ValueError('canonical dyadic odd-offset even-weight inverse core required')
    half=m//2;phase=tuple(int(bool(l and r)and ((l==half)^(r==half)))for l,r in zip(L,R))
    # The double-half case would erase a state from BOTH decoders. It is
    # deliberately NOT used:that would require genuine auxiliary/retirement
    # accounting instead of a one-port COPY saving.
    left=tuple((v+half*p)%m for v,p in zip(L,phase));right=tuple((v+half*p)%m for v,p in zip(R,phase))
    if any(not l and not r for l,r in zip(left,right)):raise ValueError('gauge cannot hide a native state')
    normalized=dict(case,left_weights=left,right_weights=right)
    before=sum(map(bool,(*L,*R)));after=sum(map(bool,(*left,*right)))
    if before-after!=sum(phase):raise ValueError('unexpected half-gauge port accounting')
    return normalized,phase


def verify_common_half(raw,changed,phase):
    expected,p=normalize_common_half(raw)
    if (tuple(phase)!=p or any(changed[k]!=raw[k]for k in ('modulus','width','left_offset','right_offset'))
            or tuple(changed['selected'])!=tuple(raw['selected'])):
        raise ValueError('different native coordinates or gauge phase')
    if any(tuple(changed[k])!=tuple(expected[k])for k in ('left_weights','right_weights')):
        raise ValueError('common-half coefficient identity failed')
    m=raw['modulus'];H=m//8
    for word in raw['selected']:
        values=[]
        for case in (raw,changed):
            values.append(tuple((case[s+'_offset']+sum(a*(word>>i&1)for i,a in enumerate(case[s+'_weights'])))%m for s in ('left','right')))
        (x,y),(a,b)=values
        if x*y%m!=1 or a*b%m!=1 or (a-x)%H or (b-y)%H:raise ValueError('gauge changed inverse prefix/orbit')
        if {(x-H*t)%m for t in range(8)}!={(a-H*t)%m for t in range(8)}:raise ValueError('free high orbit changed')
    return dict(native_states_unchanged=True,qubo_polynomial_unchanged=True,
        all_Boolean_product_semantics_invariant_by_odd_parity_identity=True,
        every_required_unit_prefix_and_free_high_orbit_replayed=True,
        saved_COPY_ports=sum(p),gauge_phase=p,
        not_an_affine_identity_of_individual_operands=True)


def balance_promoted_top_phase(base,phase,outputs):
    """Avoid new COPY ports from old right-only input phase activations.

    A carry identity first supplies its usual left top-bit phase. Add the
    same phase on the two operands only on newly activated right-only axes.
    The right port already exists,so this keeps the total lift increment at
    two promoted-input ports plus one port per output. This is arithmetic
    accounting,NOT an existence or coefficient claim for a carry cell.
    """
    n=base['width'];m=base['modulus'];M=2*m;H=m//8
    if len(phase)!=n+2 or any(type(v)is not int or v not in(0,1)for v in phase)or type(outputs)is not int or not 1<=outputs<=32:
        raise ValueError('complete Boolean top-bit phase and1..32counted outputs required')
    left=tuple((a+m*p)%M for a,p in zip((*base['left_weights'],-H),phase[1:]))+(m,)*outputs
    right=(*base['right_weights'],H)+(0,)*outputs
    raw=dict(modulus=M,width=n+1+outputs,left_offset=(base['left_offset']+m*phase[0])%M,
        right_offset=base['right_offset'],left_weights=left,right_weights=right,selected=())
    changed,gauge=normalize_common_half(raw)
    if any(gauge[n+1:]):raise ValueError('a semantic output was incorrectly gauged away')
    right_phase=(0,*gauge[:n+1]);effective=tuple(a^b for a,b in zip(phase,right_phase))
    before=8+sum(map(bool,(*base['left_weights'],*base['right_weights'])))
    after=8+sum(map(bool,(*changed['left_weights'],*changed['right_weights'])))
    if after-before!=2+outputs:raise ValueError('balanced lift has an unexpected native port cost')
    return dict(right_lift_phase=right_phase,effective_left_lift_phase=effective,
        parent_disjoint_ports=before,child_disjoint_ports=after,increment=after-before,
        saved_phase_activation_COPY_ports=sum(gauge),new_output_ports=outputs,
        coefficient_or_carry_existence_NOT_claimed=True,normalized_decoder=changed)
