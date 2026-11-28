"""Exact forced-alias quotient with two overlapping linear residue decoders.

This is NOT a legacy pair of disjoint radix blocks. Identified bits are
counted once; a variable with zero weight in BOTH decoders is an auxiliary.
Independent full-cube auditing is required before a derived leaf is used.
The operation does not assert a uniform compact modular-inverse family.
"""
from __future__ import annotations
import math
import time
import json
import hashlib
from pathlib import Path
from functools import lru_cache
import numpy as np
from .modular_cache import _zero_auxiliary_terms,_zero_auxiliary_vector

SHARED_CATALOG=Path(__file__).with_name('data')/'qubo_mod_n_eq_k_shared_decoders.json'
SHARED_MAXQ2_CATALOG=Path(__file__).with_name('data')/'qubo_mod_n_eq_k_shared_maxQ2.json'


def inverse_leaf_fingerprint(leaf):
    """Content identity of the actual polynomial and affine ports, not metadata.

    Binding a recipe to its parent this way permits unrelated catalog updates
    without accepting a changed coefficient, offset, weight or native width.
    """
    fields=('modulus','target','variables','auxiliary_bits','left_offset','left_weights',
            'right_offset','right_weights','coefficients')
    payload={k:leaf[k] for k in fields}
    return hashlib.sha256(json.dumps(payload,sort_keys=True,separators=(',',':')).encode('utf-8')).hexdigest()


def shared_coefficient_profile_summary(payload):
    lines=['# Verified shared-decoder maxQ2 profile. NOT disjoint radices; adapter costs excluded.']
    for leaf in payload['entries']:
        m=metrics(leaf)
        lines.append(f"n={leaf['modulus']} k=1 shared_vars={leaf['variables']} aux=0 maxQ={m['maxQ']} "
            f"maxh={m['maxh']:g} maxJ={m['maxJ']:g} nnz={m['nnz']} edges={m['quadratic_terms']} "
            f"degree={m['max_degree']} Loffset={leaf['left_offset']} L={tuple(leaf['left_weights'])} "
            f"Roffset={leaf['right_offset']} R={tuple(leaf['right_weights'])}")
    return '\n'.join(lines)+'\n'


def restrict_coefficients(coefficients,aliases,variables):
    """Substitute old x_i = constant_i + sign_i*z_{index_i} exactly.

    A fixed bit has index=None and sign=0. Boolean square terms collapse
    into linear terms. No minimum-energy projection or approximation occurs.
    """
    constant,old_linear,old_pairs=_zero_auxiliary_terms(coefficients,len(aliases))
    linear=[0]*variables;pairs={}
    for index,base,sign in aliases:
        if index is None:
            if base not in (0,1) or sign!=0:raise ValueError('invalid fixed alias')
        elif not (0<=index<variables and (base,sign) in ((0,1),(1,-1))):
            raise ValueError('invalid Boolean alias')
    for value,(index,base,sign) in zip(old_linear,aliases):
        constant+=value*base
        if index is not None:linear[index]+=value*sign
    for (i,j),value in old_pairs.items():
        at,a,s=aliases[i];bt,b,t=aliases[j];constant+=value*a*b
        if at is not None:linear[at]+=value*s*b
        if bt is not None:linear[bt]+=value*t*a
        if at is not None and bt is not None:
            if at==bt:linear[at]+=value*s*t
            else:
                key=tuple(sorted((at,bt)));pairs[key]=pairs.get(key,0)+value*s*t
    return tuple(_zero_auxiliary_vector(constant,linear,pairs))


def quotient_candidate(modulus,entry):
    """Detect constants/equal/complement columns from source zero metadata.

    Metadata is used only to propose the restriction. The reduced polynomial
    and both decoders must subsequently pass verify_shared_leaf; metadata
    alone is not evidence of semantic completeness.
    """
    if entry[7]:raise ValueError('only zero-auxiliary source entries supported')
    left,right=tuple(entry[2]),tuple(entry[3]);n=len(left)+len(right)
    words=sorted({int(a)|(int(b)<<len(left)) for a,b,_ in entry[5]})
    if not words:raise ValueError('empty source zero chart')
    all_rows=(1<<len(words))-1;groups={};aliases=[]
    for i in range(n):
        signature=sum(((word>>i)&1)<<j for j,word in enumerate(words))
        if signature in (0,all_rows):aliases.append((None,int(signature!=0),0));continue
        key=min(signature,signature^all_rows)
        if key not in groups:groups[key]=len(groups)
        complement=int(signature!=key);aliases.append((groups[key],complement,1-2*complement))
    variables=len(groups);decoders=[]
    for weights in ((*left,*([0]*len(right))),(*([0]*len(left)),*right)):
        offset=0;updated=[0]*variables
        for weight,(index,base,sign) in zip(weights,aliases):
            offset+=weight*base
            if index is not None:updated[index]+=weight*sign
        decoders.append((offset%modulus,tuple(value%modulus for value in updated)))
    q=restrict_coefficients(entry[6],aliases,variables)
    auxiliaries=sum(not a and not b for a,b in zip(decoders[0][1],decoders[1][1]))
    return dict(modulus=modulus,target=1,variables=variables,auxiliary_bits=auxiliaries,
        left_offset=decoders[0][0],left_weights=decoders[0][1],
        right_offset=decoders[1][0],right_weights=decoders[1][1],coefficients=q,
        source_variables=n,source_left_basis=left,source_right_basis=right,
        aliases=aliases,source_zero_words=len(words),
        interface='two_overlapping_linear_residue_decoders',
        legacy_disjoint_radix_entry=False,uniform_linear_recurrence_proved=False)


def metrics(leaf):
    n=leaf['variables'];q=leaf['coefficients'];_,linear,pairs=_zero_auxiliary_terms(q,n)
    h=[v/2 for v in linear];edges=0;degree=[0]*n;max_j=0
    for (i,j),value in pairs.items():
        if value:
            edges+=1;degree[i]+=1;degree[j]+=1
            h[i]+=value/4;h[j]+=value/4;max_j=max(max_j,abs(value)/4)
    return dict(maxQ=max(map(abs,q),default=0),nnz=sum(v!=0 for v in q),L1=sum(map(abs,q)),
        quadratic_terms=edges,maxh=max(map(abs,h),default=0),maxJ=max_j,max_degree=max(degree,default=0),
        shared_decoder_ports=sum(bool(a and b) for a,b in zip(leaf['left_weights'],leaf['right_weights'])))


def shared_leaf_rank(leaf):
    """Variables, auxiliaries, raw cap, equal affine radices, NNZ, then L1."""
    m=metrics(leaf)
    same=(leaf['left_offset'],sorted(leaf['left_weights']))==(
        leaf['right_offset'],sorted(leaf['right_weights']))
    return leaf['variables'],leaf['auxiliary_bits'],m['maxQ'],int(not same),m['nnz'],m['L1']


def quotient_affine_candidate(source):
    """Propose a shared quotient of an affine DISJOINT source certificate.

    Source zeros propose equal/complement/constant columns, just as in
    quotient_candidate. Preserve both source offsets; omitting them changes
    the semantic relation. Metadata is not a certificate: verify_shared_leaf
    must independently audit the quotient before publication or use.
    """
    left=tuple(source['left_basis']);right=tuple(source['right_basis'])
    n=len(left)+len(right);modulus=source['modulus']
    if source['target']!=1 or source['auxiliary_bits'] or source['variables']!=n:
        raise ValueError('canonical zero-auxiliary disjoint affine source required')
    words=source.get('expected_raw_zero_words')
    if words is None:words=source.get('verification',{}).get('all_zero_words')
    if not words or any(type(w) is not int or not 0<=w<1<<n for w in words):
        raise ValueError('bounded complete source zero words required as proposals')
    split=len(left);mask=(1<<split)-1
    entry=(1,0,left,right,(),tuple((w&mask,w>>split,0) for w in words),
        tuple(source['coefficients']),())
    candidate=quotient_candidate(modulus,entry)
    for side in ('left','right'):
        offset=source[side+'_offset']
        if type(offset) is not int or not 0<=offset<modulus:raise ValueError('canonical source offset required')
        candidate[side+'_offset']=(candidate[side+'_offset']+offset)%modulus
    candidate.update(source_interface='affine_disjoint_radix_with_forced_aliases',
        source_affine_offsets=(source['left_offset'],source['right_offset']),
        source_zero_metadata_used_only_to_propose_aliases=True)
    return candidate


def complement_shared_leaf(leaf,word):
    """Exact coordinate gauge, preserving decoder offsets and alias provenance.

    Remove stale audits/metrics; the caller must independently re-audit the
    resulting polynomial and decoders. This does not change the variable count,
    coupler magnitudes, Ising field magnitudes, or the abstract interaction graph.
    """
    n=leaf['variables']
    if type(word) is not int or not 0<=word<1<<n:raise ValueError('bounded complement gauge required')
    bits=tuple((word>>i)&1 for i in range(n));updated=dict(leaf)
    updated['coefficients']=restrict_coefficients(leaf['coefficients'],tuple((i,b,1-2*b) for i,b in enumerate(bits)),n)
    for side in ('left','right'):
        old=leaf[side+'_weights']
        updated[side+'_offset']=(leaf[side+'_offset']+sum(w*b for w,b in zip(old,bits)))%leaf['modulus']
        updated[side+'_weights']=tuple(((1-2*b)*w)%leaf['modulus'] for w,b in zip(old,bits))
    for alias_field in ('aliases','decoder_source_aliases'):
        if leaf.get(alias_field):
            updated[alias_field]=tuple((i,base+sign*bits[i],sign*(1-2*bits[i])) if i is not None else (i,base,sign)
                for i,base,sign in leaf[alias_field])
    updated.pop('verification',None);updated.pop('metrics',None)
    if 'affine_count_dag' in updated:
        # Physical complements need a rebuilt count program; never leave a
        # stale first-class certificate attached to a changed polynomial.
        updated['source_affine_count_dag_before_complement'] = updated.pop('affine_count_dag')
    if 'affine_port_lift' in updated:
        updated['source_affine_port_lift_before_complement'] = updated.pop('affine_port_lift')
    updated.update(selected_complement_gauge_word=word,cell_chart_is_before_complement=True)
    return updated


def residues(leaf,bits):
    if len(bits)!=leaf['variables'] or any(bit not in (0,1) for bit in bits):
        raise ValueError('complete physical Boolean assignment required')
    return tuple((leaf[name+'_offset']+sum(w*b for w,b in zip(leaf[name+'_weights'],bits)))%leaf['modulus']
                 for name in ('left','right'))


def verify_shared_leaf(leaf,*,chunk=16384,deadline=None):
    """Independent sparse integer full-cube oracle plus all unit pairs.

    A derived record is accepted only if nonnegative everywhere, all zero
    assignments decode correctly, and every unit inverse has a zero witness.
    Memory is O(chunk*variables), not O(2**variables*variables**2).
    """
    n=leaf['variables'];modulus=leaf['modulus'];q=leaf['coefficients']
    if not 0<=n<=24:raise ValueError('finite full-cube audit limited to24 variables')
    if leaf['target']!=1:raise ValueError('audit the canonical inverse before target scaling')
    if any(type(v) is not int for v in q) or sum(map(abs,q))>=2**60:
        raise ValueError('exact integer coefficients with safe int64 sum required')
    for side in ('left','right'):
        weights=leaf[side+'_weights'];offset=leaf[side+'_offset']
        if len(weights)!=n or not 0<=offset<modulus or any(type(w) is not int or not 0<=w<modulus for w in weights):
            raise ValueError('invalid joint decoder')
    if leaf['auxiliary_bits']!=sum(not a and not b for a,b in zip(leaf['left_weights'],leaf['right_weights'])):
        raise ValueError('hidden auxiliary count mismatch')
    c,linear,pairs=_zero_auxiliary_terms(q,n);linear=[(i,v) for i,v in enumerate(linear) if v]
    pairs=[(i,j,v) for (i,j),v in pairs.items() if v];covered={};zeros=[];gap=None
    for start in range(0,1<<n,chunk):
        if deadline is not None and time.monotonic()>=deadline:raise TimeoutError('full-cube verification unfinished')
        words=np.arange(start,min(start+chunk,1<<n),dtype=np.uint64)
        bits=[((words>>i)&1).astype(np.int64) for i in range(n)]
        energy=np.full(len(words),c,dtype=np.int64)
        for i,v in linear:energy+=v*bits[i]
        for i,j,v in pairs:energy+=v*bits[i]*bits[j]
        if np.any(energy<0):raise ValueError('negative quotient energy')
        values=[]
        for side in ('left','right'):
            value=np.full(len(words),leaf[side+'_offset'],dtype=np.int64)
            for bit,weight in zip(bits,leaf[side+'_weights']):
                if weight:value+=weight*bit
            values.append(value%modulus)
        valid=values[0]*values[1]%modulus==1
        if np.any((energy==0)&~valid):raise ValueError('false semantic zero in quotient')
        if np.any(~valid):
            minimum=int(energy[~valid].min());gap=minimum if gap is None else min(gap,minimum)
        for i in np.flatnonzero(energy==0):
            word=int(words[i]);zeros.append(word);covered.setdefault((int(values[0][i]),int(values[1][i])),word)
    expected={(a,pow(a,-1,modulus)) for a in range(modulus) if math.gcd(a,modulus)==1}
    if set(covered)!=expected:raise ValueError('missing unit pairs in quotient')
    return dict(status='verified',complete_cube_assignments=1<<n,all_zero_words=zeros,
        unit_pairs=len(covered),witnesses=sorted((a,b,w) for (a,b),w in covered.items()),
        invalid_semantic_gap=gap,complete_feature_matrix_allocated=False,integer_arithmetic=True)


def scaled_target(leaf,target):
    """An odd/unit target changes the RIGHT decoder, not the QUBO."""
    modulus=leaf['modulus'];target%=modulus
    if math.gcd(target,modulus)!=1:raise ValueError('unit targets only')
    result=dict(leaf);result.update(target=target,right_offset=target*leaf['right_offset']%modulus,
        right_weights=tuple(target*w%modulus for w in leaf['right_weights']))
    return result


def binary_binding_equations(leaf,left_width,right_width):
    """Expose two exact linear modulo adapters sharing the SAME leaf ports.

    Returns layout and dense coefficient vectors for equations c+sum(w_i*x_i)=0.
    Quotients are nonnegative binary integers. This is a correctness interface,
    not a claim about low-coefficient or sparse QUBO compilation of adapters.
    """
    if min(left_width,right_width)<1 or max((1<<left_width)-1,(1<<right_width)-1)>=leaf['modulus']:
        raise ValueError('binary factor ranges must lie below the modulus')
    n=leaf['variables'];layout={'leaf':tuple(range(n))};cursor=n;equations=[]
    for side,width in (('left',left_width),('right',right_width)):
        layout[side+'_factor']=tuple(range(cursor,cursor+width));cursor+=width
        bound=(leaf[side+'_offset']+sum(leaf[side+'_weights']))//leaf['modulus']
        quotient_width=bound.bit_length()
        layout[side+'_quotient']=tuple(range(cursor,cursor+quotient_width));cursor+=quotient_width
    for side in ('left','right'):
        weights=[0]*cursor;weights[:n]=leaf[side+'_weights']
        for i,port in enumerate(layout[side+'_factor']):weights[port]=-(1<<i)
        for i,port in enumerate(layout[side+'_quotient']):weights[port]=-leaf['modulus']*(1<<i)
        equations.append((leaf[side+'_offset'],tuple(weights)))
    return layout,tuple(equations)


@lru_cache(maxsize=8)
def _audit_signature(modulus,variables,q,left_offset,left,right_offset,right):
    leaf=dict(modulus=modulus,variables=variables,target=1,coefficients=q,
        left_offset=left_offset,left_weights=left,right_offset=right_offset,right_weights=right,
        auxiliary_bits=sum(not a and not b for a,b in zip(left,right)))
    return verify_shared_leaf(leaf)


def verify_shared_leaf_certificate(leaf, *, deadline=None, _proof_depth=0):
    """Replay an explicit large-leaf proof without relaxing the24-bit oracle.

    A count DAG proves global nonnegativity by integer roots and enumerates
    its complete input zero graph. A free-high-orbit proof fully audits its
    bounded core and proves the whole orbit. A typed parent-plus-cell lift
    replays its smaller arithmetic anchor and unique new count outputs.
    None is a claimed full native-cube enumeration. Bare large polynomials
    are still refused.
    """
    if type(_proof_depth)is not int or not 0<=_proof_depth<=4:
        raise ValueError('bounded typed proof recursion required')
    if 'positive_radix_split' in leaf:
        from compiler.positive_radix_split_certificate import verify
        proof=verify(leaf,deadline=deadline)
        return dict(proof,proof_status=proof['status'],proof_method='integer_two_view_radix_split')
    if 'odd_prime_cube' in leaf:
        from compiler.odd_prime_cube import verify
        return verify(leaf,deadline=deadline)
    if 'odd_prime_fourth' in leaf or 'odd_prime_fifth' in leaf:
        from compiler.odd_prime_fourth import verify
        return verify(leaf,deadline=deadline)
    if 'odd_prime_affine_elimination' in leaf:
        from compiler.odd_prime_affine_elimination import verify
        return verify(leaf,deadline=deadline)
    if 'odd_prime_square' in leaf:
        from compiler.odd_prime_square import verify
        return verify(leaf,deadline=deadline)
    if 'prime_square_parent' in leaf:
        from compiler.prime_square_parent_lift import verify
        return verify(leaf,deadline=deadline)
    if 'ternary_successor' in leaf:
        from compiler.ternary_successor_lift import verify
        return verify(leaf,deadline=deadline)
    if 'ternary_collective_pullback' in leaf:
        from compiler.ternary_collective_pullback import verify
        return verify(leaf,deadline=deadline)
    if 'ternary_shifted_series' in leaf:
        from compiler.ternary_shifted_series import verify
        return verify(leaf,deadline=deadline)
    if leaf['variables'] <= 24:
        return verify_shared_leaf(leaf, deadline=deadline)
    if 'affine_count_dag' in leaf:
        from compiler.affine_count_circuit import verify
        proof=verify(leaf);method='integer_affine_count_DAG'
    elif 'free_high_orbit' in leaf:
        from compiler.free_high_orbit_proof import verify
        proof=verify(leaf, deadline=deadline);method='native_core_and_free_high_orbit'
    elif 'affine_port_lift' in leaf:
        from compiler.affine_port_lift_certificate import verify
        proof=verify(leaf,deadline=deadline,proof_depth=_proof_depth);method='parent_plus_integer_affine_port_lift'
    else:
        raise ValueError('large shared leaf requires an independently replayable typed certificate')
    return dict(proof,proof_status=proof['status'],status='verified',proof_method=method)


@lru_cache(maxsize=8)
def _audit_certificate_signature(modulus,variables,q,left_offset,left,right_offset,right,kind,payload):
    leaf=dict(modulus=modulus,target=1,variables=variables,coefficients=q,
        left_offset=left_offset,left_weights=left,right_offset=right_offset,right_weights=right,
        auxiliary_bits=sum(not a and not b for a,b in zip(left,right)))
    if kind not in ('affine_count_dag','free_high_orbit','affine_port_lift','positive_radix_split',
                    'odd_prime_cube','odd_prime_fourth','odd_prime_fifth',
                    'odd_prime_affine_elimination','odd_prime_square','prime_square_parent',
                    'ternary_successor','ternary_collective_pullback','ternary_shifted_series'):
        raise ValueError('unknown large shared proof kind')
    leaf[kind]=json.loads(payload)
    return verify_shared_leaf_certificate(leaf)


def shared_inverse_portfolio(path=SHARED_CATALOG, *, include_adapter_variants=False):
    """Read and deduplicate decoder identities without auditing unselected rows."""
    paths=[Path(path)]
    if Path(path)==SHARED_CATALOG and SHARED_MAXQ2_CATALOG.exists():
        paths.append(SHARED_MAXQ2_CATALOG)
    bank={}
    for candidate_path in paths:
        payload=json.loads(candidate_path.read_text(encoding='utf-8'))
        if payload.get('format')!='cryptoqubo.shared-inverse-leaf-catalog.v1':
            raise ValueError('not an overlapping-decoder catalog')
        population=[*payload['entries'],*payload.get('coefficient_frontier_variants',())]
        if include_adapter_variants and candidate_path==SHARED_CATALOG:
            population.extend(payload.get('adapter_frontier_variants',()))
        for entry in population:
            bank.setdefault(entry['modulus'],{}).setdefault(inverse_leaf_fingerprint(entry),entry)
    return bank


def compile_shared_inverse_variant(entry, target=1, *, coefficient_cap=None):
    """Independently audit this exact (already selected) canonical inverse leaf."""
    if coefficient_cap is not None and (type(coefficient_cap) is not int or coefficient_cap<0):
        raise ValueError('nonnegative integer raw coefficient cap required')
    leaf=dict(entry)
    modulus=leaf['modulus']
    if leaf['target']!=1 or (
        coefficient_cap is not None and max(map(abs,leaf['coefficients']),default=0)>coefficient_cap
    ):
        raise ValueError('variant must be a canonical inverse within the requested coefficient cap')
    for field in ('coefficients','left_weights','right_weights'):leaf[field]=tuple(leaf[field])
    if leaf['auxiliary_bits']:raise ValueError('zero-auxiliary shared leaf required')
    args=(modulus,leaf['variables'],leaf['coefficients'],leaf['left_offset'],leaf['left_weights'],leaf['right_offset'],leaf['right_weights'])
    if leaf['variables']<=24 and not any(k in leaf for k in ('positive_radix_split',
                                                          'odd_prime_cube','odd_prime_fourth','odd_prime_fifth',
                                                          'odd_prime_affine_elimination','odd_prime_square',
                                                          'prime_square_parent','ternary_successor',
                                                          'ternary_collective_pullback','ternary_shifted_series')):
        leaf['verification']=_audit_signature(*args)
    else:
        kind=next((k for k in ('affine_count_dag','free_high_orbit','affine_port_lift','positive_radix_split',
                               'odd_prime_cube','odd_prime_fourth','odd_prime_fifth',
                               'odd_prime_affine_elimination','odd_prime_square',
                               'prime_square_parent','ternary_successor','ternary_collective_pullback',
                               'ternary_shifted_series')if k in leaf),None)
        if kind is None:raise ValueError('large shared leaf requires an independently replayable typed certificate')
        leaf['verification']=_audit_certificate_signature(*args,kind,json.dumps(leaf[kind],sort_keys=True,separators=(',',':')))
    return scaled_target(leaf,target)


def compile_shared_inverse_leaf(modulus,target=1,path=SHARED_CATALOG,*,coefficient_cap=None):
    """Load a finite leaf, independently replay its proof, and scale its target.

    Exact reuse of an existing finite certificate, no optimizer. This DOES
    NOT synthesize unseen widths. The old disjoint-radix API is unchanged.
    With an explicit coefficient_cap, also consider verified coefficient
    frontier variants and the separate finite Q2 profile, choosing the
    fewest variables that satisfy that raw cap. The
    default remains variable-first and never silently substitutes more bits.
    Larger certified count-DAG/free-orbit/parent-cell leaves use their exact
    compositional verifier. The standalone24-variable full-cube guard is unchanged.
    """
    if coefficient_cap is not None and(type(coefficient_cap)is not int or coefficient_cap<0):
        raise ValueError('nonnegative integer raw coefficient cap required')
    paths=[Path(path)]
    if coefficient_cap is not None and Path(path)==SHARED_CATALOG and SHARED_MAXQ2_CATALOG.exists():
        paths.append(SHARED_MAXQ2_CATALOG)
    choices=[]
    for candidate_path in paths:
        payload=json.loads(candidate_path.read_text(encoding='utf-8'))
        if payload.get('format')!='cryptoqubo.shared-inverse-leaf-catalog.v1':
            raise ValueError('not an overlapping-decoder catalog')
        population=payload['entries']
        if coefficient_cap is not None:population=[*population,*payload.get('coefficient_frontier_variants',[])]
        choices.extend(entry for entry in population if entry['modulus']==modulus
                       and(coefficient_cap is None or max(map(abs,entry['coefficients']),default=0)<=coefficient_cap))
    if not choices or(coefficient_cap is None and len(choices)!=1):
        raise ValueError('no unique finite shared leaf for modulus or requested coefficient cap')
    return compile_shared_inverse_variant(min(choices,key=shared_leaf_rank),target,
                                          coefficient_cap=coefficient_cap)


def binary_unit_decoder_ports(leaf,side='right'):
    """Recognize an odd binary decoder, possibly with complemented ports.

    Its exact bounded value is 1+sum(2**j*(z_i XOR complement_i)).
    Thus no quotient, arithmetic circuit, or modular adapter is needed on
    THIS side. This recognition does not apply to arbitrary radix decoders.
    """
    modulus=leaf['modulus']
    if modulus<4 or modulus&(modulus-1):raise ValueError('a dyadic modulus>=4 is required')
    if side not in ('left','right'):raise ValueError('left or right decoder required')
    r=modulus.bit_length()-1;found={};offset=1
    for index,weight in enumerate(leaf[side+'_weights']):
        if not weight:continue
        choices=[(j,negative) for j in range(1,r) for negative in (False,True)
                 if ((-(1<<j) if negative else 1<<j)%modulus)==weight]
        if not choices:raise ValueError('decoder is not signed dyadic binary')
        j,negative=choices[0]
        if j in found:raise ValueError('repeated binary decoder digit')
        found[j]=(index,negative)
        if negative:offset+=1<<j
    if set(found)!=set(range(1,r)):raise ValueError('incomplete odd binary decoder')
    # The top weight has the same residue for either polarity. Resolve that
    # ambiguity from the offset instead of guessing an orientation.
    if offset%modulus!=leaf[side+'_offset']:
        top=r-1;index,negative=found[top];found[top]=(index,not negative)
        offset+=(1<<top)*(-1 if negative else 1)
    if offset%modulus!=leaf[side+'_offset']:raise ValueError('offset is not an odd binary decoder')
    return tuple((j,*found[j]) for j in range(1,r))


def canonicalize_free_high_binary_decoder(leaf, side='right'):
    """Restore a direct binary unit decoder by exact high-subgroup transport.

    For M=2**r, r>=6, H=M/8, an inverse pair satisfies x-y=0 mod8.
    Therefore xy=1 modM iff (x-H*d)(y+H*d)=1 modM, for every integer d:
    the forward direction uses H*(x-y)=0 and H**2=0 modM, and the reverse
    uses the same identities on the shifted inverse pair. No coefficient or
    state changes. This is a decoder transport, not a separator constructor.

    Require exactly three energy-free high digits, and signed binary low
    digits modulo H. Translating each complete free-high orbit preserves
    coverage. Callers independently audit the returned full cube before use.
    """
    m=leaf['modulus'];n=leaf['variables']
    if side not in ('left','right') or leaf['target']!=1 or m<64 or m&(m-1):
        raise ValueError('canonical dyadic inverse and explicit decoder side required')
    if leaf['auxiliary_bits']:raise ValueError('hidden auxiliary not allowed')
    r=m.bit_length()-1;H=m//8;weights=tuple(leaf[side+'_weights'])
    low={};high={};ambiguous=None;new=[0]*n;negative_sum=0
    for index,w in enumerate(weights):
        if not w:continue
        residue=w%H
        if residue:
            matches=[(j,negative) for j in range(1,r-3) for negative in (False,True)
                     if ((-(1<<j) if negative else 1<<j)%H)==residue]
            if not matches:raise ValueError('low decoder is not signed binary modulo the high subgroup')
            j,negative=matches[0]
            if j in low:raise ValueError('repeated low binary decoder digit')
            if len(matches)==2:ambiguous=(index,j)
            low[j]=index;new[index]=(-(1<<j) if negative else 1<<j)%m
            if negative:negative_sum+=1<<j
        else:
            matches=[(j,negative) for j in range(r-3,r) for negative in (False,True)
                     if ((-(1<<j) if negative else 1<<j)%m)==w]
            if not matches:raise ValueError('high decoder requires three free binary digits')
            j,negative=matches[0]
            if j in high:raise ValueError('repeated high binary decoder digit')
            high[j]=index;new[index]=w
            if negative:negative_sum+=1<<j
    if set(low)!=set(range(1,r-3)) or set(high)!=set(range(r-3,r)):
        raise ValueError('incomplete signed binary decoder skeleton')
    offset=(1+negative_sum)%m
    if (offset-leaf[side+'_offset'])%H:
        if ambiguous is None:raise ValueError('offset disagrees with the low binary skeleton')
        index,j=ambiguous;new[index]=(-new[index])%m;offset=(offset+(1<<j))%m
    if (offset-leaf[side+'_offset'])%H:
        raise ValueError('offset cannot be transported within the free high subgroup')
    _,linear,pairs=_zero_auxiliary_terms(leaf['coefficients'],n)
    free=set(high.values())
    if any(linear[i] for i in free) or any(c and (i in free or j in free) for (i,j),c in pairs.items()):
        raise ValueError('the high decoder digits must be energy-free')
    other='left' if side=='right' else 'right';result=dict(leaf)
    result[side+'_weights']=tuple(new);result[side+'_offset']=offset
    result[other+'_weights']=tuple((a+b-c)%m for a,b,c in zip(
        leaf[other+'_weights'],weights,new))
    result[other+'_offset']=(leaf[other+'_offset']+leaf[side+'_offset']-offset)%m
    result.pop('verification',None);result.pop('metrics',None)
    result['free_high_binary_decoder_transport']=dict(side=side,subgroup_step=H,
        energy_free_high_ports=sorted(free),same_polynomial=True,extra_variables=0,
        source_offset=leaf[side+'_offset'],source_weights=weights)
    binary_unit_decoder_ports(result,side)
    return result


def transport_free_ternary_high(leaf,delta,*,offset_delta=0):
    """Exact conditional high-trit transport, not a separator constructor.

    For M=3**e,e>=2,H=M/3, replacing (X,Y) by (X+H*d,Y-H*d)
    preserves the predicate XY==1 modM for ANY integer d. On either
    inverse pair X==Y mod3, so H*d*(Y-X) and H**2*d**2 vanish modM;
    H is divisible by3, giving the converse as well. Products at invalid
    raw words need NOT remain equal; inverse feasibility does remain equal.
    To preserve complete UNIT coverage, require a full, energy-free high
    trit orbit and let the affine d depend only on the OTHER coordinates.
    Independent full-cube verification gates this finite implementation.
    """
    m=leaf['modulus'];n=leaf['variables'];power=m
    while power%3==0 and power:power//=3
    if m<9 or power!=1 or leaf['target']!=1 or leaf['auxiliary_bits']:
        raise ValueError('canonical zero-auxiliary ternary inverse required')
    if len(delta)!=n or any(type(v)is not int for v in delta)or type(offset_delta)is not int:
        raise ValueError('one integer high-phase coefficient per physical port required')
    _,linear,pairs=_zero_auxiliary_terms(leaf['coefficients'],n);active={i for i,v in enumerate(linear)if v}
    for (i,j),v in pairs.items():
        if v:active.update((i,j))
    H=m//3
    high=[i for i in range(n)if i not in active and leaf['left_weights'][i]in(H,2*H)
          and(leaf['left_weights'][i]+leaf['right_weights'][i])%m==0]
    orbit={0}
    for i in high:orbit|={(a+leaf['left_weights'][i])%m for a in tuple(orbit)}
    if orbit!={0,H,2*H} or any(delta[i]%3 for i in high):
        raise ValueError('complete free high orbit and phase independent of its ports required')
    verify_shared_leaf(leaf)
    result=dict(leaf);d=tuple(v%3 for v in delta)
    result['left_offset']=(leaf['left_offset']+H*offset_delta)%m
    result['right_offset']=(leaf['right_offset']-H*offset_delta)%m
    result['left_weights']=tuple((a+H*v)%m for a,v in zip(leaf['left_weights'],d))
    result['right_weights']=tuple((b-H*v)%m for b,v in zip(leaf['right_weights'],d))
    if any(not a and not b for a,b in zip(result['left_weights'],result['right_weights'])):
        raise ValueError('transport would hide an auxiliary port')
    for key in('aliases','decoder_source_aliases','metrics','verification'):
        result.pop(key,None)
    result.update(source_decoder_identity_NOT_claimed=True,
        ternary_high_transport=dict(source_fingerprint=inverse_leaf_fingerprint(leaf),
            subgroup_step=H,delta=d,offset_delta=offset_delta%3,energy_free_high_ports=high,
            whole_polynomial_unchanged=True,full_arithmetic_predicate_unchanged=True,
            unit_coverage_preserved_by_full_high_orbits=True),uniform_linear_recurrence_proved=False)
    result['verification']=verify_shared_leaf(result);result['metrics']=metrics(result)
    return result


def compile_shared_binary_controller_leaf(modulus,path=SHARED_CATALOG):
    """Load a canonical finite inverse chart having a direct odd binary side.

    The ordinary catalog selection is unchanged. Interface-useful alternative
    charts can tie the main entry in size/coefficient quality. Target scaling
    and factor-width binding belong in bind_dyadic_binary_controller, which
    scales the OTHER decoder and preserves the selected binary side.
    """
    payload=json.loads(Path(path).read_text(encoding='utf-8'))
    if payload.get('format')!='cryptoqubo.shared-inverse-leaf-catalog.v1':
        raise ValueError('not an overlapping-decoder catalog')
    choices=[]
    for entry in [*payload['entries'],*payload.get('binary_controller_variants',[])]:
        if entry['modulus']!=modulus or entry['target']!=1 or entry['auxiliary_bits']:continue
        leaf=dict(entry)
        for field in ('coefficients','left_weights','right_weights'):leaf[field]=tuple(leaf[field])
        sides=[]
        for side in ('left','right'):
            try:binary_unit_decoder_ports(leaf,side);sides.append(side)
            except ValueError:pass
        if sides:choices.append((leaf,tuple(sides)))
    if not choices:raise ValueError('no published finite binary-controller inverse chart')
    def rank(item):
        leaf=item[0];m=metrics(leaf)
        return leaf['variables'],m['maxQ'],m['nnz'],m['L1']
    leaf,sides=min(choices,key=rank)
    leaf['verification']=_audit_signature(modulus,leaf['variables'],leaf['coefficients'],
        leaf['left_offset'],leaf['left_weights'],leaf['right_offset'],leaf['right_weights'])
    leaf['binary_controller_sides']=sides
    return leaf


def bind_dyadic_binary_controller(leaf,target,factor_width,side='right'):
    """Scale the OTHER decoder and bind one odd factor for free.

    Ports below factor_width are bit copies/complements, and higher ports
    are fixed constants. Returned bindings are explicit; this does not
    silently relabel the core's variable count or compile the other adapter.
    """
    ports=binary_unit_decoder_ports(leaf,side);modulus=leaf['modulus']
    r=modulus.bit_length()-1;target%=modulus
    if not 1<=factor_width<=r or math.gcd(target,modulus)!=1:
        raise ValueError('bounded odd factor and unit target required')
    if leaf['target']!=1:raise ValueError('start from the canonical inverse leaf')
    other='left' if side=='right' else 'right';updated=dict(leaf)
    updated.update(target=target)
    updated[other+'_offset']=target*leaf[other+'_offset']%modulus
    updated[other+'_weights']=tuple(target*w%modulus for w in leaf[other+'_weights'])
    bindings=tuple(dict(physical_index=index,factor_bit=j if j<factor_width else None,
        complement=negative,fixed_value=None if j<factor_width else int(negative))
        for j,index,negative in ports)
    return updated,dict(side=side,factor_width=factor_width,factor_lsb_fixed=1,bindings=bindings,
        controller_modulo_adapter_variables=0,other_decoder_adapter_compiled=False,
        complete_factorization_range_enforced=False)
