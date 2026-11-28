"""Compact affine valuation routing for nonzero prime-power nonunits.

A valuation branch may swap the two unit decoders and rescale them by
reciprocal units. Adjacent branches share compatible physical columns
directly, paying one AND only for each changed column. The branch count
and unit parent are unchanged. This is not a new unit-inverse compiler.
"""

from copy import deepcopy
from itertools import combinations
import json
from math import gcd

from .modular_cache import _zero_auxiliary_terms
from .shared_inverse_leaf import _audit_signature, _audit_certificate_signature


def _parent_audit(parent,prime):
    n = parent['variables']
    args = (parent['modulus'], n, tuple(parent['coefficients']), parent['left_offset'],
            tuple(parent['left_weights']), parent['right_offset'], tuple(parent['right_weights']))
    if n <= 24:
        return _audit_signature(*args)
    kind = next((k for k in ('affine_count_dag', 'free_high_orbit', 'affine_port_lift') if k in parent), None)
    if kind is None:
        raise ValueError('large parent must carry its typed proof')
    audit = _audit_certificate_signature(*args, kind, json.dumps(parent[kind],sort_keys=True,separators=(',',':')))
    if 'witnesses' in audit:
        return audit
    # Some typed lifts expose the proved full zero chart without decoding it.
    # Recover its witness index afresh, never from archived unverified metadata.
    p = parent['modulus']; covered = {}
    for word in audit['all_zero_words']:
        if type(word) is not int or not 0 <= word < 1 << n:
            raise ValueError('invalid word in proved typed parent chart')
        a,b = tuple((parent[s+'_offset']+sum(w*(word >> i & 1) for i,w in
                    enumerate(parent[s+'_weights'])))%p for s in ('left','right'))
        if a*b % p != 1:
            raise ValueError('typed parent zero word does not decode to an inverse pair')
        covered[a,b] = word
    if len(covered) != audit['unit_pairs'] or len(covered) != p-p//prime:
        raise ValueError('typed parent witness index is incomplete')
    return dict(audit, witnesses=sorted((a,b,w) for (a,b),w in covered.items()))


DYADIC_FORMAT = 'cryptoqubo.sparse-dyadic-routed-valuation-leaf.v1'
ODD_FORMAT = 'cryptoqubo.sparse-odd-prime-power-routed-valuation-leaf.v1'
ROUTED_FORMATS = (DYADIC_FORMAT, ODD_FORMAT)


def prime_power_width(value, prime):
    if type(prime) is not int or prime not in (2,3,5,7,11,13,17,19) or type(value) is not int or value<prime:
        raise ValueError('positive power of a supported prime required')
    width=0
    while value%prime==0:
        width+=1;value//=prime
    if value!=1:raise ValueError('mixed-prime modulus is not a valuation leaf')
    return width


def high_digit_weights(prime):
    width=(prime-1).bit_length()
    low=[1<<i for i in range(width-1)]
    return sorted([*low,prime-1-sum(low)])


def _parameters(parent, t, c, prime):
    p = parent['modulus']
    q = prime_power_width(p,prime)
    if (p>1<<24 or type(t) is not int or not 1<=t<=8192 or type(c) is not int
            or c%prime==0 or parent['target']!=1 or parent['auxiliary_bits']):
        raise ValueError('bounded non-unit lift from a visible unit parent required')
    m=p*prime**t
    if m.bit_length()>8193:raise ValueError('explicit decoder bit-size guard exceeded')
    n = parent['variables']
    if any(not 0 <= parent[s+'_offset'] < p or (prime==2 and parent[s+'_offset']%2!=1)
           or len(parent[s+'_weights']) != n
           or any(not 0 <= w < p or (prime==2 and w%2) for w in parent[s+'_weights'])
           for s in ('left', 'right')):
        raise ValueError('canonical affine unit decoders required')
    if n + (n+1+2*len(high_digit_weights(prime)))*t > 250000:
        raise ValueError('bounded sparse output required')
    return p, m, n, q


def _side(parent, swapped, which):
    s = ('left', 'right')[which ^ swapped]
    return (parent[s+'_offset'], *parent[s+'_weights'])


def _branches(parent, powers, m, route):
    t=len(powers)-1
    for i, (swap, u) in enumerate(route):
        yield tuple(tuple(w * factor % m for w in _side(parent, swap, side))
                    for side, factor in enumerate((u*powers[i],pow(u,-1,m)*powers[t-i])))


def _shareable(before, after, lp, rp):
    # A branch's high digits freely compensate for multiples of its port
    # periods. Adjacent periods are nested, so the two congruences intersect
    # exactly when they agree modulo the smaller period on each side.
    return [(a-x)%lp == (b-y)%rp == 0 for a,b,x,y in
            zip(before[0][1:], before[1][1:], after[0][1:], after[1][1:])]


def valuation_route(parent, t, *, prime=2):
    """Minimum changed-column count in this fixed small orientation alphabet."""
    p, m, n, _ = _parameters(parent, t, 1, prime)
    if not n:
        return ((0, 1),)*(t+1), 0
    palette=(1,-1,3,-3) if prime==2 else (1,-1,2,-2,3,-3,5,-5)
    alphabet=[(s,u) for s in (0,1) for u in sorted({v%m for v in palette if v%prime})]
    starts = [(0, 1), (1, 1)]
    powers=[prime**i for i in range(t+1)]
    states = [(first, next(_branches(parent,powers,m,[first])), 0) for first in starts]
    inverses={u:pow(u,-1,m) for _,u in alphabet}
    history = []
    for i in range(1, t+1):
        next_states, back = [], []
        for flip, u in alphabet:
            factors = u*powers[i], inverses[u]*powers[t-i]
            cols = tuple(tuple(w*factor % m for w in _side(parent, flip, s))
                         for s, factor in enumerate(factors))
            cost, idx = min((old_cost + n - sum(_shareable(old,cols,p*powers[i-1],p*powers[t-i])), j)
                            for j, (_, old, old_cost) in enumerate(states))
            next_states.append(((flip, u), cols, cost)); back.append(idx)
        history.append(back); states = next_states
    gate_count, i = min((cost, i) for i, (_, _, cost) in enumerate(states))
    path = []
    for back in reversed(history):
        path.append(alphabet[i]); i = back[i]
    return (starts[i], *reversed(path)), gate_count


def _check_route(route, t, m):
    if (len(route) != t+1 or any(len(item) != 2 or type(item[0]) is not int or item[0] not in (0, 1)
            or type(item[1]) is not int or not 0 < item[1] < m or gcd(item[1],m)!=1 for item in route)):
        raise ValueError('one exact swap and unit scaler required for every valuation')


def balanced_gate_phases(Z):
    """Give each vertex nearly equal counts of the three capped AND phases.

    Split the selector/parent incidence graph into degree-3 chunks and
    properly edge-color the resulting bipartite graph. Every full chunk
    sees each color once; only the at-most-two-edge remainder can contribute
    a nonzero diagonal correction, of magnitude at most one.
    """
    at_source={}; adjacency={}; colors={}
    for j,row in enumerate(Z):
        for rank,(i,z) in enumerate(row.items()):
            count=at_source.get(i,0);at_source[i]=count+1
            u,v=(0,j,rank//3),(1,i,count//3)
            U,V=adjacency.setdefault(u,{}),adjacency.setdefault(v,{})
            a=next(c for c in range(1,4) if c not in U)
            b=next(c for c in range(1,4) if c not in V)
            if a!=b:
                # u lacks a. The alternating a/b path begins with b and
                # cannot reach v: reaching the opposite side requires an
                # odd length, whereas v lacks b and would be reached via a.
                path=[];q=u;wanted=b
                while wanted in adjacency[q]:
                    other,port=adjacency[q][wanted]
                    path.append((q,wanted,other,port));q=other;wanted=a+b-wanted
                if q==v:raise ValueError('invalid bipartite alternating path')
                for x,c,y,_ in path:
                    del adjacency[x][c];del adjacency[y][c]
                for x,c,y,port in path:
                    f=a+b-c;adjacency[x][f]=(y,port);adjacency[y][f]=(x,port);colors[port]=f
            U[b]=(v,z); V[b]=(u,z); colors[z]=b
    return colors


def compile_routed_valuation_leaf(parent, t, *, target_unit=1, route=None, bounded_fanout=False,
                                  preserve_maxq2=False, prime=2):
    """Optionally preserve maxQ2 with local gate phases, at the same width.

    Valuation one permits any maxQ2 parent. For multiple branches use a
    maxQ2 parent with unit-bounded diagonal biases. Phases must still pass
    the separate affine-port visibility and exact proof checks.
    """
    p, m, n, q = _parameters(parent,t,target_unit,prime)
    c = target_unit % m
    if route is None:
        route, _ = valuation_route(parent,t,prime=prime)
    _check_route(route, t, m)
    audit = _parent_audit(parent,prime)
    powers=[prime**i for i in range(t+1)]
    digit=high_digit_weights(prime)
    original = list(_branches(parent,powers,m,route))
    share = [_shareable(a,b,p*powers[j],p*powers[t-1-j]) for j,(a,b) in enumerate(zip(original,original[1:]))]
    branches = [tuple(map(list, row)) for row in original]
    # In each consecutive run of shareable columns, use the strictest
    # representative: rightmost branch on L, leftmost branch on R. Nested
    # prime-power congruences make pairwise compatibility sufficient for the run.
    for j in reversed(range(t)):
        for i, common in enumerate(share[j], 1):
            if common:branches[j][0][i] = branches[j+1][0][i]
    for j in range(t):
        for i, common in enumerate(share[j], 1):
            if common:branches[j+1][1][i] = branches[j][1][i]
    deltas = [tuple(tuple((b-a) % m for a, b in zip(A, B)) for A, B in zip(before, after))
              for before, after in zip(branches, branches[1:])]
    active = [[i for i in range(n) if d[0][i+1] or d[1][i+1]] for d in deltas]
    uses = [0]*n
    for changed in active:
        for i in changed:uses[i]+=1
    multiplicities = [max(1, k | 1) if bounded_fanout else 1 for k in uses]
    total = sum(multiplicities)+(1+2*len(digit))*t+sum(uses)
    if total > 250000:raise ValueError('bounded sparse output required')
    cursor = 0
    def allocate(k):
        nonlocal cursor
        start = cursor; cursor += k
        return list(range(start, cursor))
    X = [allocate(k) for k in multiplicities]
    S=allocate(t)
    H,K=([allocate(len(digit)) for _ in range(t)] for _ in range(2))
    Z = [dict(zip(changed, allocate(len(changed)))) for changed in active]
    linear = [0]*total; L = [0]*total; R = [0]*total; pairs = {}
    C, qL, qP = _zero_auxiliary_terms(parent['coefficients'], n)
    base = [side[0] for side in branches[0]]
    phases = {}
    if preserve_maxq2:
        if max(map(abs,parent['coefficients'][:-1]),default=0)>2 or (t>1 and any(abs(v)>1 for v in qL)):
            raise ValueError('maxQ2 preservation requires a compatible maxQ2 unit parent')
        if t==1:
            cursor=0
            for i,z in Z[0].items():
                # Flip s, leaving its diagonal unchanged, unless the parent x
                # diagonal is already +2. Then flip x or both, in alternation.
                phases[z]=1 if qL[i]<2 else 2+(cursor%2)
                cursor+=int(qL[i]==2)
        elif bounded_fanout:
            # A source copy serves at most one AND. It has at most two
            # positive COPY contributions, so only choose phases that do
            # not increase its field. Alternate +1 and -1 at the selector.
            phases={z:2+(rank%2) for row in Z for rank,z in enumerate(row.values())}
        else:
            phases=balanced_gate_phases(Z)

    def edge(a, b, k):
        uv = min(a, b), max(a, b); pairs[uv] = pairs.get(uv, 0)+k

    for i, group in enumerate(X):
        linear[group[0]] += qL[i]
        for j, v in enumerate(group):
            sign = 1 if j < (len(group)+1)//2 else -1
            L[v], R[v] = (sign*side[i+1] for side in branches[0])
        for a, b in zip(group, group[1:]):
            linear[a] += 1; linear[b] += 1; edge(a, b, -2)
    for (i, k), value in qP.items():
        if value:edge(X[i][0], X[k][0], value)

    used = [0]*n
    for j, s in enumerate(S):
        L[s], R[s] = (d[0] for d in deltas[j])
        for i, z in Z[j].items():
            x = X[i][used[i] if bounded_fanout else 0]; used[i] += 1
            phase = phases.get(z,0)
            sv,xv,zv,sx,sz,xz,cv = ((0,0,3,1,-2,-2,0),(0,1,1,-1,2,-2,0),
                                     (1,0,1,-1,-2,2,0),(-1,-1,-1,1,2,2,1))[phase]
            linear[s]+=sv; linear[x]+=xv; linear[z]+=zv; C+=cv
            edge(s,x,sx);edge(s,z,sz);edge(x,z,xz)
            for side,W in enumerate((L,R)):
                d=deltas[j][side][i+1]
                # z=(s^f_s)(x^f_x). On this cell sx is exactly z,
                # x-z, s-z, or z+s+x-1, respectively.
                W[z] = -d if phase in (1,2) else d
                if phase & 1:W[x]+=d
                if phase & 2:W[s]+=d
                if phase==3:base[side]-=d
        # Each bounded high digit has a free Boolean word on its own branch.
        for h,k,d in zip(H[j],K[j],digit):
            L[h]=d*p*powers[j]; R[k]=d*p*powers[t-1-j]
            edge(s,h,1);edge(s,k,-1);linear[k]+=1
        if j:edge(S[j-1], s, -1); linear[s] += 1
    L = [w % m for w in L]; R = [c*w % m for w in R]
    if any(not a and not b for a, b in zip(L, R)):
        raise ValueError('unexpected invisible coordinate in routed valuation leaf')
    if preserve_maxq2 and (any(abs(v)>2 for v in linear) or any(abs(v)>2 for v in pairs.values())):
        raise ValueError('routed maxQ2 invariant failed')
    if prime==2:H,K=([g[0] for g in bank] for bank in (H,K))
    layout=dict(copies=X, selectors=S, left_highs=H, right_highs=K,
                products=[list(row.items()) for row in Z])
    if phases:layout['product_phases']=sorted(phases.items())
    extra={} if prime==2 else dict(prime=prime, high_digit_weights=digit)
    return dict(format=DYADIC_FORMAT if prime==2 else ODD_FORMAT, modulus=m,
                target=(c*powers[t])%m, target_unit=c,residual_width=q,valuation=t,
                variables=total, auxiliary_bits=0, bounded_fanout=bool(bounded_fanout),
                interface='two_overlapping_linear_residue_decoders', legacy_disjoint_radix_entry=False,
                left_offset=base[0] % m, right_offset=c*base[1] % m,
                left_weights=L, right_weights=R, constant=C, linear=linear,
                quadratic=[[a,b,v] for (a,b),v in sorted(pairs.items()) if v],
                unit_parent=deepcopy(parent), parent_verification=deepcopy(audit),
                route=[list(item) for item in route],
                layout=layout,
                uniform_linear_unit_inverse_compiler_proved=False,**extra)


def _high_cells(leaf):
    H,K=leaf['layout']['left_highs'],leaf['layout']['right_highs']
    if leaf['format']==DYADIC_FORMAT:return ([[v] for v in H],[[v] for v in K],[1])
    return H,K,leaf['high_digit_weights']


def verify_routed_valuation(leaf):
    """Independently replay the parent, local relations and affine identities."""
    parent, t, c = (leaf[k] for k in ('unit_parent', 'valuation', 'target_unit'))
    prime=leaf.get('prime',2)
    p, m, n, q = _parameters(parent,t,c,prime)
    powers=[prime**i for i in range(t+1)]
    audit = _parent_audit(parent,prime); route = leaf['route']
    _check_route(route, t, m)
    if (not 0<c<m or leaf['format']!=(DYADIC_FORMAT if prime==2 else ODD_FORMAT)
            or (leaf['modulus'],leaf['residual_width'],leaf['target'])!=(m,q,c*powers[t]%m)):
        raise ValueError('incorrect routed target')
    X,S,rows=(leaf['layout'][key] for key in ('copies','selectors','products'))
    H,K,digit=_high_cells(leaf)
    if (len(digit)!=(prime-1).bit_length() or any(type(d) is not int or d<1 for d in digit)
            or sum(digit)!=prime-1 or set(sum(d*(mask>>i&1) for i,d in enumerate(digit))
            for mask in range(1<<len(digit)))!=set(range(prime))):
        raise ValueError('high-digit basis must cover precisely 0 through prime-1')
    Z = [dict(row) for row in rows]; size = leaf['variables']
    raw_phases = leaf['layout'].get('product_phases',())
    phases = dict(raw_phases)
    ports = [i for chain in X for i in chain]+S+[v for group in (*H,*K) for v in group]+[v for row in rows for _,v in row]
    if (len(X) != n or any(not chain or not len(chain)&1 for chain in X)
            or any(len(seq) != t for seq in (S,H,K,Z)) or sorted(ports) != list(range(size))
            or any(len(g)!=len(digit) for g in (*H,*K))
            or any(list(row) != sorted(set(row)) or any(not 0 <= i < n for i in row)
                   for row in Z)):
        raise ValueError('invalid routed component layout')
    if (len(phases)!=len(raw_phases) or not phases.keys() <= {v for row in Z for v in row.values()}
            or any(type(f) is not int or not 1<=f<=3 for f in phases.values())):
        raise ValueError('invalid routed product polarity')
    expected = {}
    def add(key, value):
        key = tuple(sorted(key)); expected[key] = expected.get(key, 0)+value
    def truth(ports, values):
        # Multilinear truth-table interpolation, independent of the emitter.
        k = len(ports); coeffs = list(values)
        for bit in range(k):
            for mask in range(1 << k):
                if mask >> bit & 1:coeffs[mask] -= coeffs[mask ^ (1 << bit)]
        for mask, value in enumerate(coeffs):
            key = [port for j,port in enumerate(ports) if mask >> j & 1]
            if value:
                if len(key)>2:raise ValueError('invalid quadratic local cell')
                add(key, value)
    q = parent['coefficients']; add((), q[-1])
    for i, chain in enumerate(X):
        add((chain[0],), q[i])
        for a,b in zip(chain,chain[1:]):truth((a,b), (0,1,1,0))
    for at,(i,j) in enumerate(combinations(range(n),2),n):add((X[i][0],X[j][0]),q[at])
    used = [0]*n
    for j,s in enumerate(S):
        for i,z in Z[j].items():
            idx = used[i] if leaf['bounded_fanout'] else 0
            if idx>=len(X[i]):raise ValueError('missing bounded-fanout copy')
            used[i] += 1; f=phases.get(z,0)
            table=(0,0,0,1,3,1,1,0)
            truth((s,X[i][idx],z), tuple(table[word^f] for word in range(8)))
        for h in H[j]:truth((s,h),(0,0,0,1))
        for k in K[j]:truth((s,k),(0,0,1,0))
        if j:truth((S[j-1],s), (0,0,1,0))
    if any(len(chain)!=(max(1, k|1) if leaf['bounded_fanout'] else 1) for chain,k in zip(X,used)):
        raise ValueError('unexpected replica count')
    if len(leaf['linear']) != size:raise ValueError('incorrect linear polynomial size')
    actual = {(): leaf['constant'], **{(j,):v for j,v in enumerate(leaf['linear'])}}
    for i,j,v in leaf['quadratic']:
        if type(v) is not int or not v or not 0<=i<j<size or (i,j) in actual:
            raise ValueError('noncanonical routed coupler')
        actual[i,j] = v
    if (any(type(v) is not int for v in actual.values()) or
            {k:v for k,v in actual.items() if v} != {k:v for k,v in expected.items() if v}):
        raise ValueError('not the exact sum of nonnegative routed cells')
    for side_idx, side in enumerate(('left','right')):
        w = leaf[side+'_weights']; offset = leaf[side+'_offset']
        if len(w)!=size or any(type(v) is not int or not 0<=v<m for v in [offset,*w]):
            raise ValueError('noncanonical routed decoder')
        coeffs = [sum(w[i] for i in group) for group in X]; constant = offset
        scale = 1 if side_idx == 0 else c
        for j in range(t):
            for h,k,d in zip(H[j],K[j],digit):
                v=(d*p*powers[j],0) if side_idx==0 else (0,c*d*p*powers[t-1-j])
                if (w[h],w[k])!=tuple(z%m for z in v):raise ValueError('incorrect routed high-bit coefficient')
            for col,z in Z[j].items():
                f=phases.get(z,0); sf,xf=f&1,f>>1
                constant+=w[z]*sf*xf;coeffs[col]+=w[z]*sf*(1-2*xf)
        for i,(swap,u) in enumerate(route):
            source = ('left','right')[side_idx ^ swap]
            scale_i=scale*(u*powers[i] if side_idx==0 else pow(u,-1,m)*powers[t-i])
            period=p*powers[i if side_idx==0 else t-i]
            if ((constant-scale_i*parent[source+'_offset']) % period or
                    any((a-scale_i*b)%period for a,b in zip(coeffs,parent[source+'_weights']))):
                raise ValueError('branch decoder does not match exact valuation')
            if i<t:
                constant += w[S[i]]
                for col,z in Z[i].items():
                    f=phases.get(z,0); sf,xf=f&1,f>>1
                    delta=w[z]*(1-2*sf)
                    constant+=delta*xf; coeffs[col]+=delta*(1-2*xf)
    if leaf['auxiliary_bits'] or any(not a and not b for a,b in zip(leaf['left_weights'],leaf['right_weights'])):
        raise ValueError('unexpected hidden routed coordinate')
    return dict(status='exact_routed_valuation_components_verified', parent_unit_pairs=audit['unit_pairs'],
                valid_semantic_pairs=(t+1)*(m-m//prime), local_product_cells=sum(used),
                local_COPY_cells=sum(map(len,X))-n, domain_wall_cells=t-1,
                gated_high_cells=2*t*len(digit), complete_polynomial_identity=True, integer_arithmetic=True,
                changed_columns_paid_once=True, unit_compiler_proved=False)


def routed_witness(leaf, a, b, *, parent_index=None):
    from .dyadic_valuation_leaf import decode, energy
    p = leaf['unit_parent']['modulus']; m, t = leaf['modulus'], leaf['valuation']
    if (type(a) is not int or type(b) is not int or not 0<a<m or not 0<b<m
            or not 0<leaf['target']<m or a*b%m!=leaf['target']):
        raise ValueError('matching canonical nonzero semantic pair required')
    prime=leaf.get('prime',2)
    i=0; A=a
    while A%prime==0:A//=prime;i+=1
    if i>t:raise ValueError('operand valuation outside the supported target split')
    b0 = b * pow(leaf['target_unit'],-1,m) % m; swap,u = leaf['route'][i]
    v0,v1=A*pow(u,-1,p)%p,(b0//prime**(t-i))*u%p
    x,y = (v1,v0) if swap else (v0,v1)
    if parent_index is None:
        parent_index={(l,r):w for l,r,w in leaf['parent_verification']['witnesses']}
    word = parent_index[x,y]
    layout = leaf['layout']; bits = [0]*leaf['variables']
    phases = dict(layout.get('product_phases',()))
    for j, chain in enumerate(layout['copies']):
        for port in chain:bits[port] = word >> j & 1
    for j,s in enumerate(layout['selectors']):
        bits[s] = int(j < i)
        for k,z in layout['products'][j]:
            f=phases.get(z,0);bits[z]=(bits[s]^(f&1))*((word >> k & 1)^(f>>1))
    u0,v0 = decode(leaf,bits)
    # Undo the external unit multiplier before computing the right high digits.
    delta_a = (a-u0)%m; delta_b = (b-v0)*pow(leaf['target_unit'],-1,m)%m
    H,K,digits=_high_cells(leaf)
    delta_a//=p*prime**i;delta_b//=p*prime**(t-i)
    representation={}
    for mask in range(1<<len(digits)):
        word=tuple(mask>>k&1 for k in range(len(digits)))
        representation.setdefault(sum(w*z for w,z in zip(digits,word)),word)
    for j in range(i,t):
        delta_a,value=divmod(delta_a,prime)
        for axis,z in zip(H[j],representation[value]):bits[axis]=z
    for j in reversed(range(i)):
        delta_b,value=divmod(delta_b,prime)
        for axis,z in zip(K[j],representation[value]):bits[axis]=z
    if decode(leaf,bits)!=(a,b) or energy(leaf,bits)!=0:
        raise ValueError('routed semantic witness failed exact replay')
    return tuple(bits)
