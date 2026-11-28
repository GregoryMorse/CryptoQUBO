"""Construct x²=y mod 2**r with overlapping affine readouts.

No optimizer or truth table of the global square is needed. Only products
whose place value survives truncation are exposed. Every product state is
an output radix port, not a hidden auxiliary.
"""
from collections import defaultdict
from itertools import combinations
import json
from pathlib import Path


SQUARE_CATALOG = Path(__file__).with_name('data')/'qubo_modular_square_shared_dyadic.json'


def balanced_phases(edges):
    """Bias-balance any simple product graph without copies.

    Remove edge-disjoint three-edge trails. The middle edge contributes
    (-1,-1); its neighbors each contribute +1 to the adjacent middle
    endpoint. Every trail contributes zero net diagonal on every input.
    All leftover edges have a leaf endpoint; charge +1 to such an endpoint.
    """
    remaining = {tuple(sorted(e)) for e in edges}
    adj = defaultdict(set)
    for i, j in remaining:
        if i == j:
            raise ValueError('products must have two distinct inputs')
        adj[i].add(j)
        adj[j].add(i)
    phase = {}

    def positive(edge, endpoint):
        phase[edge] = 2 if edge[0] == endpoint else 1

    # Degrees only decrease: an edge ineligible when reached cannot later
    # become the middle of a trail.
    for i, j in sorted(remaining):
        if (i,j) not in remaining or len(adj[i]) < 2 or len(adj[j]) < 2:
            continue
        a, b = min(adj[i]-{j}), min(adj[j]-{i})
        first, last = tuple(sorted((a,i))), tuple(sorted((j,b)))
        positive(first,i)
        phase[i,j] = 3
        positive(last,j)
        for u,v in (first,(i,j),last):
            remaining.remove((u,v))
            adj[u].remove(v)
            adj[v].remove(u)
    for i, j in sorted(remaining):
        positive((i,j),i if len(adj[i])==1 else j)
    return phase


def _oriented_phases(edges, negative, capacity):
    """Match each remaining edge to one endpoint's free diagonal slot."""
    negative = frozenset(negative)
    degrees = defaultdict(int)
    for i,j in negative:
        degrees[i] += 1
        degrees[j] += 1
    owners = {}

    def place(edge, visited):
        for vertex in edge:
            for slot in range(capacity+degrees[vertex]):
                key = vertex,slot
                if key in visited:
                    continue
                visited.add(key)
                if key not in owners or place(owners[key],visited):
                    owners[key] = edge
                    return True
        return False

    for edge in edges:
        if edge not in negative and not place(edge,set()):
            return None
    return {**dict.fromkeys(negative,3),
            **{e:2 if v==e[0] else 1 for (v,_),e in owners.items()}}


def _product_edges(exponent):
    return tuple((i,j) for i in range(exponent)
                 for j in range(i+1,exponent-i-1))


def _assemble(exponent, edges, phases, method):
    m = 1 << exponent
    n = exponent+len(edges)
    x = [1<<j for j in range(exponent)]+[0]*len(edges)
    y = [(1<<(2*j))%m for j in range(exponent)]+[0]*len(edges)
    q = [0]*n
    pairs = []
    cells = []
    constant = offset = 0
    for z,(i,j) in enumerate(edges,exponent):
        f = phases[i,j]
        li,lj,lz,ij,iz,jz,c = (
            (0,0,3,1,-2,-2,0),(0,1,1,-1,2,-2,0),
            (1,0,1,-1,-2,2,0),(-1,-1,-1,1,2,2,1)
        )[f]
        q[i] += li
        q[j] += lj
        q[z] += lz
        pairs.extend(((i,j,ij),(i,z,iz),(j,z,jz)))
        constant += c
        weight = 1 << (i+j+1)
        # Expand x_i*x_j from z=(x_i XOR a)*(x_j XOR b).
        if f & 1: y[j] += weight
        if f & 2: y[i] += weight
        if f == 3: offset -= weight
        y[z] = -weight if f in (1,2) else weight
        cells.append((i,j,z,f))
    return dict(format='cryptoqubo.shared-dyadic-square.v1',modulus=m,exponent=exponent,
        relation='x_squared_equals_y_mod_m',variables=n,auxiliary_bits=0,
        input_offset=0,input_weights=x,output_offset=offset%m,output_weights=[w%m for w in y],
        energy_offset=constant,linear=q,quadratic=sorted(pairs),cells=cells,method=method)


def square_metrics(leaf):
    q = leaf['linear']
    pairs = leaf['quadratic']
    h4 = [2*a for a in q]
    degree = [0]*len(q)
    for i,j,v in pairs:
        degree[i]+=1
        degree[j]+=1
        h4[i]+=v
        h4[j]+=v
    j = max((abs(v) for _,_,v in pairs),default=0)
    diagonal = max(map(abs,q),default=0)
    return dict(variables=len(q),auxiliary_bits=leaf['auxiliary_bits'],
        quadratic_terms=len(pairs),max_degree=max(degree,default=0),
        max_binary_linear=diagonal,max_binary_coupling=j,
        maxQ_excluding_offset=max(diagonal,j),maxQ_including_offset=max(diagonal,j,abs(leaf['energy_offset'])),
        max_ising_h=max(map(abs,h4),default=0)/4,max_ising_J=j/4)


def compile_shared_dyadic_square(exponent):
    """Use r+floor((r-1)^2/4) variables; all physical coefficients <=2.

    The generic three-edge-trail construction applies at every width.
    At the small widths where possible, also keep the irrelevant energy
    offset <=2 by matching edges to endpoint slots with at most two
    double-negative cells. This search is polynomial in the product count.
    """
    if type(exponent) is not int or exponent < 1:
        raise ValueError('positive integer exponent required')
    edges = _product_edges(exponent)
    # For raw cap 2, an output coefficient 3 is forbidden; the only
    # offset-1 phase consumes one of the two offset units. Throw away
    # impossible budgets before constructing a matching.
    active = len({v for e in edges for v in e})
    if len(edges) <= 2*active+6:
        for count in range(max(0,(len(edges)-2*active+2)//3),3):
            for negative in combinations(edges,count):
                phases = _oriented_phases(edges,negative,2)
                if phases is not None:
                    return _assemble(exponent,edges,phases,'small_offset_matching')
    return _assemble(exponent,edges,balanced_phases(edges),'three_edge_trails')


def square_witness(leaf, x):
    r = leaf['exponent']
    if type(x) is not int or not 0 <= x < leaf['modulus']:
        raise ValueError('canonical input residue required')
    out = [(x>>i)&1 for i in range(r)]
    for i,j,z,f in leaf['cells']:
        if z != len(out):
            raise ValueError('non-topological square cell order')
        out.append((out[i]^(f&1))*(out[j]^(f>>1)))
    return tuple(out)


def verify_shared_dyadic_square(leaf):
    """Replay sparse polynomial and the output identity without a big cube."""
    r = leaf['exponent']
    if type(r) is not int or r<1 or leaf['format']!='cryptoqubo.shared-dyadic-square.v1':
        raise ValueError('unrecognized square family')
    m = 1<<r
    expected_edges = {(i,j) for i in range(r) for j in range(i+1,r)
                      if 2*(1<<i)*(1<<j)%m}
    # Every input coordinate is an ordinary binary bit. All remaining
    # coordinates are distinct product outputs, so the witnesses exist for
    # every input word and the local nonnegative cells are sufficient.
    n = r+len(expected_edges)
    if (leaf['modulus']!=m or leaf['relation']!='x_squared_equals_y_mod_m'
            or leaf['variables']!=n or leaf['auxiliary_bits']!=0
            or leaf['input_offset']!=0 or leaf['input_weights']!=[1<<i for i in range(r)]+[0]*(n-r)
            or len(leaf['output_weights'])!=n or len(leaf['cells'])!=n-r):
        raise ValueError('not a complete typed square layout')
    Q = defaultdict(int)
    output = defaultdict(int)
    output[()] = leaf['output_offset']
    for i,value in enumerate(leaf['output_weights']):
        if type(value) is not int or not 0 <= value < m:
            raise ValueError('noncanonical output coefficient')
        if i<r:output[i,] += value
    if type(output[()]) is not int or not 0<=output[()]<m:
        raise ValueError('noncanonical output offset')
    for z0,(i,j,z,f) in enumerate(leaf['cells'],r):
        if z!=z0 or (i,j) not in expected_edges or type(f) is not int or not 1<=f<=3:
            raise ValueError('missing, duplicate, or noncapped product cell')
        expected_edges.remove((i,j))
        W = [i,j,z]
        table = []
        for row in range(8):
            a,b,c = row&1,(row>>1)&1,(row>>2)&1
            u,v = a^(f&1),b^(f>>1)
            value = u*v-2*u*c-2*v*c+3*c
            if value<0 or (value==0)!=(c==u*v):
                raise AssertionError('local truth table is not a product indicator')
            table.append(value)
        for pos in (1,2,4):
            for row in range(8):
                if row&pos:table[row]-=table[row^pos]
        for row,value in enumerate(table):
            if row==7 and value:raise ValueError('local contribution is not quadratic')
            Q[tuple(W[k] for k in range(3) if row>>k&1)] += value
        # Independently substitute the actual on-shell product readout.
        t = leaf['output_weights'][z]
        if not t:raise ValueError('an exposed product has no residue weight')
        a,b = f&1,f>>1
        output[()] += t*a*b
        output[i,] += t*(1-2*a)*b
        output[j,] += t*(1-2*b)*a
        output[i,j] += t*(1-2*a)*(1-2*b)
    actual = {(i,):v for i,v in enumerate(leaf['linear'])}
    actual[()] = leaf['energy_offset']
    for i,j,v in leaf['quadratic']:
        if not 0<=i<j<n or not v or (i,j) in actual:
            raise ValueError('noncanonical square coupling')
        actual[i,j] = v
    if (len(leaf['linear'])!=n or any(type(v) is not int for v in actual.values())
            or {k:v for k,v in actual.items() if v}!={k:v for k,v in Q.items() if v}):
        raise ValueError('stored quadratic is not the exact sum of product cells')
    if expected_edges or (output[()]%m) or any((output[i,]-(1<<(2*i)))%m for i in range(r)):
        raise ValueError('incorrect affine square readout')
    for i,j,_,_ in leaf['cells']:
        if (output[i,j]-(1<<(i+j+1)))%m:
            raise ValueError('incorrect product weight in square readout')
    if square_metrics(leaf)['maxQ_excluding_offset']>2:
        raise ValueError('phase assignment did not keep the physical coefficient cap')
    return dict(status='symbolically_verified',all_residues=m,full_qubo_checked_by_cell_replay=True,
                checked_local_truth_rows=8*len(leaf['cells']),zero_gap_at_least_one=True)


def catalog_shared_dyadic_square(modulus, path=SQUARE_CATALOG):
    """Load a compact recipe, reconstruct it, and replay its proof."""
    if type(modulus) is not int or modulus<2 or modulus&(modulus-1):
        raise ValueError('power-of-two modulus required')
    data = json.loads(Path(path).read_bytes())
    if data['format']!='cryptoqubo.shared-dyadic-square-catalog.v1':
        raise ValueError('wrong shared square recipe catalog')
    matches = [x for x in data['entries'] if x['modulus']==modulus]
    if len(matches)!=1:
        raise ValueError('modulus missing or duplicated in the compact square catalog')
    record, = matches
    leaf = compile_shared_dyadic_square(modulus.bit_length()-1)
    if (record['metrics']!=square_metrics(leaf) or record['method']!=leaf['method']
            or record['input_offset']!=leaf['input_offset']
            or record['output_offset']!=leaf['output_offset']
            or record['input_weights']!=leaf['input_weights']
            or record['output_weights']!=leaf['output_weights']):
        raise ValueError('catalog recipe and reconstructed core disagree')
    verify_shared_dyadic_square(leaf)
    return leaf


def bind_shared_square_binary_input(leaf, inputs, *, namespace='shared_square'):
    """Reuse existing little-endian binary wires; return an affine output.

    Integer tokens 0 and 1 are fixed inputs; shorter lists are zero padded.
    High bits of a wide source are ignored by the modulus. Product gates
    with a fixed endpoint collapse to constants or literals, with no new
    state. This does NOT bind the affine output to a separate binary word.
    """
    verify_shared_dyadic_square(leaf)
    r,m = leaf['exponent'],leaf['modulus']
    args = tuple(inputs)[:r]
    args += (0,)*(r-len(args))
    if any(type(v) not in (int,str) or (type(v) is int and v not in (0,1)) for v in args):
        raise ValueError('binary wires (string labels) or fixed 0/1 bits required')
    if type(namespace) is not str or not namespace:
        raise ValueError('nonempty product namespace required')
    # Literal representation: offset + sign*wire. Fixed literals have no wire.
    literals = [(None,v,0) if type(v) is int else (v,0,1) for v in args]
    wires = {v for v in args if type(v) is str}
    products = []

    def flip(lit, invert):
        name,base,sign = lit
        return (name,1-base,-sign) if invert else lit

    for i,j,z,f in leaf['cells']:
        a,b = flip(literals[i],f&1),flip(literals[j],f>>1)
        if a[0] is None or b[0] is None:
            if a[0] is not None:a,b = b,a
            value = b if a[1] else (None,0,0)
        elif a[0]==b[0]:
            value = a if a==b else (None,0,0)
        else:
            name = f'{namespace}_{z}'
            if name in wires:raise ValueError('product name collides with a reused binary wire')
            products.append((name,a,b))
            value = name,0,1
        literals.append(value)

    poly = defaultdict(int)
    poly[()] = leaf['energy_offset']

    def assign(u,v,c):
        a,oa,sa = u
        b,ob,sb = v
        poly[()] += c*oa*ob
        if a is not None:poly[a,] += c*sa*ob
        if b is not None:poly[b,] += c*sb*oa
        if a is not None and b is not None:
            poly[(a,) if a==b else tuple(sorted((a,b)))] += c*sa*sb

    for i,c in enumerate(leaf['linear']):
        if c:assign(literals[i],(None,1,0),c)
    for i,j,c in leaf['quadratic']:
        assign(literals[i],literals[j],c)
    readout = defaultdict(int)
    offset = leaf['output_offset']
    for (name,base,sign),w in zip(literals,leaf['output_weights']):
        offset += w*base
        if name is not None:readout[name] += w*sign
    return dict(modulus=m,energy_offset=poly[()],binding_variables=0,
        linear={k[0]:v for k,v in poly.items() if len(k)==1 and v},
        quadratic={k:v for k,v in poly.items() if len(k)==2 and v},
        inputs=args,product_witness=products,
        output_offset=offset%m,output_weights={k:v%m for k,v in readout.items() if v%m},
        output_binary_adapter_compiled=False)


def _naf(weight, width):
    """Signed dyadic expansion modulo 2**width."""
    for i in range(width):
        digit = 0 if weight%2==0 else 2-weight%4
        if digit:yield i,digit
        weight = (weight-digit)//2


def bind_shared_square_binary_output(bound, outputs, *, namespace='shared_square'):
    """Add an exact, fully counted check against existing binary output wires.

    Uses the signed affine output weights and local carry equations. A
    final carry absorbs multiples of the modulus rather than forbidding
    overflow. Coefficient restrictions on the core are NOT a promise
    about the assembled polynomial.
    """
    m = bound['modulus']
    r = m.bit_length()-1
    outputs = tuple(outputs)
    used = {i for i in bound['inputs'] if isinstance(i,str)}
    used.update(w[0] for w in bound['product_witness'])
    if (len(outputs)!=r or any(type(v) is not str for v in outputs)
            or len(set(outputs))!=r or set(outputs)&used):
        raise ValueError('distinct binary output wires are required')
    used.update(outputs)
    bound_degree = defaultdict(int)
    cols = [[] for _ in range(r)]
    offset = bound['output_offset']
    for port,w in bound['output_weights'].items():
        for i,d in _naf(w,r):
            cols[i].append((port,d))
            if d<0:offset -= 1<<i
    offset %= m
    Q = defaultdict(int,{(v,):q for v,q in bound['linear'].items()})
    Q.update(bound['quadratic'])
    Q[()] = bound['energy_offset']
    carry = {}
    carry_max = 0
    witness = []
    for j,col in enumerate(cols):
        fixed = (offset>>j)&1
        ub = (fixed+len(col)+carry_max)//2
        weight = [1<<i for i in range(ub.bit_length()-1)]
        if ub:weight.append(ub-sum(weight))
        nxt = {f'{namespace}_carry_{j}_{i}':w for i,w in enumerate(weight)}
        if any(port in used for port in nxt):raise ValueError('carry namespace collision')
        used.update(nxt)
        term = defaultdict(int,carry)
        for v,d in col:
            term[v]+=d
            fixed+=d<0
        term[outputs[j]] -= 1
        for v,w in nxt.items():
            term[v]-=2*w
        Q[()] += fixed**2
        items = [(k,v) for k,v in sorted(term.items()) if v]
        for v,w in items:
            Q[v,] += w*w+2*fixed*w
        for (v,w),(u,t) in combinations(items,2):
            Q[v,u] += 2*w*t
        witness.append(dict(column=col,fixed_digit=(offset>>j)&1,next_carry=nxt))
        carry,carry_max = nxt,ub
    for key in Q:
        for v in key:
            if len(key)==2 and Q[key]:bound_degree[v]+=1
    return dict(bound,outputs=outputs,carry_witness=witness,output_binary_adapter_compiled=True,
        linear={k[0]:v for k,v in Q.items() if len(k)==1 and v},
        quadratic={k:v for k,v in Q.items() if len(k)==2 and v},energy_offset=Q[()],
        variables=len(used),output_word_variables=r,output_binding_carry_variables=sum(
            len(row['next_carry']) for row in witness),max_degree=max(bound_degree.values(),default=0))


def binary_square_witness(compiled, inputs):
    """Evaluate existing input wires, exposed products, carries and output."""
    result = dict(inputs)
    for name,a,b in compiled['product_witness']:
        def value(literal):
            var,base,sign = literal
            return base+sign*(result[var] if var is not None else 0)
        result[name] = value(a)*value(b)
    carry = 0
    for v,row in zip(compiled['outputs'],compiled['carry_witness']):
        total = carry+row['fixed_digit']+sum(result[w] if sign==1 else 1-result[w]
                                            for w,sign in row['column'])
        result[v] = total&1
        carry = remainder = total//2
        for name,weight in reversed(tuple(row['next_carry'].items())):
            bit = int(remainder>=weight)
            result[name] = bit
            remainder -= bit*weight
        if remainder:raise AssertionError('complete carry basis failed')
    return result
