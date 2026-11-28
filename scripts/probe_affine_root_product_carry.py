"""Synthesize the next carry from products of known Boolean affine roots.

AND inputs are integer-affine functions of EXISTING states, proved Boolean
on every parent zero. Their inputs cost no new ports: only outputs are new.
The gate penalty is quadratic after substitution, but may be negative off
the parent care domain. A match is therefore an exact carry identity, NOT a
compiled leaf until a separate parent-domain repair and interface proof.
"""
from pathlib import Path
from itertools import combinations_with_replacement
import argparse, hashlib, json, sys, time

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))
from scripts.decompose_verified_root_cells import inverse_expressions, transfer_root
from scripts.derive_dyadic_quadratic_gate_lift import BinarySpan, _column
from scripts.probe_promoted_orbit_parent_band import audited_active_core
from scripts.probe_promoted_orbit_carry_cells import promoted_geometry
from scripts.compile_conditional_promoted_carry import promoted_port_accounting
from scripts.bounded_xor_four_sum import four_xor
from scripts.polish_streaming_fixed_leaf import atomic_json
from sat_qubo.modular_cache import _zero_auxiliary_vector


def affine_and_penalty(first, second, output, width):
    """Rosenberg AND graph with affine integer inputs; no new input states."""
    c, a = first
    d, b = second
    if (len(a) != len(b) or len(a) >= width or not len(a) <= output < width
            or any(type(v) is not int for v in (c,d,*a,*b))):
        raise ValueError('aligned exact affine input forms and fresh output required')
    linear = [0] * width
    pairs = {}
    for i in range(len(a)):
        linear[i] = c*b[i] + d*a[i] + a[i]*b[i]
        value = -2*(a[i]+b[i])
        if value:
            pairs[i,output] = value
        for j in range(i+1,len(a)):
            value = a[i]*b[j]+a[j]*b[i]
            if value:
                pairs[i,j] = value
    linear[output] = 3-2*(c+d)
    return tuple(_zero_auxiliary_vector(c*d, linear, pairs))


def literal(form, flip):
    c, row = form
    return (1-c, tuple(-v for v in row)) if flip else (c, tuple(row))


def transport_root_pool(library_roots,width,derivation):
    expressions=inverse_expressions(width,derivation)
    # Root-penalty libraries omit coordinate literals because their own
    # domain polynomial is zero. They cease to be literals after recharting:
    # retain their transported Boolean functions explicitly, including pivots.
    old=list(library_roots)+[(0,tuple(int(i==j) for i in range(width))) for j in range(width)]
    forms={transfer_root(form,expressions) for form in old}
    forms.update((0,tuple(int(i==j) for i in range(width))) for j in range(width))
    return forms


def small_sum(bank, target, *, maximum=4, shortlist=1400, deadline=None):
    items = sorted(bank.items(), key=lambda item:(item[1]['cost'],item[0]))
    lookup = {v:i for i,(v,_) in enumerate(items)}
    if not target:
        return [],dict(status='affine_no_output',all_one_two_checked=True)
    if target in lookup:
        return [items[lookup[target]][1]],dict(status='one_root_product',all_one_two_checked=False)
    if maximum >= 2:
        for i,(v,_) in enumerate(items):
            j = lookup.get(target^v)
            if j is not None and j != i:
                return [items[k][1] for k in (i,j)],dict(status='two_root_products',all_one_two_checked=True)
    checked = 0
    top = items[:shortlist]
    if maximum >= 3:
        for i,(a,_) in enumerate(top):
            for j in range(i+1,len(top)):
                checked += 1
                if checked % 8192 == 0 and deadline is not None and time.monotonic() >= deadline:
                    return None,dict(status='deadline_three_product_shortlist',pairs=checked,all_one_two_checked=True)
                k = lookup.get(target^a^top[j][0])
                if k is not None and k not in (i,j):
                    return [items[t][1] for t in (i,j,k)],dict(status='three_root_products',pairs=checked,all_one_two_checked=True)
    if maximum >= 4:
        answer, diagnostic = four_xor(tuple(v for v,_ in top),target,maximum_pairs=200000,deadline=deadline)
        if answer is not None:
            return [top[i][1] for i in answer],dict(status='four_root_products',four_sum=diagnostic,all_one_two_checked=True)
        return None,dict(status='finite_shortlist_no_identity',four_sum=diagnostic,all_one_two_checked=True)
    return None,dict(status='complete_one_two_no_match' if maximum<=2 else 'finite_three_shortlist_no_match',
                     pairs=checked,all_one_two_checked=maximum>=2)


def prepare_inputs(reference, geometry, library, case_index):
    source_report = json.loads(reference.read_text())
    source = source_report['shared_leaf']
    base = audited_active_core(source)
    g = promoted_geometry(base)
    library_data = json.loads(library.read_text())
    geometry_data = json.loads(geometry.read_text())
    record = geometry_data['cases'][case_index]
    case = record['case']
    if (library_data['case'] != geometry_data['source_case']
            or any(case[k] != base[k] for k in ('modulus','width','left_offset','right_offset'))
            or any(tuple(case[k]) != tuple(base[k]) for k in ('left_weights','right_weights','selected'))):
        raise ValueError('source, root library and exact target geometry differ')
    n = base['width']
    forms=transport_root_pool([cell['root'] for cell in library_data['cells']],n,record['derivations'][0])
    roots = sorted((c,(*row,0)) for c,row in forms)
    roots.append((0,(*([0]*n),1)))
    columns = []
    for c,row in roots:
        values = [c+sum(v*(w>>i&1) for i,v in enumerate(row)) for w in g['words']]
        if any(v not in (0,1) for v in values):
            raise ValueError('transferred root is not Boolean on every promoted parent zero')
        columns.append(_column(values))
    return source,base,g,roots,columns


def run(reference, geometry, library, output, *, case_index=0, seconds=80,
        maximum=4, shortlist=1400, phase_mode='no-activation'):
    if not 10 <= seconds <= 150 or not 1 <= maximum <= 4 or not 100 <= shortlist <= 1800:
        raise ValueError('finite root-product search limits required')
    started = time.monotonic()
    deadline = started + seconds
    source,base,g,roots,columns=prepare_inputs(reference,geometry,library,case_index)
    n=base['width']
    mask = (1 << len(g['words'])) - 1
    eligible = tuple(i for i in range(n+1) if i==n or base['left_weights'][i] or phase_mode=='free')
    labels = (0,*(i+1 for i in eligible))
    span = BinarySpan((mask,*(g['columns'][i] for i in eligible)))
    target = span.reduce(g['carry'])[0]
    bank = {}
    attempts = 0
    for i,j in combinations_with_replacement(range(len(roots)),2):
        for flips in range(4):
            attempts += 1
            if attempts % 8192 == 0 and time.monotonic() >= deadline:
                raise TimeoutError('root-product bank deadline,not an infeasibility result')
            value = (columns[i]^(mask if flips&1 else 0)) & (columns[j]^(mask if flips&2 else 0))
            rem = span.reduce(value)[0]
            if not rem:
                continue
            first,second = literal(roots[i],flips&1),literal(roots[j],(flips>>1)&1)
            cost = sum(abs(v) for form in (first,second) for v in (form[0],*form[1]))
            item = dict(forms=(first,second),column=value,cost=cost,root_indices=(i,j),flips=flips)
            if rem not in bank or cost < bank[rem]['cost']:
                bank[rem] = item
    cells, decision = small_sum(bank,target,maximum=maximum,shortlist=shortlist,deadline=deadline)
    report = dict(format='cryptoqubo.affine-root-product-carry.v1',status='finite_no_identity',
        reference_sha256=hashlib.sha256(reference.read_bytes()).hexdigest(),
        geometry_sha256=hashlib.sha256(geometry.read_bytes()).hexdigest(),
        library_sha256=hashlib.sha256(library.read_bytes()).hexdigest(),case_index=case_index,
        parent_modulus=base['modulus'],next_modulus=g['modulus'],parent_source=source,
        source_active_cube_audit=base['independent_active_cube_audit'],root_functions=len(roots),
        raw_product_proposals=attempts,distinct_nonaffine_product_cosets=len(bank),
        phase_mode=phase_mode,maximum_outputs=maximum,shortlist=shortlist,decision=decision,
        all_root_inputs_Boolean_on_every_parent_zero=True,root_input_auxiliary_states_added=0,
        public_catalog_mutated=False,uniform_linear_compiler_proved=False,
        identity_is_NOT_yet_a_nonnegative_compiled_leaf=True)
    if cells is not None:
        parity = 0
        for cell in cells:
            parity ^= cell['column']
        remainder, reduced_phase = span.reduce(g['carry']^parity)
        if remainder:
            raise ValueError('root-product carry identity failed full parent-care replay')
        phase = [0]*(n+2)
        for j,label in enumerate(labels):
            phase[label] = reduced_phase>>j&1
        k = len(cells)
        if not k:
            report.update(status='affine_carry_identity',phase=phase)
        else:
            width=n+1+k
            terms=[affine_and_penalty(*cell['forms'],n+1+j,width) for j,cell in enumerate(cells)]
            q=tuple(sum(v) for v in zip(*terms))
            accounting=promoted_port_accounting(base,phase,k)
            report.update(status='exact_affine_root_product_carry_identity',phase=phase,
                cells=[{key:value for key,value in c.items() if key!='column'} for c in cells],
                cell_record=dict(source=source,input_axes=tuple(range(n+1)),outputs=k,
                    integer_cell=dict(coefficients=q),affine_phase=phase,
                    parity_by_live_pattern=tuple((w,parity>>j&1) for j,w in enumerate(g['words']))),
                port_accounting=accounting,local_cell_maxQ=max(map(abs,q)),
                new_states=k,complete_promoted_parent_rows_verified=len(g['words']))
    report['seconds']=time.monotonic()-started
    atomic_json(output,report)
    print(dict(status=report['status'],roots=len(roots),bank=len(bank),decision=decision,
               port_accounting=report.get('port_accounting'),seconds=report['seconds']),flush=True)
    return report


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    for name in ('reference','geometry','library','output'):
        parser.add_argument('--'+name,type=Path,required=True)
    parser.add_argument('--case-index',type=int,default=0)
    parser.add_argument('--seconds',type=float,default=80)
    parser.add_argument('--maximum',type=int,default=4)
    parser.add_argument('--shortlist',type=int,default=1400)
    parser.add_argument('--phase-mode',choices=('no-activation','free'),default='no-activation')
    a=parser.parse_args()
    run(a.reference,a.geometry,a.library,a.output,case_index=a.case_index,seconds=a.seconds,
        maximum=a.maximum,shortlist=a.shortlist,phase_mode=a.phase_mode)
