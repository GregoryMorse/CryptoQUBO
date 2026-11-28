"""Finite carry lifts using zero-cost integer-affine Boolean ports.

A retained adjacent-integer root P(T)=T(T-1)/2 supplies T in {0,1}
on every parent zero. Its parity output is therefore an available wire,
not a new bit. A new count root may consume it: P(sum(inputs)-2z)
remains nonnegative even when a virtual input is non-Boolean OFF the
parent zero domain. Rosenberg substitution would not have that guarantee.

Every positive is reconstructed and checked over the COMPLETE parent
zero chart. This finite recognition is not a uniform inverse recurrence.
"""
import copy
import itertools
import time
import numpy as np

from compiler.affine_count_circuit import expression, add, literal, value
from compiler.butterfly_rewriter import program_for
from compiler.certified_cell_program import FORMAT, coefficients, verify_leaf_program
from compiler.boolean_readout_module import packed
from compiler.zero_chart_dyadic_lift import chart, energy
from scripts.derive_dyadic_quadratic_gate_lift import BinarySpan
from sat_qubo.shared_inverse_leaf import inverse_leaf_fingerprint, metrics, residues


def wires(parent, zeros):
    program = program_for(parent)
    n = parent['variables']; raw = np.asarray(zeros, dtype=np.uint64)
    proposals = [(f'x{i}', expression(0, [(i, 1)])) for i in range(n)]
    proposals += [(a['id'] + ':parity', a['form']) for a in program['atoms']
                  if a['kind'] == 'integer_root']
    result = []; seen = set(); mask = (1 << len(zeros)) - 1
    for name, form in proposals:
        if expression(form['constant'], form['terms']) != form:
            raise ValueError('canonical exact affine port required')
        column = np.full(len(raw), form['constant'], dtype=np.int64)
        for axis, weight in form['terms']:
            column += ((raw >> axis) & 1).astype(np.int64) * weight
        if np.any((column != 0) & (column != 1)):
            raise ValueError('retained root residual is not Boolean on complete parent zero graph')
        truth = packed(column)
        key = min(truth, mask ^ truth)
        if key in seen or key == 0:
            continue
        seen.add(key); result.append(dict(name=name, form=copy.deepcopy(form), truth=truth,
                                         virtual=name.endswith(':parity')))
    return result


def construct(parent, cells, phase):
    old = parent['variables']; m = parent['modulus']; n = old + len(cells) + 1
    if (len(cells) > 8 or len(phase) != old + 1
            or any(type(x) is not int or x not in (0, 1) for x in phase)):
        raise ValueError('bounded exact affine-port cell lift required')
    program = copy.deepcopy(program_for(parent)); program['variables'] = n
    for j, cell in enumerate(cells):
        incoming = cell['inputs']; count = len(incoming)
        if count not in (2, 3) or type(cell['phase']) is not int or not 0 <= cell['phase'] < 1 << count:
            raise ValueError('two/three-input count root required')
        for part in incoming:
            if (expression(part['constant'], part['terms']) != part
                    or any(i >= old for i, _ in part['terms'])):
                raise ValueError('canonical affine ports may only use parent coordinates')
        total = add(*(literal(p, cell['phase'] >> k & 1) for k, p in enumerate(incoming)),
                    expression(0, [(old + j, -2)]))
        program['atoms'].append(dict(id='affine_lift:' + inverse_leaf_fingerprint(parent)[:24] + ':' + str(j),
                                     kind='integer_root', form=total))
    result = dict(modulus=2*m, target=1, variables=n, auxiliary_bits=0,
        coefficients=coefficients(program), certified_cell_program=program,
        left_offset=(parent['left_offset'] + m*phase[0]) % (2*m),
        left_weights=[*(w + m*d for w,d in zip(parent['left_weights'],phase[1:])),
                      *([m]*len(cells)), m],
        right_offset=parent['right_offset'],
        right_weights=[*parent['right_weights'], *([0]*len(cells)), m],
        interface='two_overlapping_linear_residue_decoders', legacy_disjoint_radix_entry=False,
        construction='certified_integer_affine_port_dyadic_lift',
        parent_fingerprint=inverse_leaf_fingerprint(parent),
        affine_port_cells=copy.deepcopy(cells), affine_high_lift_phase=list(phase),
        uniform_linear_recurrence_proved=False, global_minimality_proved=False)
    result['auxiliary_bits'] = sum(not a and not b for a,b in zip(result['left_weights'],result['right_weights']))
    return result


def verify(parent, child):
    """Exact global nonnegativity + complete zero-set/arithmetic composition."""
    if child['parent_fingerprint'] != inverse_leaf_fingerprint(parent):
        raise ValueError('affine-port lift parent changed')
    expected = construct(parent, child['affine_port_cells'], child['affine_high_lift_phase'])
    if (inverse_leaf_fingerprint(expected) != inverse_leaf_fingerprint(child)
            or expected['certified_cell_program'] != child['certified_cell_program']):
        raise ValueError('whole affine-port child polynomial/readouts/program changed')
    verify_leaf_program(child)
    # Independent identity implementation: evaluate the INTEGER roots
    # directly at a full Boolean-quadratic basis, not via their expansion.
    n=child['variables'];old=parent['variables'];oldmask=(1<<old)-1
    points=[0,*[1<<i for i in range(n)],
            *[(1<<i)|(1<<j) for i in range(n) for j in range(i+1,n)]]
    for word in points:
        original=word&oldmask;expected_energy=energy(parent['coefficients'],old,original)
        for j,cell in enumerate(child['affine_port_cells']):
            total=sum(value(literal(p,cell['phase']>>k&1),original) for k,p in enumerate(cell['inputs']))
            residual=total-2*(word>>(old+j)&1)
            expected_energy+=residual*(residual-1)//2
        if energy(child['coefficients'],n,word)!=expected_energy:
            raise ValueError('independent quadratic-basis integer-root identity failed')
    zeros, _, _ = chart(parent); old = parent['variables']; words = []; covered = set()
    gap_witness=None
    for word in zeros:
        extension = word
        for j, cell in enumerate(child['affine_port_cells']):
            bits = [value(literal(p, cell['phase'] >> k & 1), word)
                    for k, p in enumerate(cell['inputs'])]
            if any(v not in (0, 1) for v in bits):
                raise ValueError('virtual input non-Boolean on parent zero graph')
            extension |= (sum(bits)//2) << (old+j)
        for orbit in (0, 1):
            full = extension | orbit << (child['variables']-1)
            x,y = residues(child, [(full >> i)&1 for i in range(child['variables'])])
            if energy(child['coefficients'],child['variables'],full) or x*y % child['modulus'] != 1:
                raise ValueError('affine-port child zero violates energy or arithmetic')
            words.append(full); covered.add((x,y))
        if gap_witness is None:
            for j,cell in enumerate(child['affine_port_cells']):
                total=sum(value(literal(p,cell['phase']>>k&1),word) for k,p in enumerate(cell['inputs']))
                if total not in (1,2):
                    continue
                wrong=extension^(1<<(old+j))
                x,y=residues(child,[(wrong>>i)&1 for i in range(n)])
                if energy(child['coefficients'],n,wrong)==1 and x*y%child['modulus']!=1:
                    gap_witness=dict(zero_word=extension,flipped_axis=old+j,invalid_word=wrong,energy=1)
                    break
    if covered != {(x,pow(x,-1,child['modulus'])) for x in range(1,child['modulus'],2)}:
        raise ValueError('affine-port child misses an inverse pair')
    return dict(status='exact_affine_port_cell_lift_verified',
        all_zero_words=sorted(words), unit_pairs=len(covered),
        parent_typed_arithmetic_proof_replayed=True,
        globally_nonnegative_integer_root_sum_reconstructed=True,
        complete_zero_chart_by_unique_new_count_digits=True,
        independent_quadratic_basis_identity_points=len(points),
        invalid_semantic_gap_lower_bound=1,
        invalid_semantic_gap=1 if gap_witness else None,exact_gap_witness=gap_witness,
        independent_full_child_native_cube_enumerated=False,
        uniform_linear_recurrence_proved=False)


def make_bank(available,span,mask,deadline):
    """Shared exact direct-cell alphabet; no pair-table allocation."""
    bank={}
    for size in (2,3):
        for ports in itertools.combinations(available,size):
            for phase in range(0,1 << size,2):
                values=[p['truth']^(mask if phase>>j&1 else 0) for j,p in enumerate(ports)]
                truth=values[0]&values[1] if size==2 else ((values[0]&values[1])
                    |(values[0]&values[2])|(values[1]&values[2]))
                signature=span.reduce(truth)[0]
                if signature:
                    bank.setdefault(signature,(dict(inputs=[p['form'] for p in ports],phase=phase),truth))
            if time.monotonic()>=deadline or len(bank)>40000:
                raise TimeoutError('finite affine-port alphabet budget; NOT infeasibility')
    return bank


def recognize(parent, *, seconds=45, maximum_pairs=36000000):
    if not 0 < seconds <= 90 or not 1 <= maximum_pairs <= 36000000:
        raise ValueError('bounded affine-port lift time/pair budget required')
    start = time.monotonic(); deadline = start + seconds
    zeros, columns, carry = chart(parent); available = wires(parent, zeros)
    mask = (1 << len(zeros)) - 1
    span = BinarySpan((mask,*columns)); target = span.reduce(carry)[0]
    bank = {}; picked = [] if not target else None
    report = dict(status='affine_port_search_in_progress', parent_modulus=parent['modulus'],
        parent_variables=parent['variables'], wires=len(available),
        virtual_wires=sum(p['virtual'] for p in available), direct_cell_cosets=0,
        pair_trials=0, solver_invoked=False, public_catalog_mutated=False,
        uniform_linear_recurrence_proved=False, candidate=None)
    if target:
        try:
            bank=make_bank(available,span,mask,deadline)
        except TimeoutError:
            report.update(status='affine_port_bank_budget_NOT_infeasibility',seconds=time.monotonic()-start)
            return report
        report['direct_cell_cosets'] = len(bank)
        if target in bank:
            picked = [bank[target]]
        else:
            for key,entry in bank.items():
                other = target^key
                if other in bank:
                    picked = [entry,bank[other]]; break
        if picked is None:
            items = list(bank.items()); indices = {k:i for i,(k,_) in enumerate(items)}
            for i,(key,entry) in enumerate(items):
                if picked is not None or time.monotonic()>=deadline or report['pair_trials']>=maximum_pairs:
                    break
                for j in range(i+1,len(items)):
                    if report['pair_trials']>=maximum_pairs:
                        break
                    if j%256==0 and (time.monotonic()>=deadline or report['pair_trials']>=maximum_pairs):
                        break
                    other, second = items[j]; third = target^key^other
                    report['pair_trials'] += 1
                    if indices.get(third,-1)>j:
                        picked = [entry,second,bank[third]]; break
            if picked is None:
                report['status'] = ('affine_port_three_cell_exhausted' if report['pair_trials']==len(items)*(len(items)-1)//2
                    else 'affine_port_three_cell_budget_NOT_infeasibility')
    if picked is not None:
        remainder = carry
        for _,truth in picked:
            remainder ^= truth
        residual, phase = span.reduce(remainder)
        if residual:
            raise AssertionError('affine-port quotient join changed arithmetic syndrome')
        child = construct(parent,[p for p,_ in picked],[(phase>>i)&1 for i in range(parent['variables']+1)])
        child['verification'] = verify(parent,child); child['metrics'] = metrics(child)
        report.update(status='exact_affine_port_cell_lift_verified',candidate=child)
    report['seconds'] = time.monotonic()-start
    return report
