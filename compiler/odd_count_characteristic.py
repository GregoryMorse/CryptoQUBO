"""Eliminate all paired wings before searching an odd unpaired count mask.

K=span(old,Q(U),cross(U,V)) contains every paired contribution. Therefore
Q(c)+target must lie in K. Q descends to V/U because Q(U) and cross(U,V)
vanish there. An even U preserves mask norm; odd c has odd quotient norm.
This is a NECESSARY condition, not bounded-pair or integer0..3 feasibility.
"""
import copy
import sys
import time
from itertools import combinations
from threading import Timer
from compiler.paired_count_span import difference_envelope
from compiler.two_count_clique_linearization import pair_rows,cross_columns,clique
from compiler.weighted_range_cnf import WeightedRangeCNF
from scripts.derive_dyadic_quadratic_gate_lift import BinarySpan


def prepare(quadratic,width,old,wanted,directions):
    envelope = difference_envelope(quadratic,width,old,wanted,directions)
    basis = envelope['difference_space_basis']
    rows = pair_rows(quadratic,width)
    columns = [*old,*[clique(rows,u) for u in basis],
               *[v for u in basis for v in cross_columns(rows,u)]]
    K = BinarySpan(tuple(columns))
    units = []
    frame = BinarySpan(tuple(basis))
    for i in range(width):
        if frame.reduce(1 << i)[0]:
            units.append(1 << i)
            frame = BinarySpan(tuple([*basis,*units]))
    if len(frame.basis) != width or len(units)+len(basis) != width:
        raise ValueError('independent physical-unit complement of U was not recovered')
    axes = [u.bit_length()-1 for u in units]
    q = [K.reduce(rows[i][j])[0] for i,j in combinations(axes,2)]
    target = K.reduce(wanted)[0]
    full = BinarySpan(tuple(q))
    residual,_ = full.reduce(target)
    pivots = sorted(full.basis)
    compact = lambda v:sum((v >> p & 1) << i for i,p in enumerate(pivots))
    observables = [0]*len(units)
    for i in range(width):
        rem,word = frame.reduce(1 << i)
        if rem:
            raise ValueError('quotient coordinates lost a physical coefficient unit')
        for j in range(len(units)):
            if word >> (len(basis)+j) & 1:
                observables[j] |= 1 << i
    return dict(width=width,quadratic=list(quadratic),old=list(old),wanted=wanted,
        U=basis,K=K,frame=frame,representative_axes=axes,quotient_variables=len(units),
        quotient_observables=observables,q=list(map(compact,q)),target=compact(target),
        quotient_equations=len(pivots),linear_span_excluded=bool(residual),
        paired_envelope_rank=len(K.basis),source_envelope=envelope)


def representative(problem,code):
    d = problem['quotient_variables']
    if type(code) is not int or not 0 <= code < 1 << d:
        raise ValueError('bounded literal characteristic quotient code required')
    return sum(((code >> j)&1) << i for j,i in enumerate(problem['representative_axes']))


def quotient_code(problem,mask):
    if type(mask) is not int or not 0 <= mask < 1 << problem['width']:
        raise ValueError('bounded physical coefficient parity mask required')
    return sum(((mask&row).bit_count()%2) << j for j,row in enumerate(problem['quotient_observables']))


def verify_class(problem,code):
    mask = representative(problem,code)
    if not code.bit_count()%2:
        raise ValueError('odd singleton characteristic norm required')
    rows = pair_rows(problem['quadratic'],problem['width'])
    if problem['K'].reduce(clique(rows,mask)^problem['wanted'])[0]:
        raise ValueError('quotient characteristic failed original full quadratic columns')
    if quotient_code(problem,mask) != code:
        raise ValueError('physical-unit complement and quotient observables disagree')
    return mask


def build(problem):
    d = problem['quotient_variables']
    c = WeightedRangeCNF(d,maximum_variables=60000)
    products = [c.conjunction(i+1,j+1) for i,j in combinations(range(d),2)]
    equations = [([v for v,col in zip(products,problem['q']) if col >> b & 1],
                   bool(problem['target'] >> b & 1)) for b in range(problem['quotient_equations'])]
    equations.append((list(range(1,d+1)),True))
    if problem['linear_span_excluded']:
        c.add([])
    return c,equations


def _cnf_equations(c,equations):
    for literals,rhs in equations:
        value = -c.truth
        for literal in literals:
            value = c.xor(value,literal)
        c.add([value if rhs else -value])


def certify_initial_exclusion(problem,*,seconds=2,excluded_codes=()):
    from pysat.solvers import Solver
    from scripts.certify_affine_root_enumeration import explicit_empty_step,replay_rup
    from compiler.symbolic_count_range_oracle import compact_rup_lines
    if sys.platform == 'win32':
        return dict(status='independent_RUP_backend_not_used_on_Windows')
    excluded_codes = tuple(excluded_codes)
    if len(excluded_codes)>128 or len(set(excluded_codes)) != len(excluded_codes):
        raise ValueError('bounded distinct exactly verified quotient classes required')
    c,equations = build(problem)
    _cnf_equations(c,equations)
    for code in excluded_codes:
        verify_class(problem,code)
        c.add([-i-1 if code >> i & 1 else i+1 for i in range(problem['quotient_variables'])])
    with Solver(name='g4',bootstrap_with=c.clauses,with_proof=True) as engine:
        timer = Timer(seconds,engine.interrupt);timer.start()
        try:
            answer = engine.solve_limited(expect_interrupt=True)
        finally:
            timer.cancel()
        if answer is not False:
            return dict(status='quotient_independent_proof_budget_NOT_exclusion')
        lines = explicit_empty_step(engine.get_proof())
    lines,stats = compact_rup_lines(c.clauses,lines)
    if len(lines)>12000:
        return dict(status='quotient_RUP_size_guard_NOT_exclusion',proof_additions=len(lines))
    try:
        proof = replay_rup(c.clauses,lines,c.top)
    except ValueError as error:
        return dict(status='quotient_independent_RUP_replay_failed_NOT_exclusion',error=str(error))
    return dict(status='independently_RUP_certified_characteristic_census_complete' if excluded_codes else
        'independently_RUP_certified_odd_characteristic_exclusion',proof=proof,excluded_verified_codes=list(excluded_codes),
        proof_lines=lines,CNF_variables=c.top,CNF_clauses=len(c.clauses),compression=stats)


def enumerate_classes(problem,*,seconds=20,maximum=64,package=None,backend='native_xor'):
    from pysat.solvers import Solver
    if not .1 <= seconds <= 60 or not 1 <= maximum <= 128 or backend not in ('native_xor','cnf'):
        raise ValueError('bounded quotient characteristic census required')
    started = time.monotonic()
    c,equations = build(problem)
    if backend == 'native_xor':
        from compiler.quadratic_native_xor import NativeXorSolver
        engine = NativeXorSolver(c,package,equations=equations)
    else:
        _cnf_equations(c,equations)
        engine = Solver(name='m22',bootstrap_with=c.clauses)
    result = dict(status='odd_quotient_budget_NOT_exclusion',classes=[],complete=False,
        physical_mask_variables=problem['width'],quotient_variables=problem['quotient_variables'],
        eliminated_difference_dimensions=len(problem['U']),paired_envelope_rank=problem['paired_envelope_rank'],
        quotient_equations=problem['quotient_equations'],CNF_variables=c.top,CNF_clauses=len(c.clauses),
        scope='Necessaryodd-singletoncharacteristiccosetsmodTHISU,withunboundedpairedwings/oldselectors. NOTboundedcountorinteger0..3feasibility.')
    with engine as solver:
        while len(result['classes']) < maximum:
            left = seconds-(time.monotonic()-started)
            if left < .01:
                break
            if backend == 'native_xor':
                answer = solver.solve_for(left)
            else:
                timer = Timer(left,solver.interrupt);timer.start()
                try:
                    answer = solver.solve_limited(expect_interrupt=True)
                finally:
                    timer.cancel();solver.clear_interrupt()
            if answer is None:
                break
            if answer is False:
                result.update(complete=True,status='native_odd_characteristic_census_exhausted_NEEDS_independent_proof')
                if not result['classes']:
                    result['initial_exclusion_certificate'] = certify_initial_exclusion(problem)
                break
            values = {abs(v):int(v>0) for v in solver.get_model()}
            code = sum(values.get(i+1,0) << i for i in range(problem['quotient_variables']))
            mask = verify_class(problem,code)
            result['classes'].append(dict(code=code,representative_mask=mask,
                entire_2powerU_parity_coset_STILL_needs_integer_range=True))
            solver.add_clause([-i-1 if code >> i & 1 else i+1 for i in range(problem['quotient_variables'])])
    result['seconds'] = time.monotonic()-started
    return result
