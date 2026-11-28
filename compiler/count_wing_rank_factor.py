"""Small binary rank factorization of the class-wing carry obstruction.

After quotienting all characteristic-class states, paired wings contribute
cross(d,u), u in even U and d in E/U. This is a linear image of an 11x30
matrix on the current source. Low matrix rank predicts pair directions;
it does NOT establish integer count range or a QUBO variable bound.
"""
import sys
import time
from threading import Timer
from compiler.two_count_clique_linearization import cross_columns
from compiler.weighted_range_cnf import WeightedRangeCNF
from scripts.derive_dyadic_quadratic_gate_lift import BinarySpan


def prepare(prepared):
    n=prepared['width'];U=prepared['basis'];H=prepared['H']
    even=[];frame=BinarySpan(U)
    for i in range(1,n):
        v=1^(1 << i)
        if frame.reduce(v)[0]:
            even.append(v);frame=BinarySpan((*U,*even))
    if len(even)+len(U)!=n-1:
        raise ValueError('independent even-mask complement of U required')
    columns=[]
    for u in U:
        cross=cross_columns(prepared['rows'],u)
        for d in even:
            value=0
            for i,v in enumerate(cross):
                if d >> i & 1:value^=v
            columns.append(H.reduce(value)[0])
    target=H.reduce(prepared['wanted'])[0]
    space=BinarySpan(tuple(columns));pivots=sorted(space.basis)
    compact=lambda v:sum((v >> p & 1) << i for i,p in enumerate(pivots))
    return dict(source=prepared,rows=len(U),cols=len(even),even_basis=even,
        columns=list(map(compact,columns)),target=compact(target),image_rank=len(pivots),
        target_outside_full_mixed_image=bool(space.reduce(target)[0]))


def matrix_factors(word,a,b):
    """Solver-free minimum-rank outer-product decomposition of ONE matrix."""
    if (type(word) is not int or not 1 <= a <= 13 or not 1 <= b <= 47
            or a*b>512 or not 0 <= word < 1 << (a*b)):
        raise ValueError('bounded literal binary matrix required')
    rows=[word >> (i*b)&((1 << b)-1) for i in range(a)]
    span=BinarySpan(tuple(rows));basis=[v[0] for _,v in sorted(span.basis.items())]
    frame=BinarySpan(tuple(basis));codes=[frame.reduce(v)[1] for v in rows]
    factors=[(sum(((v >> j)&1) << i for i,v in enumerate(codes)),r) for j,r in enumerate(basis)]
    replay=0
    for l,r in factors:
        for i in range(a):
            if l >> i & 1:replay^=r << (i*b)
    if replay!=word:raise ValueError('binary outer-product decomposition failed literal replay')
    return factors


def greedy_point(problem,*,seed_words=()):
    """Bounded descent: upper bound for a relaxed rank problem, NOT optimum."""
    from compiler.two_count_clique_linearization import linear_family
    family=linear_family(problem['columns'],problem['target'])
    if family is None:return dict(status='target_outside_mixed_linear_image',matrix_word=None)
    point,kernel=family;a,b=problem['rows'],problem['cols']
    if len(seed_words)>8:raise ValueError('bounded exact transported point seeds required')
    for seed in seed_words:
        if type(seed) is not int or not 0 <= seed < 1 << (a*b):
            raise ValueError('bounded literal matrix seed required')
        replay=0
        for i,col in enumerate(problem['columns']):
            if seed >> i & 1:replay^=col
        if replay!=problem['target']:raise ValueError('matrix seed is not in the exact measurement family')
    score=lambda w:len(matrix_factors(w,a,b))
    best=point;best_rank=score(best)
    for seed in [point,*seed_words,*[point^k for k in kernel[:5]]]:
        current=seed;rank=score(current)
        for _ in range(a):
            choices=[(score(current^k),k) for k in kernel]
            if not choices:break
            smaller,k=min(choices)
            if smaller>=rank:break
            current^=k;rank=smaller
        if rank<best_rank:best,best_rank=current,rank
    replay=0
    for i,col in enumerate(problem['columns']):
        if best >> i & 1:replay^=col
    if replay!=problem['target']:raise ValueError('rank descent left exact affine measurement family')
    p=problem['source'];factors=[]
    for left,right in matrix_factors(best,a,b):
        u=d=0
        for i,v in enumerate(p['basis']):
            if left >> i & 1:u^=v
        for i,v in enumerate(problem['even_basis']):
            if right >> i & 1:d^=v
        factors.append(dict(difference=u,even_anchor_offset=d,odd_anchor=d^p['characteristic'],
            left_code=left,right_code=right))
    return dict(status='exact_relaxed_matrix_point_NOT_integer_count_leaf',matrix_word=best,
        rank_upper_bound=best_rank,wing_factors=factors,rank_optimality_NOT_established=True,
        integer_range_AND_output_cost_NOT_established=True)


def _rref_rows(c,rows,partners):
    pivots=[]
    for row,partner in zip(rows,partners):
        before=c.truth;ps=[]
        for x in row:
            ps.append(c.conjunction(before,x));before=c.conjunction(before,-x)
        active=-before
        for x in partner:c.add([-x,active])
        pivots.append(ps)
    for j,ps in enumerate(pivots):
        for i,p in enumerate(ps):
            for h,row in enumerate(rows):
                if h!=j:c.add([-p,-row[i]])
            if j:c.add([-p,*pivots[j-1][:i]])


def build(problem,rank):
    return _build(problem,rank,maximum_variables=60000)


def _build(problem,rank,*,maximum_variables):
    a,b=problem['rows'],problem['cols']
    if (type(rank) is not int or not 1 <= rank <= 4 or not 1 <= a <= 13
            or not 1 <= b <= 47 or a*b>512 or maximum_variables not in (60000,180000)):
        raise ValueError('bounded binary rank-factor search required')
    c=WeightedRangeCNF(rank*(a+b),maximum_variables=maximum_variables)
    left=[[j*a+i+1 for i in range(a)] for j in range(rank)]
    right=[[rank*a+j*b+i+1 for i in range(b)] for j in range(rank)]
    _rref_rows(c,left,right)
    products=[c.conjunction(left[j][i],right[j][h]) for j in range(rank)
              for i in range(a) for h in range(b)]
    columns=problem['columns']*rank
    equations=[([x for x,v in zip(products,columns) if v >> bit & 1],bool(problem['target'] >> bit & 1))
               for bit in range(problem['image_rank'])]
    if problem['target_outside_full_mixed_image']:c.add([])
    return dict(cnf=c,equations=equations,left=left,right=right,rank=rank)


def solve(problem,rank,*,package=None,backend='native_xor',seconds=15):
    if backend not in ('native_xor','cnf') or not .1 <= seconds <= 30:
        raise ValueError('bounded exact rank-factor backend required')
    from pysat.solvers import Solver
    started=time.monotonic();model=build(problem,rank);c=model['cnf']
    if backend=='native_xor':
        from compiler.quadratic_native_xor import NativeXorSolver
        engine=NativeXorSolver(c,package,equations=model['equations'])
    else:
        for literals,rhs in model['equations']:
            signal=-c.truth
            for x in literals:signal=c.xor(signal,x)
            c.add([signal if rhs else -signal])
        engine=Solver(name='m22' if sys.platform=='win32' else 'g4',bootstrap_with=c.clauses)
    report=dict(rank_limit=rank,matrix_shape=[problem['rows'],problem['cols']],
        image_rank=problem['image_rank'],CNF_variables=c.top,CNF_clauses=len(c.clauses),
        canonical_RREF_left_factors=True,wing_factors=None,
        search_coordinates_NOT_physical_QUBO_variables=True,
        integer_range_AND_output_cost_NOT_established=True)
    with engine as solver:
        if backend=='native_xor':answer=solver.solve_for(seconds)
        else:
            timer=Timer(seconds,solver.interrupt);timer.start()
            try:answer=solver.solve_limited(expect_interrupt=True)
            finally:timer.cancel();solver.clear_interrupt()
        report['status']=('native_rank_factor_UNSAT_NEEDS_independent_proof' if answer is False else
                          'rank_factor_budget_NOT_exclusion' if answer is None else 'exact_binary_rank_factor_found')
        if answer:
            assignment={abs(x):int(x>0) for x in solver.get_model()}
            factors=[];replay=0;a,b=problem['rows'],problem['cols']
            p=problem['source']
            for L,R in zip(model['left'],model['right']):
                l=sum(assignment[x] << i for i,x in enumerate(L))
                r=sum(assignment[x] << i for i,x in enumerate(R))
                if not l:continue
                u=d=0
                for i,v in enumerate(p['basis']):
                    if l >> i & 1:u^=v
                for i,v in enumerate(problem['even_basis']):
                    if r >> i & 1:d^=v
                for i in range(a):
                    for j in range(b):
                        if (l >> i & 1) and (r >> j & 1):replay^=problem['columns'][i*b+j]
                factors.append(dict(difference=u,even_anchor_offset=d,
                    odd_anchor=d^p['characteristic'],left_code=l,right_code=r))
            original=p['wanted']
            for f in factors:
                cross=cross_columns(p['rows'],f['difference'])
                for i,v in enumerate(cross):
                    if f['even_anchor_offset'] >> i & 1:original^=v
            if replay!=problem['target'] or p['H'].reduce(original)[0]:
                raise ValueError('rank factor failed full original quotient replay')
            report['wing_factors']=factors
    report['seconds']=time.monotonic()-started
    return report


def certify_exclusion(problem,rank,*,seconds=8):
    """Separate CNF solver and literal RUP replay; timeout is not exclusion."""
    if not .1 <= seconds <= 20:raise ValueError('bounded independent rank proof required')
    if sys.platform=='win32':return dict(status='independent_RUP_backend_not_used_on_Windows')
    from pysat.solvers import Solver
    from scripts.certify_affine_root_enumeration import explicit_empty_step,replay_rup
    from compiler.symbolic_count_range_oracle import compact_rup_lines
    started=time.monotonic();model=_build(problem,rank,maximum_variables=180000);c=model['cnf']
    try:
        for literals,rhs in model['equations']:
            signal=-c.truth
            for x in literals:signal=c.xor(signal,x)
            c.add([signal if rhs else -signal])
    except ValueError as error:
        if 'RAM guard' not in str(error):raise
        return dict(status='independent_rank_CNF_size_guard_NOT_exclusion',CNF_variables=c.top)
    with Solver(name='g4',bootstrap_with=c.clauses,with_proof=True) as engine:
        timer=Timer(seconds,engine.interrupt);timer.start()
        try:answer=engine.solve_limited(expect_interrupt=True)
        finally:timer.cancel();engine.clear_interrupt()
        if answer is not False:
            return dict(status='rank_independent_proof_budget_NOT_exclusion',seconds=time.monotonic()-started)
        lines=explicit_empty_step(engine.get_proof())
    lines,stats=compact_rup_lines(c.clauses,lines)
    if len(lines)>12000:return dict(status='rank_RUP_size_guard_NOT_exclusion',proof_additions=len(lines))
    try:proof=replay_rup(c.clauses,lines,c.top)
    except ValueError as error:
        return dict(status='rank_RUP_replay_failed_NOT_exclusion',error=str(error))
    return dict(status='independently_RUP_certified_binary_rank_exclusion',excluded_rank_limit=rank,
        CNF_variables=c.top,CNF_clauses=len(c.clauses),proof_lines=lines,proof=proof,compression=stats,
        seconds=time.monotonic()-started)
