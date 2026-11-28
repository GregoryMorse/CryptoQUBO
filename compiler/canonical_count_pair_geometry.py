"""Canonical difference-span synthesis with NO free characteristic envelope.

For odd anchors and W=span(u_j), exact paired geometry can be written
Q(s)+cross(e0,s)+sum cross(d_j,u_j), where d_j is even and s lies in W.
All independent W bases are represented by one RREF; a nonzero s costs
rank(W) pairs, while s=0 costs at most rank(W)+1 pairs. Known count
selectors are explicitly charged, never quotient out an unconstructed H.
Positive geometry still needs full-care integer range and leaf admission.
"""
import sys
import time
from threading import Timer
from itertools import combinations
from compiler.weighted_range_cnf import WeightedRangeCNF
from compiler.count_wing_rank_factor import _rref_rows
from compiler.two_count_clique_linearization import pair_rows,cross_columns,clique,linear_family
from compiler.count_pair_span_lifting import basis_with_sum
from compiler.one_new_count_geometry import complement_taxonomy
from scripts.derive_dyadic_quadratic_gate_lift import BinarySpan


def build(g,basis,*,rank=3,retained=2,zero_sum=False):
    from pysat.card import CardEnc,EncType
    n=g['n'];basis=tuple(basis);k=len(basis);m=len(g['old']);e=n-1
    output_pairs=rank+int(zero_sum)
    if (type(rank) is not int or not 1 <= rank <= 4 or type(zero_sum) is not bool
            or not 1 <= k <= 13 or len(BinarySpan(basis).basis)!=k
            or any(type(u) is not int or not 0 < u < 1 << n or u.bit_count()%2 for u in basis)
            or type(retained) is not int or not 0 <= retained <= 6 or 2*output_pairs+retained>8):
        raise ValueError('bounded independent canonical pair span and charged output budget required')
    taxonomy=complement_taxonomy(g);rows=pair_rows(g['q'],n)
    c=WeightedRangeCNF(rank*(k+e)+rank+m,maximum_variables=60000)
    left=[[j*k+i+1 for i in range(k)] for j in range(rank)]
    right=[[rank*k+j*e+i+1 for i in range(e)] for j in range(rank)]
    aggregate=list(range(rank*(k+e)+1,rank*(k+e)+rank+1))
    selectors=list(range(rank*(k+e)+rank+1,rank*(k+e)+rank+m+1))
    _rref_rows(c,left,right)
    card=CardEnc.atmost(lits=selectors,bound=min(retained,m),top_id=c.top,encoding=EncType.seqcounter)
    c.top=max(c.top,card.nv)
    for clause in card.clauses:c.add(clause)
    contributions=[];cross=[cross_columns(rows,u) for u in basis]
    for L,R in zip(left,right):
        for i,l in enumerate(L):
            for h,r in enumerate(R):
                col=cross[i][0]^cross[i][h+1]
                if col:contributions.append((c.conjunction(l,r),col))
    scode=[]
    for i in range(k):
        value=-c.truth
        for L,a in zip(left,aggregate):value=c.xor(value,c.conjunction(L[i],a))
        scode.append(value)
    if zero_sum:
        for a in aggregate:c.add([-a])
    else:
        c.add(scode)
        contributions.extend((x,clique(rows,u)^cross[i][0]) for i,(x,u) in enumerate(zip(scode,basis)))
        for i,j in combinations(range(k),2):
            col=0
            for axis,v in enumerate(cross[i]):
                if basis[j] >> axis & 1:col^=v
            if col:contributions.append((c.conjunction(scode[i],scode[j]),col))
    contributions.extend(zip(selectors,g['old']))
    equations=[([x for x,col in contributions if col >> bit & 1],bool(g['wanted'] >> bit & 1))
               for bit in range(g['quadratic_care_rank'])]
    return dict(cnf=c,equations=equations,left=left,right=right,aggregate=aggregate,selectors=selectors,
        basis=basis,rows=rows,rank=rank,retained=retained,zero_sum=zero_sum,
        physical_count_output_bound=2*output_pairs+retained,complement_preflight=taxonomy,
        no_free_characteristic_count_states=True)


def solve(g,basis,*,rank=3,retained=2,zero_sum=False,package=None,seconds=15,backend='native_xor'):
    if backend not in ('native_xor','cnf') or not .1 <= seconds <= 30:
        raise ValueError('bounded canonical exact coefficient geometry required')
    from pysat.solvers import Solver
    started=time.monotonic();model=build(g,basis,rank=rank,retained=retained,zero_sum=zero_sum);c=model['cnf']
    if backend=='native_xor':
        from compiler.quadratic_native_xor import NativeXorSolver
        engine=NativeXorSolver(c,package,equations=model['equations'])
    else:
        for literals,rhs in model['equations']:
            signal=-c.truth
            for x in literals:signal=c.xor(signal,x)
            c.add([signal if rhs else -signal])
        engine=Solver(name='m22' if sys.platform=='win32' else 'g4',bootstrap_with=c.clauses)
    report=dict(status='canonical_pair_geometry_budget_NOT_exclusion',point=None,
        rank_limit=rank,retained_count_limit=retained,zero_aggregate_difference=zero_sum,
        charged_count_output_bound=model['physical_count_output_bound'],CNF_variables=c.top,CNF_clauses=len(c.clauses),
        source_difference_dimension=len(basis),all_pair_basis_changes_canonically_represented=True,
        no_free_characteristic_count_states=True,integer_range_NOT_established=True)
    with engine as solver:
        if backend=='native_xor':answer=solver.solve_for(seconds)
        else:
            timer=Timer(seconds,solver.interrupt);timer.start()
            try:answer=solver.solve_limited(expect_interrupt=True)
            finally:timer.cancel();solver.clear_interrupt()
        if answer is False:report['status']='canonical_pair_native_UNSAT_NEEDS_independent_proof'
        elif answer:
            assignment={abs(x):int(x>0) for x in solver.get_model()}
            value=lambda x:assignment[abs(x)]^int(x<0)
            W=[];s=0;mixed=0
            rows=model['rows'];n=g['n']
            for L,R,a in zip(model['left'],model['right'],model['aggregate']):
                u=d=0
                for x,v in zip(L,basis):
                    if value(x):u^=v
                for i,x in enumerate(R,1):
                    if value(x):d^=1^(1 << i)
                if u:W.append(u)
                if value(a):s^=u
                for i,col in enumerate(cross_columns(rows,u)):
                    if d >> i & 1:mixed^=col
            chosen=[i for i,x in enumerate(model['selectors']) if value(x)]
            residual=g['wanted']
            for i in chosen:residual^=g['old'][i]
            if mixed^clique(rows,s)^cross_columns(rows,s)[0]!=residual:
                raise ValueError('canonical span master failed original coefficient geometry replay')
            if not W:
                differences=[]
            elif zero_sum:
                total=0
                for u in W:total^=u
                differences=[*W,total]
            else:
                rem,code=BinarySpan(W).reduce(s)
                if rem or not code:raise ValueError('aggregate is not a nonzero vector in canonical W')
                differences=basis_with_sum(W,code)
            # Independent original equations, with EVERY even-anchor null
            # direction retained for the integer realization stage.
            columns=[];target=residual
            for u in differences:
                cross=cross_columns(rows,u)
                columns.extend(cross[0]^cross[i] for i in range(1,n))
                target^=clique(rows,u)^cross[0]
            family=linear_family(columns,target)
            if family is None:raise ValueError('canonical geometry could not pay its actual paired-output cost')
            report.update(status='exact_canonical_pair_span_geometry_NEEDS_integer_range',point=dict(
                differences=differences,aggregate_difference=s,selected_old_indices=chosen,
                exact_full_anchor_family_nullity=len(family[1]),
                charged_count_outputs=2*len(differences)+len(chosen),
                actual_geometry_replayed_without_free_H=True))
    report['seconds']=time.monotonic()-started
    return report
