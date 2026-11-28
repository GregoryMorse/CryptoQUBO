"""Joint finite-basis/zero-transversal synthesis with portable exact cuts.

Synthesis over a bank of affine decoders uses one SAT selector per decoder
and shares zero-word literals. Quadratic moment identities are independent
of the decoder. A zero implication with negative support N and positive
support P is therefore exactly the clause: either some N is not selected,
or choose a decoder for which every word of P is arithmetically valid.
"""

from collections import Counter,defaultdict
from itertools import combinations
from math import gcd
import time

import numpy as np

from compiler.local_quadratic_separator import replay_zero_dual
from compiler.quotient_witness_separator import seed_parity_conflicts,separate_chart,word_labels


def one_port_routes(parent,axis,changed_branch):
    """Exact census of both residue weights while fixing the other section.

    The changed half-cube can be shifted by any vector modulo m. Count the
    occurrences of each required inverse residue on the two half-cubes via
    one residue histogram; do not repeat a Boolean cube scan for each shift.
    Arithmetic coverage is a filter, not an energy-feasibility assertion.
    """
    m,n=parent['modulus'],parent['variables']
    if not 3<=m<=127 or not 2<=n<=17 or not 0<=axis<n or changed_branch not in (0,1):
        raise ValueError('bounded one-port shift census required')
    L,R=(parent[s+'_weights'] for s in ('left','right'))
    if len(L)!=n or len(R)!=n or parent.get('target')!=1:raise ValueError('aligned inverse decoder required')
    lo,ro=(parent[s+'_offset'] for s in ('left','right')); other=1-changed_branch
    units=np.array([a for a in range(1,m) if gcd(a,m)==1],dtype=np.int64)
    inv=np.array([pow(int(a),-1,m) for a in units],dtype=np.int64)
    u=np.array([0],dtype=np.int64);v=u.copy()
    for i in range(n):
        if i!=axis:u=np.r_[u,(u+L[i])%m];v=np.r_[v,(v+R[i])%m]
    hist=np.bincount(u*m+v,minlength=m*m)

    def counts(x,y):return hist[((units-x)%m)*m+((inv-y)%m)]

    fixed=(lo+other*L[axis])%m,(ro+other*R[axis])%m
    fixed_counts=counts(*fixed);uncovered=units[fixed_counts==0]
    branches=[]
    for x in range(m):
        for y in range(m):
            if (x,y)==fixed:continue  # current port must remain visible
            f=counts(x,y)+fixed_counts
            if np.any(f==0):continue
            if changed_branch==0:
                offset=(x,y);w=((fixed[0]-x)%m,(fixed[1]-y)%m)
            else:
                offset=fixed;w=((x-fixed[0])%m,(y-fixed[1])%m)
            branches.append(dict(branch_offset=(x,y), offset=offset, weight=w, valid_words=int(f.sum()),
                                 singleton_units=int(np.count_nonzero(f==1)),min_words_per_unit=int(f.min())))
    return branches,uncovered.tolist()


def shifted_decoder(parent,axis,route):
    child=dict(parent,left_weights=list(parent['left_weights']),right_weights=list(parent['right_weights']))
    for j,side in enumerate(('left','right')):
        child[side+'_offset']=route['offset'][j];child[side+'_weights'][axis]=route['weight'][j]
    child['auxiliary_bits']=sum(a==b==0 for a,b in zip(child['left_weights'],child['right_weights']))
    return child


def parity_support(n,words):
    """Replay a compact identity without needing any particular decoder."""
    x,y,u,v=sorted(words)
    d=x^y;t=x^u;a=d&t;b=d^a;c=t^a
    if not 0<=x<y<u<v<1<<n or not a or not b or not c or x^d^t!=v:
        raise ValueError('invalid disjoint-support quadratic parity identity')
    return (x,y,u,v),tuple(sorted((x^a,x^b,x^c,x^a^b^c)))


def geometry_effect(labels,neg,pos):
    """Relevant selections and the subset of those that evade this cut."""
    premise = labels[:,list(neg)]
    relevant = np.all(premise>=0,axis=1)
    # Since one word per inverse pair is selected, repeated labels cannot
    # jointly realize the negative support.
    ordered=np.sort(premise,axis=1)
    relevant &= np.all(ordered[:,1:]!=ordered[:,:-1],axis=1)
    safe = np.all(labels[:,list(pos)]>=0,axis=1)
    return np.flatnonzero(relevant & ~safe).tolist(),np.flatnonzero(relevant & safe).tolist()


def ranked_compact_seeds(labels,seeds,*,limit=22000,deadline=float('inf')):
    """Score exact phase trades by the number of geometries they can cut."""
    rows=np.asarray(seeds,dtype=np.int32)
    if not len(rows):return ()
    if rows.ndim!=2 or rows.shape[1]!=4 or len(rows)>300000 or np.min(rows)<0 or np.max(rows)>=labels.shape[1]:
        raise ValueError('bounded prior parity supports required')
    tiles=[]
    for start in range(0,len(rows),2048):
        if time.monotonic()>=deadline:break
        W=rows[start:start+2048]
        x,y,u,v=W.T;d=x^y;t=x^u;a=d&t;b=d^a;c=t^a
        if not np.all((x<y)&(y<u)&(u<v)&(a!=0)&(b!=0)&(c!=0)&(x^d^t==v)):
            raise ValueError('malformed portable parity identity')
        X=np.column_stack((x^a,x^b,x^c,x^a^b^c))
        ways=np.zeros(len(W),dtype=np.int16)
        for L in labels:
            N=np.sort(L[W],axis=1)
            ways+=(N[:,0]>=0)&np.all(N[:,1:]!=N[:,:-1],axis=1)&np.any(L[X]<0,axis=1)
        for j in np.flatnonzero(ways):tiles.append((-int(ways[j]),start+int(j)))
    return tuple(tuple(map(int,rows[i])) for _,i in sorted(tiles)[:limit])


def chart_parity_supports(chart,labels,n,*,limit=64):
    """Enumerate distinct violated parity identities without a general dual LP."""
    buckets=defaultdict(list); found=0
    for x,y in combinations(chart,2):
        d=x^y
        for u,v in buckets[d]:
            if u==x or u==y or v==x or v==y:continue
            N=tuple(sorted((x,y,u,v)));t=x^u
            # There are three XOR diagonals for a 4-word parallelogram.
            if not d<t or not d<(d^t):continue
            a=d&t;b=d^a;c=t^a
            if not a or not b or not c:continue
            P=tuple(sorted((x^a,x^b,x^c,x^a^b^c)))
            if any(labels[w]<0 for w in P):
                if parity_support(n,N)!=(N,P):raise ValueError('inconsistent canonical compact parity identity')
                yield N,P;found+=1
                if found==limit:return
        buckets[d].append((x,y))


def search_bank(decoders,*,seconds=45,per_chart=1.0,max_charts=512,parity_seeds=(),prior_duals=(),
                max_deferred_per_decoder=6,parity_pass_limit=0,native_seed_limit=0,max_total_cuts=130000):
    from pysat.card import CardEnc
    from pysat.formula import IDPool
    from pysat.solvers import Glucose3

    if (not 1<=len(decoders)<=96 or not 2<=seconds<=150 or not .1<=per_chart<=3 or not 1<=max_charts<=30000
            or not 0<=parity_pass_limit<=128 or not 0<=native_seed_limit<=20000 or not 1<=max_total_cuts<=150000):
        raise ValueError('bounded joint decoder bank required')
    m,n=(decoders[0][k] for k in ('modulus','variables'))
    if not 2<=n<=17 or not 3<=m<=127 or any((d['modulus'],d['variables'],d.get('target'))!=(m,n,1) for d in decoders):
        raise ValueError('same bounded modulus and width required')
    labels=np.stack([word_labels(d).astype(np.int16) for d in decoders]);k=len(labels)
    units=[a for a in range(1,m) if gcd(a,m)==1];pool=IDPool()
    gs=[pool.id(('decoder',i)) for i in range(k)]
    visible=np.flatnonzero(np.any(labels>=0,axis=0));z={int(w):pool.id(('zero',int(w))) for w in visible}
    inv_z={v:w for w,v in z.items()};learned=[];seen=set();stats=Counter();eff=[]
    closed=set();deferred=[[] for _ in decoders];history=[];started=time.monotonic();deadline=started+seconds
    with Glucose3() as solver:
        for row in CardEnc.equals(gs,vpool=pool).clauses:solver.add_clause(row)
        for w,v in z.items():solver.add_clause([-v,*[gs[i] for i in np.flatnonzero(labels[:,w]>=0)]])
        for i,row in enumerate(labels):
            for a in units:
                ids=[z[int(w)] for w in np.flatnonzero(row==a)]
                if not ids:raise ValueError('decoder without complete arithmetic coverage')
                for clause in CardEnc.equals(ids,vpool=pool).clauses:solver.add_clause([-gs[i],*clause])

        def learn(neg,pos,proof=None,*,from_prior=False):
            key=neg,pos
            if key in seen or len(learned)>=max_total_cuts:return False
            bad,safe=geometry_effect(labels,neg,pos)
            if not bad:return False
            clause=[-z[w] for w in neg]+[gs[i] for i in safe]
            solver.add_clause(clause);seen.add(key)
            row=dict(negative=neg,positive=pos,excluded_decoders=bad,relevant_safe_decoders=safe)
            if proof is not None:row['integer_moments']=proof
            learned.append(row);eff.append(len(bad))
            stats['cuts_on_multiple_decoders']+=int(len(bad)>1)
            stats['transported_prior_cuts']+=int(from_prior)
            return True

        # Prior supports can come from any geometry of the same dimension.
        # The identities' arithmetic relevance is recomputed on this bank.
        seed_limit=started+seconds*.29
        ordered=ranked_compact_seeds(labels,parity_seeds,deadline=started+seconds*.13)
        for cut in ordered:
            if time.monotonic()>=seed_limit:break
            learn(*parity_support(n,cut),from_prior=True)
        for proof in prior_duals:
            if time.monotonic()>=seed_limit:break
            learn(*replay_zero_dual(n,proof),proof,from_prior=True)

        if native_seed_limit:
            until=started+seconds*.42;share=max(0,(until-time.monotonic())/k)
            for i in range(k):
                if time.monotonic()>=until or len(learned)>=max_total_cuts:break
                for N in seed_parity_conflicts(labels[i],min(until,time.monotonic()+share),limit=native_seed_limit):
                    stats['native_seed_cuts']+=int(learn(*parity_support(n,N)))

        for attempt in range(max_charts):
            if len(closed)==k or time.monotonic()>=deadline or len(learned)>=max_total_cuts:break
            i=attempt%k
            if i in closed:continue
            active=deferred[i]
            solver.conf_budget(16000)
            feasible=solver.solve_limited(assumptions=[gs[i],*active])
            if feasible is False:
                if active:
                    solver.conf_budget(16000)
                    confirmed=solver.solve_limited(assumptions=[gs[i],*[-d for d in active]])
                else:confirmed=False
                if confirmed is False:closed.add(i);stats['exact_decoder_exclusions']+=1
                else:stats['conditional_heuristic_blockage']+=1
                continue
            if feasible is not True:
                stats['inconclusive_SAT_budget']+=1;continue
            chart=sorted(inv_z[v] for v in solver.get_model() if v in inv_z)
            if len(chart)!=len(units) or set(map(int,labels[i,chart]))!=set(units):
                raise ValueError('joint master did not produce an exact inverse transversal')
            if parity_pass_limit:
                conflicts=list(chart_parity_supports(chart,labels[i],n,limit=parity_pass_limit))
                if conflicts:
                    for N,P in conflicts:learn(N,P)
                    stats['batched_parity_only_charts']+=1
                    history.append(dict(geometry=i,status='exact_infeasible_chart',reason='batched_parity_trade'))
                    continue
            stats['quadratic_separator_calls']+=1
            ans=separate_chart(n,labels[i],chart,min(deadline,time.monotonic()+per_chart),trades=not parity_pass_limit)
            result=ans['status'];reason=ans.get('reason',ans.get('detail',result));stats[reason]+=1
            history.append(dict(geometry=i,status=result,reason=reason))
            if result=='integer_verified_separator':
                return dict(status=result,geometry=i,coefficients=ans['coefficients'],zero_witnesses=chart,
                            closed_decoders=sorted(closed),cuts=learned,stats=dict(stats),chart_trials=history,
                            cut_applications=sum(eff),seconds=time.monotonic()-started)
            if result=='exact_infeasible_chart':
                for proof in ans['cuts']:
                    neg,pos=replay_zero_dual(n,proof)
                    learn(neg,pos,proof)
            elif len(active)<max_deferred_per_decoder:
                v=pool.id(('deferred',i,len(active)));active.append(v)
                solver.add_clause([-v,-gs[i],*[-z[w] for w in chart]])
    return dict(status='exact_bank_infeasible' if len(closed)==k else 'open_finite_bank_NO_CLAIM',
                closed_decoders=sorted(closed),cuts=learned,stats=dict(stats),chart_trials=history,
                cut_applications=sum(eff),seconds=time.monotonic()-started)
