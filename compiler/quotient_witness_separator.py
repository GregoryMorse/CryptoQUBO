"""Unrestricted quadratic separation with movable residue representatives.

The decoder is fixed. The master chooses one arithmetic-valid word per unit.
An exact quadratic moment dependence excludes a conflict, not an entire
decoder. Positives must pass every cube inequality; numerical negatives do
not become conflicts without integer replay.
"""
from collections import defaultdict
from fractions import Fraction
from itertools import combinations
from math import gcd,lcm
import time
import warnings

import numpy as np
from scipy.optimize import OptimizeWarning,linprog

from compiler.local_quadratic_separator import _integer_proposals,replay_zero_dual


def features(words,n):
    w=np.asarray(words,dtype=np.uint64)
    bits=(w[:,None]>>np.arange(n,dtype=np.uint64)&1).astype(np.int8)
    return np.column_stack((bits,*(bits[:,i]*bits[:,j] for i,j in combinations(range(n),2)),
                            np.ones(len(w),dtype=np.int8)))


def word_labels(decoder):
    """Return -1 for invalid words and the left residue for valid words."""
    n=decoder['variables'];m=decoder['modulus']
    if not 2<=n<=18 or not 3<=m<=4096:raise ValueError('bounded shared decoder required')
    labels=np.empty(1<<n,dtype=np.int64)
    weights=np.asarray([decoder['left_weights'],decoder['right_weights']],dtype=np.int64).T
    offsets=np.array([decoder['left_offset'],decoder['right_offset']],dtype=np.int64)
    for start in range(0,len(labels),8192):
        w=np.arange(start,min(start+8192,len(labels)),dtype=np.uint64)
        bits=w[:,None]>>np.arange(n,dtype=np.uint64)&1
        pairs=(bits.astype(np.int64)@weights+offsets)%m
        labels[start:start+len(w)]=np.where(pairs[:,0]*pairs[:,1]%m==1,pairs[:,0],-1)
    return labels


def _certificate(n,negative,positive,bad):
    proof=dict(certificate={**{str(w):-1 for w in negative},**{str(w):1 for w in positive}},
               required_zero_points=sorted(negative),implied_zero_points=sorted(positive),
               contradicting_positive_points=sorted(bad))
    replay_zero_dual(n,proof)
    return proof


def parity_conflicts(chart,labels,n,*,limit=8,max_pair_checks=100000):
    """Find exact degree-three parity trades with disjoint flip supports."""
    chart=sorted(chart);buckets=defaultdict(list);seen=set();checks=count=0
    for x,y in combinations(chart,2):
        d=x^y
        for u,v in buckets[d]:
            checks+=1
            if checks>max_pair_checks:return
            if (x^u)&d==0 or (x^u)&~d==0 or not d&~(x^u):continue
            required=tuple(sorted((x,y,u,v)))
            if required in seen:continue
            seen.add(required)
            # x^y and x^u have a nonempty overlap and two nonempty differences.
            # Use those three regions as the Boolean flip directions.
            a=d&(x^u);b=d^a;c=(x^u)^a
            opposite=(x^a,x^b,x^c,x^a^b^c)
            bad=[w for w in opposite if labels[w]<0]
            if not bad:continue
            yield _certificate(n,required,opposite,bad)
            count+=1
            if count>=limit:return
        buckets[d].append((x,y))


def seed_parity_conflicts(labels,deadline,*,limit=60000,max_words=2048):
    """Vectorized parity trades across all candidate words, not one chart.

    Distinct XOR diagonals identify the three possible pairings of each
    four-word trade. Test only the smallest diagonal to avoid duplicates.
    When the arithmetic-valid pool exceeds the memory cap this is a sample,
    never a completeness claim.
    """
    w=np.flatnonzero(labels>=0)
    if len(w)>max_words:w=w[np.linspace(0,len(w)-1,max_words,dtype=np.int64)]
    i,j=np.triu_indices(len(w),1);d=w[i]^w[j];order=np.argsort(d,kind='stable')
    split=np.flatnonzero(np.diff(d[order]))+1
    chunks=np.split(order,split);count=0
    for block in sorted(chunks,key=len,reverse=True):
        if time.monotonic()>=deadline or count>=limit:return
        if len(block)<2:break
        p,q=np.triu_indices(len(block),1);left=block[p];right=block[q]
        x,y,u,v=w[i[left]],w[j[left]],w[i[right]],w[j[right]];value=int(d[block[0]])
        other=x^u;g=other&value;h=value^g;k=other^g
        a,b,c,e=labels[x],labels[y],labels[u],labels[v]
        keep=(g!=0)&(h!=0)&(k!=0)&(value<other)&(value<(value^other))
        keep&=(a!=b)&(a!=c)&(a!=e)&(b!=c)&(b!=e)&(c!=e)
        keep&=(labels[x^g]<0)|(labels[x^h]<0)|(labels[x^k]<0)|(labels[x^g^h^k]<0)
        for row in zip(x[keep],y[keep],u[keep],v[keep]):
            yield tuple(sorted(map(int,row)));count+=1
            if count>=limit:return


def replay_parity_clause(n,labels,words):
    s=tuple(sorted(words));x,y,u,v=s;d=y^x;t=u^x
    a=d&t;b=d^a;c=t^a
    if not a or not b or not c or x^d^t!=v or len(set(map(int,labels[list(s)])))!=4 or any(labels[w]<0 for w in s):
        raise ValueError('invalid parity-chart conflict premise')
    opposite=(x^a,x^b,x^c,x^a^b^c);bad=[w for w in opposite if labels[w]<0]
    if not bad:raise ValueError('parity conflict requires an invalid arithmetic word')
    return _certificate(n,s,opposite,bad)


def _lp(seconds,*args,**kwargs):
    with warnings.catch_warnings():
        warnings.filterwarnings('ignore',message='Unrecognized options detected.*threads',category=OptimizeWarning)
        return linprog(*args,method='highs',options=dict(time_limit=seconds,threads=1),**kwargs)


def _exact_affine_solution(matrix,rhs,hint):
    """Fraction-free recovery, with only the free coordinates using hints."""
    from sympy import ZZ
    from sympy.polys.matrices import DomainMatrix

    width=matrix.shape[1]
    table=np.column_stack((matrix,rhs)).tolist()
    reduced,den,pivots=DomainMatrix.from_list(table,ZZ).rref_den(method='FF')
    if width in pivots:return None
    rows=reduced.to_list();den=int(den);pivots=set(pivots)
    free=tuple(i for i in range(width) if i not in pivots)
    values=[Fraction(0) for _ in range(width)]
    for j in free:values[j]=Fraction(float(hint[j])).limit_denominator(1000000)
    for i,j in enumerate(sorted(pivots)):
        values[j]=(int(rows[i][-1])-sum(int(rows[i][k])*values[k] for k in free))/Fraction(den)
    return values


def _integer_scale(values):
    den=lcm(*(v.denominator for v in values));q=[int(v*den) for v in values]
    g=gcd(*q) or 1
    return tuple(v//g for v in q)


def _exact_dual_support(matrix,values):
    """Use reported nonzeros only as a basis proposal, not as a certificate."""

    for tolerance in (1e-8,1e-11):
        ids=np.flatnonzero(abs(values)>tolerance)
        if not len(ids) or len(ids)>160:continue
        rhs=np.zeros(matrix.shape[0],dtype=np.int8);rhs[-1]=1
        sol=_exact_affine_solution(matrix[:,ids],rhs,values[ids])
        if sol is not None:
            cert=[0]*len(values)
            for at,v in zip(ids,_integer_scale(sol)):cert[int(at)]=v
            yield tuple(cert)


def _dual(n,chart,W,F,labels,deadline):
    d=F.shape[1];Z=features(chart,n);k=len(Z);bad=(labels[W]<0).astype(np.int8)
    matrix=np.vstack((np.column_stack((Z.T,F.T)),np.r_[np.zeros(k,dtype=np.int8),bad]))
    dual=_lp(max(.05,min(1.5,deadline-time.monotonic())),np.zeros(k+len(W)),
             A_eq=matrix,
             b_eq=[*([0]*d),1],bounds=[(None,None)]*k+[(0,None)]*len(W))
    if dual.x is None:return None
    from itertools import chain
    extra=_exact_dual_support(matrix,dual.x) if n<=16 and deadline-time.monotonic()>.1 else ()
    for attempt in chain(_integer_proposals(dual.x),extra):
        y={int(w):v for w,v in zip((*chart,*W.tolist()),attempt) if v}
        neg=sorted(w for w,v in y.items() if v<0);pos=sorted(w for w,v in y.items() if v>0)
        targets=[w for w in pos if labels[w]<0]
        if not targets or not set(neg)<=set(chart):continue
        proof=dict(certificate={str(i):v for i,v in y.items()},required_zero_points=neg,
                   implied_zero_points=pos,contradicting_positive_points=targets)
        try:replay_zero_dual(n,proof)
        except ValueError:continue
        return proof
    return None


def _scan(n,labels,q,*,integer,batch=256):
    """Stream cube inequalities and return the most violated words."""
    bad=[];q=np.asarray(q,dtype=np.int64 if integer else np.float64)
    for start in range(0,len(labels),4096):
        w=np.arange(start,min(start+4096,len(labels)),dtype=np.uint64)
        value=features(w,n)@q
        gap=(labels[start:start+len(w)]<0).astype(np.int8)-value
        at=np.flatnonzero(gap>(0 if integer else 1e-7))
        if len(at)>batch:at=at[np.argpartition(gap[at],-batch)[-batch:]]
        bad.extend((float(gap[i]),start+int(i)) for i in at)
        if len(bad)>2*batch:bad=sorted(bad,reverse=True)[:batch]
    return [w for _,w in sorted(bad,reverse=True)[:batch]]


def separate_chart(n,labels,chart,deadline,*,trades=True):
    """Find a quadratic or an exact blocked chart; otherwise return unknown."""
    if trades:
        cuts=list(parity_conflicts(chart,labels,n))
        if cuts:return dict(status='exact_infeasible_chart',cuts=cuts,reason='parity_trade')
    zeros=set(chart);Z=features(chart,n);d=Z.shape[1]
    words={w^(1<<j) for w in chart for j in range(n)}-zeros
    detail='deadline_or_round_limit'
    for iteration in range(12):
        if time.monotonic()>=deadline:break
        W=np.array(sorted(words),dtype=np.int64);F=features(W,n)
        lp=_lp(max(.05,min(2,deadline-time.monotonic())),np.zeros(d),A_eq=Z,b_eq=np.zeros(len(Z)),
               A_ub=-F,b_ub=-(labels[W]<0).astype(np.int8),bounds=(None,None))
        if lp.status==2:
            proof=_dual(n,chart,W,F,labels,deadline)
            if proof:return dict(status='exact_infeasible_chart',cuts=[proof],reason='rational_dual')
            detail='infeasible_dual_unrecovered'
        if lp.x is None:
            if lp.status!=2:detail=f'LP_status_{lp.status}'
            break
        bad=_scan(n,labels,lp.x,integer=False)
        if not bad:
            from itertools import chain
            rhs=(labels[W]<0).astype(np.int8)
            def recover_primal():
                if n>16 or deadline-time.monotonic()<=.1:return
                near=abs(F@lp.x-rhs)<1e-7
                if np.count_nonzero(near)>4096:return
                r=_exact_affine_solution(np.vstack((Z,F[near])),np.r_[np.zeros(len(Z),dtype=np.int8),rhs[near]],lp.x)
                if r is not None:yield _integer_scale(r)
            for q in chain(_integer_proposals(lp.x),recover_primal()):
                if sum(map(abs,q))>=1<<46 or np.any(Z@np.asarray(q,dtype=np.int64)):
                    continue
                if not _scan(n,labels,q,integer=True):
                    return dict(status='integer_verified_separator',coefficients=q,iterations=iteration+1)
            detail='primal_integer_recovery_failed';break
        fresh=set(bad)-words-zeros
        if not fresh:detail='numerical_stall';break
        words.update(fresh)
    return dict(status='unknown_numerical_or_budget',detail=detail)


def search(decoder,seed_words,*,seconds=8,max_charts=150,trades=True,seed_limit=0,defer_unknown=0,prior_duals=(),
           try_seed_first=False):
    """Decision only for this decoder; changes the selected zero chart."""
    from pysat.card import CardEnc
    from pysat.formula import IDPool
    from pysat.solvers import Glucose3

    deadline=time.monotonic()+seconds;labels=word_labels(decoder);n=decoder['variables'];m=decoder['modulus']
    groups=defaultdict(list)
    for w in np.flatnonzero(labels>=0):groups[int(labels[w])].append(int(w))
    if len(groups)!=sum(gcd(i,m)==1 for i in range(1,m)):
        return dict(status='decoder_misses_units',units=len(groups),charts=0)
    seed={int(labels[w]):int(w) for w in sorted(seed_words) if labels[w]>=0}
    if set(seed)!=set(groups):raise ValueError('complete covering seed required')
    initial=sorted(seed.values());chart=initial;blocks=[];parity=[];seen=set();results=defaultdict(int);pool=IDPool()
    deferred=[];details=defaultdict(int)
    ids={w:pool.id(w) for words in groups.values() for w in words};back={v:w for w,v in ids.items()}
    def report(status,**kwargs):
        return dict(status=status,charts=sum(results.values()),semantics=len(groups),
                    singleton_groups=sum(len(g)==1 for g in groups.values()),
                    maximum_group=max(map(len,groups.values())),arithmetic_valid_words=len(ids),
                    exact_conflicts=blocks,seed_parity_clauses=parity,reasons=dict(results),
                    deferred_unknown_charts=len(deferred),unknown_details=dict(details),**kwargs)
    with Glucose3() as solver:
        for words in groups.values():
            for clause in CardEnc.equals([ids[w] for w in words],vpool=pool).clauses:solver.add_clause(clause)
        for proof in prior_duals:
            neg,pos=replay_zero_dual(n,proof)
            if neg in seen or any(w not in ids for w in neg) or len({int(labels[w]) for w in neg})!=len(neg):continue
            bad=[w for w in pos if labels[w]<0]
            if not bad:continue
            blocks.append(dict(proof,contradicting_positive_points=bad));seen.add(neg)
            solver.add_clause([-ids[w] for w in neg])
        # A geometric recoding carries a meaningful, already complete seed
        # chart. The parity prepass otherwise replaces it with an arbitrary
        # SAT model before the first LP ever sees it.
        if try_seed_first and seed_limit:
            ans=separate_chart(n,labels,initial,min(deadline,time.monotonic()+seconds*.35),trades=trades)
            results['inherited_seed:'+ans.get('reason',ans['status'])]+=1
            if ans['status']=='integer_verified_separator':
                return report(ans['status'],coefficients=ans['coefficients'],witnesses=initial,changed_witnesses=0)
            if ans['status']=='exact_infeasible_chart':
                for proof in ans['cuts']:
                    s=tuple(proof['required_zero_points'])
                    if s not in seen:
                        solver.add_clause([-ids[w] for w in s]);blocks.append(proof);seen.add(s)
            else:details['inherited_seed:'+ans.get('detail',ans['status'])]+=1
        if seed_limit:
            for words in seed_parity_conflicts(labels,deadline,limit=seed_limit):
                if words in seen:continue
                parity.append(words);seen.add(words);solver.add_clause([-ids[w] for w in words])
                if len(parity)%8192==0:
                    solver.conf_budget(4000);sat=solver.solve_limited()
                    if sat is False:return report('exact_infeasible_every_witness_chart_for_this_decoder')
        if seed_limit or blocks:
            solver.conf_budget(20000);sat=solver.solve_limited()
            if sat is False:return report('exact_infeasible_every_witness_chart_for_this_decoder')
            if sat is not True:return report('unknown_master_conflict_budget')
            model=set(solver.get_model());chart=sorted(w for w in back.values() if ids[w] in model)
        for _ in range(max_charts):
            if time.monotonic()>=deadline:break
            ans=separate_chart(n,labels,chart,deadline,trades=trades)
            results[ans.get('reason',ans['status'])]+=1
            if ans['status']=='integer_verified_separator':
                return report(ans['status'],coefficients=ans['coefficients'],witnesses=chart,
                              changed_witnesses=len(set(chart)-set(initial)))
            if ans['status']!='exact_infeasible_chart':
                details[ans.get('detail',ans['status'])]+=1
                if len(deferred)>=defer_unknown:return report(ans['status'])
                select=pool.id(('deferred_chart',len(deferred)))
                deferred.append(select);solver.add_clause([-select,*[-ids[w] for w in chart]])
            else:
                for proof in ans['cuts']:
                    s=tuple(proof['required_zero_points'])
                    if s not in seen:
                        solver.add_clause([-ids[w] for w in s]);blocks.append(proof);seen.add(s)
            solver.conf_budget(10000);sat=solver.solve_limited(assumptions=deferred)
            if sat is False:
                if deferred:
                    solver.conf_budget(10000);confirmed=solver.solve_limited(assumptions=[-d for d in deferred])
                    if confirmed is not False:return report('unknown_deferred_charts')
                return report('exact_infeasible_every_witness_chart_for_this_decoder')
            if sat is not True:return report('unknown_master_conflict_budget')
            chart=sorted(back[v] for v in solver.get_model() if v in back)
            if len(chart)!=len(groups) or len(set(map(int,labels[chart])))!=len(groups):
                raise ValueError('incomplete residue representative selection')
    return report('unknown_chart_or_time_budget')
