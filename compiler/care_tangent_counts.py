"""One-output count cells on a verified parent chart, and exact rewrites."""
from collections import Counter
from itertools import combinations
from random import Random
import time

from compiler.dyadic_tangent_lift import cell_column
from compiler.syndrome_exchange import collapse_window,exchange_three_for_two,exchange_to_two,selected_indices
from scripts.derive_dyadic_quadratic_gate_lift import BinarySpan


def certified_literal_ranges(ordinary, *, seconds=12, maximum_fives=25000):
    """All short four-count holes, then five-counts inherited from paired holes.

    A forbidden 4-pattern and its antipode stay forbidden if any fifth
    bit is appended. Their signed five-bit count is therefore in [1,4].
    The bounded five-cell screen is not a census of all five-cell forms.
    """
    if not 1<=seconds<=35 or not 0<=maximum_fives<=100000 or not 4<=len(ordinary)-1<=48:
        raise ValueError('bounded care literal count bank required')
    deadline=time.monotonic()+seconds
    full,*bits=ordinary
    n=len(bits)
    pair={(i,j):tuple((bits[i]^(full if p&1 else 0))&(bits[j]^(full if p&2 else 0))
                      for p in range(4)) for i,j in combinations(range(n),2)}
    accepted={}; inherited={}; visited=0; complete=True
    polarity_order=(3,5,6,1,2,4,7,0)
    for value in combinations(range(n),4):
        visited+=1
        if visited&255==0 and time.monotonic()>=deadline:
            complete=False;break
        a,b,c,d=value; front=pair[a,b]; back=pair[c,d]
        for p in polarity_order:
            q=p^15
            one_missing=not(front[p&3]&back[p>>2])
            zero_missing=not(front[q&3]&back[q>>2])
            if one_missing or zero_missing:
                mask=p if one_missing else q
                accepted.setdefault(value,(mask,0))
            if one_missing and zero_missing:
                # All 0 and all 1 are absent; choose the balanced interval
                # and inherit the same two holes to each fifth-bit port.
                accepted[value]=(p,1)
                if len(inherited)<maximum_fives:
                    flips={j:(p>>i)&1 for i,j in enumerate(value)}
                    for extra in range(n):
                        if extra in flips:continue
                        wider=tuple(sorted((*value,extra)))
                        mask=sum(flips.get(j,0)<<i for i,j in enumerate(wider))
                        inherited.setdefault(wider,(mask,1))
                        if len(inherited)>=maximum_fives:break
                break
    accepted.update(inherited)
    return accepted,dict(four_supports_tested=visited,complete_four_literal_range_search=complete,
        certified_four_supports=len(accepted)-len(inherited),
        certified_inherited_five_supports=len(inherited),enumerated_all_five_supports=False)


def recognize(graph, *, seconds=30, seed=1, maximum_fives=25000, sparse_restarts=16,warm_cells=None):
    """Exact candidate replays; randomized sparse basis is not a lower bound."""
    if not 5<=seconds<=85 or not 0<=sparse_restarts<=24:
        raise ValueError('bounded care count synthesis required')
    deadline=time.monotonic()+seconds
    ordinary=graph['ordinary']; span=graph['span']; n=len(ordinary)-1
    ranges,diagnostic=certified_literal_ranges(ordinary,seconds=min(16,max(1,seconds/3)),
                                              maximum_fives=maximum_fives)
    graph['range_cells']=ranges
    pairs={c:span.reduce(cell_column(c,ordinary))[0] for c in combinations(range(n),2)}
    bank={}; limited=False
    for c in (*pairs,*combinations(range(n),3),*ranges):
        s=0
        for p in combinations(c,2):s^=pairs[p]
        if s:
            bank.setdefault(s,c)
            # A warm rewrite needs every available count, including the
            # five-input forms that followed all four forms in the census.
            if len(bank)>=(60000 if warm_cells is not None else 16000):
                limited=True;break
    target=graph['residue']
    diagnostics=dict(diagnostic,distinct_signatures=len(bank),signature_bank_guard_reached=limited,
        distinct_signatures_by_arity=dict(Counter(map(len,bank.values()))),exact_sparse_optimum=False)

    def finish(cells,status,**extra):
        if cells is not None:
            t=graph['carries']
            for c in cells:t^=cell_column(c,ordinary)
            if span.reduce(t)[0]:raise ValueError('care-range carry lost exact chart identity')
        return cells,dict(diagnostics,status=status,**extra)
    if not target:return finish((),'already_affine')
    if target in bank:return finish((bank[target],),'range_bank_one')
    for s,c in bank.items():
        if s^target in bank:return finish((c,bank[s^target]),'range_bank_two')
    # Test triples with at least one new shape while constructing the
    # representation below. This exhausts a focused scope, not all covers.
    misses=0; three_complete=warm_cells is None
    for sig,extra in bank.items():
        if warm_cells is not None:break
        if len(extra)<4:continue
        z=target^sig
        for val,other in bank.items():
            misses+=1
            if misses&16383==0 and time.monotonic()>deadline-seconds/3:
                three_complete=False;break
            c3=bank.get(z^val)
            if c3 is not None:return finish((extra,other,c3),'range_bank_three',three_queries=misses)
        if not three_complete:break
    diagnostics.update(three_scope_complete=three_complete,three_queries=misses)
    # Fixed exact pair-coordinate basis first; later randomized orders
    # only change the sparse representative, never semantic constraints.
    P=BinarySpan(tuple(pairs.values()))
    C=BinarySpan(tuple(v for v,_ in P.basis.values()))
    rem,t=C.reduce(target)
    if rem:return finish(None,'no_range_carry_in_quadratic_span')
    cells=tuple(bank.values())
    codes=tuple(C.reduce(s)[1] for s in bank)
    if len(set(codes))!=len(bank):raise AssertionError('range signature coordinates collided')
    rng=Random(seed); best=None; started_bases=0
    plain=list(range(len(codes)))
    exchange_queries=0
    warm_initial=None
    warm_moves=[]
    warm_window_checks=[]
    if warm_cells is not None:
        index={v:i for i,v in enumerate(bank)}
        mask=0
        witness=0
        for raw in warm_cells:
            s=span.reduce(cell_column(tuple(raw),ordinary))[0]
            witness^=s
            if s:
                if s not in index:raise ValueError('warm cell is outside the enlarged count bank')
                mask^=1<<index[s]
        if witness!=target:raise ValueError('warm cell combination lost current exact carry')
        warm_initial=mask.bit_count();best=mask
        warm_limit=deadline-seconds/6
        for step in range(20):
            if time.monotonic()>=warm_limit or best.bit_count()<=7:break
            move=collapse_window(codes,best,deadline=warm_limit)
            if move['mask'] is None:
                for width in (3,4,5):
                    move=exchange_to_two(codes,best,width,deadline=warm_limit,maximum_queries=90000000)
                    exchange_queries+=move['queries']
                    warm_window_checks.append(dict(window=width,start_cells=best.bit_count(),
                        queries=move['queries'],complete=move['complete']))
                    if move['mask'] is not None or time.monotonic()>=warm_limit:break
            if move['mask'] is None:break
            best=move['mask']
            warm_moves.append(dict(move=move['move'],cells=best.bit_count()))
    for trial in range(sparse_restarts+1):
        if (trial or best is not None) and (time.monotonic()>deadline or best is not None and best.bit_count()<=7):break
        order=plain.copy()
        if trial:rng.shuffle(order)
        else:order.sort(key=lambda i:-len(cells[i]))
        B=BinarySpan(())
        for i in order:
            B._insert(codes[i],1<<i)
            if len(B.basis)==len(C.basis):break
        residual,mask=B.reduce(t)
        if residual:raise AssertionError('complete quadratic span lost in cell bank')
        started_bases+=1
        if best is None or mask.bit_count()<best.bit_count():best=mask
        for _ in range(8):
            if time.monotonic()>=deadline or mask.bit_count()<=2:break
            change=collapse_window(codes,mask,deadline=deadline,maximum_windows=120000)
            if change['mask'] is None:break
            mask=change['mask']
            if mask.bit_count()<best.bit_count():best=mask
        if trial in (0,3,7) and mask.bit_count()>3:
            polled=exchange_three_for_two(codes,mask,deadline=deadline,maximum_queries=1800000)
            exchange_queries+=polled['queries']
            if polled['mask'] is not None and polled['mask'].bit_count()<best.bit_count():best=polled['mask']
        if best.bit_count()<=7:break
    ans=tuple(cells[i] for i in selected_indices(best))
    return finish(ans,'range_bank_bounded_sparse_representative',bases=started_bases,
                  exchange_queries=exchange_queries,selected_arity=list(map(len,ans)),
                  verified_warm_start=warm_initial,warm_moves=warm_moves,warm_window_checks=warm_window_checks)
