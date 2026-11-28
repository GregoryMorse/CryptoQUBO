"""Exact sparse-cell seed repair without searching QUBO coefficients.

All moves preserve XOR of cell syndromes. Fundamental null-circuit moves
give cheap descent; a3->2 join can cross a one-circuit local minimum. This
is bounded heuristic syndrome decoding, NOT a minimum-cell certificate.
"""
import itertools
import random
import time


def selected_indices(mask):
    result=[]
    while mask:
        bit=mask&-mask;result.append(bit.bit_length()-1);mask^=bit
    return result


def syndrome(codes,mask):
    result=0
    for i in selected_indices(mask):
        result^=codes[i]
    return result


def collapse_window(codes,mask,*,deadline,maximum_windows=100000):
    """Exact2/3/4->one/zero rewrites, including the MAJ tetrahedron identity."""
    lookup={c:i for i,c in enumerate(codes)};selected=selected_indices(mask);examined=0
    for size in (2,3,4):
        for group in itertools.combinations(selected,size):
            if examined>=maximum_windows or examined%256==0 and time.monotonic()>=deadline:
                return dict(mask=None,windows=examined,complete=False,move=None)
            examined+=1;value=0;removed=0
            for i in group:value^=codes[i];removed|=1<<i
            replacement=lookup.get(value)
            if value and replacement is None:continue
            proposal=mask^removed
            if value:proposal^=1<<replacement
            if proposal.bit_count()<mask.bit_count():
                if syndrome(codes,proposal)!=syndrome(codes,mask):
                    raise ValueError('small-window collapse changed exact syndrome')
                return dict(mask=proposal,windows=examined,complete=False,
                    move=f'{size}_to_'+('1' if value else '0'),removed=list(group),replacement=replacement)
    return dict(mask=None,windows=examined,complete=True,move=None)


def exchange_to_two(codes,mask,window,*,deadline,maximum_queries=8000000):
    if window not in (3,4,5):raise ValueError('bounded exact local exchange window required')
    lookup={c:i for i,c in enumerate(codes)};selected=selected_indices(mask);queries=0
    if len(lookup)!=len(codes):
        raise ValueError('distinct nonzero syndrome coordinates required')
    old=mask.bit_count()
    label={3:'three',4:'four',5:'five'}[window]
    for group in itertools.combinations(selected,window):
        wanted=removed=0
        for a in group:
            wanted^=codes[a];removed|=1<<a
        if not wanted:
            return dict(mask=mask^removed,queries=queries,complete=False,move=f'zero_{label}_circuit')
        for i,first in enumerate(codes):
            if queries>=maximum_queries or queries%256==0 and time.monotonic()>=deadline:
                return dict(mask=None,queries=queries,complete=False,move=None)
            queries+=1;j=lookup.get(wanted^first)
            if j is None or i==j:
                continue
            proposal=mask^removed^(1<<i)^(1<<j)
            if proposal.bit_count()<old:
                if syndrome(codes,proposal)!=syndrome(codes,mask):
                    raise ValueError('window exchange changed its exact syndrome')
                return dict(mask=proposal,queries=queries,complete=False,move=f'{label}_to_two')
    return dict(mask=None,queries=queries,complete=True,move=None)


def exchange_three_for_two(codes,mask,*,deadline,maximum_queries=8000000):
    return exchange_to_two(codes,mask,3,deadline=deadline,maximum_queries=maximum_queries)


def improve(data,*,seconds=20,restarts=12,maximum_queries=8000000,initial_selection=None):
    if not 0<seconds<=90 or not 0<=restarts<=64 or not 0<=maximum_queries<=20000000:
        raise ValueError('finite exact exchange budget required')
    codes=tuple(data['codes']);basis=tuple(data['basis_indices']);target=data['target'];n=len(codes)
    if not 1<=n<=40000 or len(set(codes))!=n or len(basis)>512 or any(c<=0 for c in codes):
        raise ValueError('bounded distinct syndrome dictionary required')
    estimate=n*((n+7)//8+40)
    if estimate>256*2**20:
        raise ValueError('null-circuit cache preallocation budget exceeded')
    if target<0 or target>>len(basis) or any(c>>len(basis) for c in codes):
        raise ValueError('coordinate exceeds exact independent basis')
    if any(codes[i]!=(1<<j) for j,i in enumerate(basis)):
        raise ValueError('original columns no longer form the declared unit basis')
    started=time.monotonic();deadline=started+seconds;rng=random.Random(1952)
    def embed(column):
        mask=0
        while column:
            bit=column&-column;mask^=1<<basis[bit.bit_length()-1];column^=bit
        return mask
    initial=embed(target);best=initial
    if initial_selection is not None:
        indices=list(initial_selection)
        if len(set(indices))!=len(indices) or any(type(i)is not int or not 0<=i<n for i in indices):
            raise ValueError('distinct bounded initial cell selection required')
        warm=sum(1<<i for i in indices)
        if syndrome(codes,warm)!=target:
            raise ValueError('initial selection does not satisfy exact syndrome')
        if warm.bit_count()<best.bit_count():best=warm
    current=best
    circuits=[(1<<i)^embed(c) for i,c in enumerate(codes)]
    circuits=[c for c in circuits if c]
    report=dict(status='bounded_exact_syndrome_exchange_finished',basis_upper_bound=initial.bit_count(),
        initial_upper_bound=current.bit_count(),
        selected=None,fundamental_moves=0,coupled_moves=0,pair_queries=0,
        direct_window_moves=0,direct_windows_examined=0,direct_window_trace=[],
        completed_restarts=0,last_three_to_two_complete=False,
        minimum_count_proved=False,solver_invoked=False,
        null_circuit_cache_estimated_bytes=estimate)
    for restart in range(restarts+1):
        if time.monotonic()>=deadline:
            break
        neutral=[]
        while time.monotonic()<deadline:
            cost=current.bit_count();wanted=cost;choice=None;neutral=[]
            for circuit in circuits:
                proposal=current^circuit;score=proposal.bit_count()
                if score<wanted:
                    wanted=score;choice=proposal
                if cost<=score<=cost+2:
                    neutral.append(circuit)
            if choice is None:
                break
            current=choice;report['fundamental_moves']+=1
            if current.bit_count()<best.bit_count():
                best=current
        while time.monotonic()<deadline:
            direct=collapse_window(codes,current,deadline=deadline)
            report['direct_windows_examined']+=direct['windows']
            if direct['mask'] is None:break
            current=direct['mask'];report['direct_window_moves']+=1
            report['direct_window_trace'].append({k:v for k,v in direct.items() if k!='mask'})
            if current.bit_count()<best.bit_count():best=current
        # A coupled exchange can improve even when EVERY fundamental
        # null-circuit move is non-improving; this is explicitly tested.
        if report['pair_queries']<maximum_queries and time.monotonic()<deadline:
            move=exchange_three_for_two(codes,current,deadline=deadline,
                maximum_queries=maximum_queries-report['pair_queries'])
            report['pair_queries']+=move['queries'];report['last_three_to_two_complete']=move['complete']
            if move['mask'] is not None:
                current=move['mask'];report['coupled_moves']+=1
                if current.bit_count()<best.bit_count():
                    best=current
                continue
        report['completed_restarts']+=1
        if not neutral or not best:
            break
        current=best
        for _ in range(1+restart%2):
            current^=rng.choice(neutral)
    if syndrome(codes,best)!=target:
        raise ValueError('exact exchange seed failed final full coordinate identity')
    report.update(selected=selected_indices(best),cells=best.bit_count(),seconds=time.monotonic()-started)
    return report
