"""Exact bounded joins for an arbitrary AND/MAJ bank with a preferred hub.

The scope is at most two cells outside the distinguished hub. Quotienting
by the full hub span groups the only external pairs which can cancel.
All returned identities are replayed in the original tangent chart.
"""
from collections import defaultdict
from itertools import combinations
from pathlib import Path
import subprocess
import tempfile
import time

from compiler.dyadic_tangent_lift import cell_column
from scripts.derive_dyadic_quadratic_gate_lift import BinarySpan


def _prepare(graph, hub, alternate_hub=None):
    n=len(graph['ordinary'])-1
    if type(hub) is not int or not 0<=hub<n<=48:
        raise ValueError('explicit hub and bounded physical chart required')
    if alternate_hub is not None and (type(alternate_hub) is not int or not 0<=alternate_hub<n or alternate_hub==hub):
        raise ValueError('distinct physical alternate hub required')
    red=graph['span']
    core={}
    for a,b in combinations(range(n),2):
        if hub in (a,b):continue
        c=tuple(sorted((a,b,hub)))
        v=red.reduce(cell_column(c,graph['ordinary']))[0]
        if v:core.setdefault(v,c)
    H=BinarySpan(tuple(core))
    base,t=H.reduce(graph['residue'])
    out={}
    if alternate_hub is not None:
        # Do not discard signatures also present on the first hub: each
        # half has its own cardinality cap in the exact native join.
        for a,b in combinations((i for i in range(n) if i!=alternate_hub),2):
            c=tuple(sorted((a,b,alternate_hub)))
            v=red.reduce(cell_column(c,graph['ordinary']))[0]
            if v:out.setdefault(v,c)
    else:
        for arity in (2,3):
            for c in combinations(range(n),arity):
                if arity==3 and hub in c:continue
                v=red.reduce(cell_column(c,graph['ordinary']))[0]
                if v and v not in core:out.setdefault(v,c)
    keys=list(core.values())+list(out.values())
    groups=defaultdict(list)
    for i,v in enumerate(out,len(core)):
        a,b=H.reduce(v)
        groups[a].append((i,b))
    return keys,list(core),groups,base,t,H


def _raw_pairs(group):
    for i,(u,x) in enumerate(group):
        for v,y in group[i+1:]:
            yield u,v,x^y


def recognize_native(graph, hub, *, seconds=90, maximum_cells=6, alternate_hub=None,resume_attempt=None):
    """Compact exact hash join. All native hits also replay on packed care."""
    if (not 1<=seconds<=115 or maximum_cells not in (5,6,7)
            or (alternate_hub is not None and maximum_cells!=7)):
        raise ValueError('bounded native join limits required')
    start=time.monotonic()
    keys,core,groups,base,t,H=_prepare(graph,hub,alternate_hub)
    homogeneous=groups[base]
    groups_sorted=sorted(groups)
    labels={a:i for i,a in enumerate(groups_sorted)}
    compatible=[(a,a^base) for a in groups_sorted if a<=a^base and a^base in groups]
    eligible=sum((len(groups[a])*(len(groups[a])-1)//2 if a==b else len(groups[a])*len(groups[b]))
                 for a,b in compatible)
    n=len(core)
    pure=maximum_cells==7 and alternate_hub is None
    info=dict(hub=hub,hub_signatures=n,external_signatures=len(keys)-n,
        eligible_external_singles=len(homogeneous),eligible_external_pairs=eligible,
        target_in_hub_span=not bool(base),native_exact_collision_replay=True,pure_same_hub_scope=pure,
        alternate_hub=alternate_hub)
    skip=0
    if resume_attempt is not None:
        from math import comb
        compare=('hub','hub_signatures','external_signatures','alternate_hub')
        if (alternate_hub is None or any(info[k]!=resume_attempt.get(k) for k in compare)
                or resume_attempt['status']!='native_deadline'
                or resume_attempt['phase']!='two_hub_3_plus_4'
                or 'quartets_skipped' in resume_attempt and resume_attempt['quartets_skipped']):
            raise ValueError('native split resume does not match original search')
        prefix=next(int(line.split()[-1]) for line in resume_attempt['native_completed_phases']
                    if line.startswith('COMPLETE two_hub_3_plus_3 '))
        # Native deadline counter increments before probing the final
        # item: that item is the first unexamined zero-based quartet.
        skip=resume_attempt['iterations']-prefix-1
        if not 0<skip<comb(len(homogeneous),4):raise ValueError('invalid completed quartet prefix')
    if pure and base:return None,dict(info,status='outside_complete_hub_span',seven_pure_scope_complete=True)
    if pure and not t:return (),dict(info,status='target_affine',seven_pure_scope_complete=True)
    if pure:
        keys=keys[:n];groups={0:[]};groups_sorted=[0];labels={0:0};base=0;compatible=[];eligible=0
    if alternate_hub is not None:
        if any(groups[p] for p in groups if p):raise AssertionError('majority triangle identity failed')
        if base:return None,dict(info,status='outside_complete_two_hub_span',two_hub_scope_complete=True)
        if not t:return (),dict(info,status='target_affine',two_hub_scope_complete=True)
    words=max(1,(n+63)//64)
    if n>768 or len(keys)>=16384 or eligible>27000000:
        return None,dict(info,status='native_allocation_guard')
    core_codes=[H.reduce(v)[1] for v in core]
    def data(v):return ' '.join(str((v>>(64*i))&((1<<64)-1)) for i in range(words))
    with tempfile.TemporaryDirectory(prefix='cryptoqubo-mixed-join-') as work:
        executable=Path(work)/'mixed_tangent_join.exe'
        src=Path(__file__).with_name('mixed_tangent_join.cpp')
        subprocess.run(['g++','-std=c++17','-O3','-o',str(executable),str(src)],
                       check=True,timeout=16,capture_output=True)
        remaining=max(1,int(seconds-(time.monotonic()-start)))
        lines=[f'{n} {len(keys)} {len(groups)} {len(compatible)} {labels[base]} '
               f'{remaining} {words} {maximum_cells} {int(alternate_hub is not None)} {skip}',
               data(t),*map(data,core_codes)]
        for a in groups_sorted:
            lines.append(str(len(groups[a])))
            for i,v in groups[a]:lines.append(f'{i} {data(v)}')
        lines.extend(f'{labels[a]} {labels[b]}' for a,b in compatible)
        child=subprocess.run([str(executable)],input='\n'.join(lines)+'\n',text=True,
                             check=True,timeout=remaining+5,capture_output=True)
    evidence=child.stdout.splitlines()
    marker,status,phase,work,*selected=evidence[-1].split()
    if marker!='RESULT':raise ValueError('unrecognized native join protocol')
    info.update(phase=phase,iterations=int(work),native_completed_phases=evidence[:-1],
        five_scope_complete=any(x.startswith('COMPLETE five ') for x in evidence),
        seven_pure_scope_complete=status=='complete' and phase=='pure_seven',
        two_hub_scope_complete=status=='complete' and phase=='two_hub_3_plus_4',
        quartets_skipped=skip,
        six_scope_complete=status=='complete' and phase=='six',status=f'native_{status}')
    if status!='match':return None,info
    ids=[int(i) for i in selected]
    outside=sum(i>=n for i in ids)
    scope=(outside<=4 and len(ids)-outside<=3) if alternate_hub is not None else (
        outside==0 if pure else 1<=outside<=2)
    if (not 1<=len(ids)<=maximum_cells or len(set(ids))!=len(ids)
            or not all(0<=i<len(keys) for i in ids) or not scope):
        raise ValueError('invalid native result selection')
    # A literal triangle common to two distinct banks may cancel.
    selected=set()
    for i in ids:selected.symmetric_difference_update((keys[i],))
    cells=tuple(sorted(selected))
    carry=graph['carries']
    for c in cells:carry^=cell_column(c,graph['ordinary'])
    if graph['span'].reduce(carry)[0]:raise ValueError('native mixed identity failed exact packed replay')
    return cells,info


def recognize(graph, hub, *, seconds=55, maximum_hub_triples=3400000, maximum_outer_pairs=7000000):
    """Exhaustively test 5 then 6 cells (1 or 2 outside), subject to time/RAM."""
    if not 1<=seconds<=92 or not 1<=maximum_hub_triples<=3400000 or not 1<=maximum_outer_pairs<=7000000:
        raise ValueError('finite mixed hub limits required')
    deadline=time.monotonic()+seconds
    keys,core,groups,base,t,H=_prepare(graph,hub)
    n=len(core)
    homogeneous=groups[base]
    # A pair of external cells must have quotient XOR equal to base.
    compatible=[(a,a^base) for a in sorted(groups) if a<=a^base and a^base in groups]
    size=sum((len(groups[a])*(len(groups[a])-1)//2 if a==b else len(groups[a])*len(groups[b]))
             for a,b in compatible)
    info=dict(hub=hub,hub_signatures=n,external_signatures=len(keys)-n,
        external_quotient_classes=len(groups),eligible_external_singles=len(homogeneous),
        eligible_external_pairs=size,target_in_hub_linear_span=not bool(base),
        phases=[],five_scope_complete=False,six_scope_complete=False)
    if n*(n-1)*(n-2)//6>maximum_hub_triples:
        return None,dict(info,status='hub_triple_allocation_guard')

    def outside():
        for a,b in compatible:
            X,Y=groups[a],groups[b]
            if a==b:yield from _raw_pairs(X)
            else:
                for i,x in X:
                    for j,y in Y:yield i,j,x^y

    def done(cells,status):
        if cells is not None:
            if len(cells)>6 or len(set(cells))!=len(cells):raise AssertionError('invalid mixed cover')
            # Verify in the original, uncompressed care chart.
            combo=graph['carries']
            for i in cells:combo^=cell_column(keys[i],graph['ordinary'])
            if graph['span'].reduce(combo)[0]:raise AssertionError('mixed carry did not replay')
        return None if cells is None else tuple(keys[i] for i in cells),dict(info,status=status)

    def timed(k):
        return (k&16383)==0 and time.monotonic()>=deadline

    # H coordinates use provenance masks into the original hub bank;
    # independently map each, including dependent hub columns.
    codes=[H.reduce(v)[1] for v in core]
    single = {0:0,**{x:1<<i for i,x in enumerate(codes)}}
    pair={}
    triples={}
    for i,j in combinations(range(n),2):
        v=codes[i]^codes[j]
        pair.setdefault(v,(i,j))
    for idx,(i,j,k) in enumerate(combinations(range(n),3)):
        if timed(idx):return done(None,'deadline_building_hub_triples')
        v=codes[i]^codes[j]^codes[k]
        triples.setdefault(v,(i,j,k))
    info.update(hub_pair_keys=len(pair),hub_triple_keys=len(triples))
    for i,x in homogeneous:
        need=t^x
        chosen=single.get(need)
        if chosen is not None:
            return done([i,*[k for k in range(n) if chosen>>k&1]],'mixed_hub_match')
        picked=pair.get(need,triples.get(need))
        if picked is not None:
            return done((i,*picked),'mixed_hub_match')
    tested=0
    for i,j,v in outside():
        tested+=1
        if timed(tested):return done(None,'deadline_two_external_at_most_five')
        need=v^t
        chosen=single.get(need)
        if chosen is not None:
            info['phases'].append(dict(name='two_external_at_most_five',tested=tested))
            return done([i,j,*[k for k in range(n) if chosen>>k&1]],'mixed_hub_match')
        picked=pair.get(need,triples.get(need))
        if picked is not None:
            info['phases'].append(dict(name='two_external_at_most_five',tested=tested))
            return done((i,j,*picked),'mixed_hub_match')
    info['phases'].append(dict(name='two_external_at_most_five',tested=tested,complete=True))

    for cap,lookup in ((5,pair),(6,triples)):
        tested=0
        for i,x in homogeneous:
            need=t^x
            for v,(a,b) in pair.items():
                tested+=1
                if timed(tested):return done(None,f'deadline_one_external_at_most_{cap}')
                found=lookup.get(need^v)
                if found is not None:
                    info['phases'].append(dict(name=f'one_external_at_most_{cap}',tested=tested))
                    return done((i,*sorted({a,b}.symmetric_difference(found))),'mixed_hub_match')
        info['phases'].append(dict(name=f'one_external_at_most_{cap}',tested=tested,complete=True))
        if cap==5:info['five_scope_complete']=True
    if size>maximum_outer_pairs:return done(None,'external_pair_allocation_guard')
    del triples
    goals={}
    for nth,(i,j,v) in enumerate(outside()):
        if timed(nth):return done(None,'deadline_external_pair_table')
        goals.setdefault(v^t,(i,j))
    info['external_pair_keys']=len(goals)
    tested=0
    for i,a in enumerate(codes):
        for j in range(i+1,n):
            v=a^codes[j]
            for k in range(j+1,n):
                z=v^codes[k]
                if time.monotonic()>=deadline:
                    info['phases'].append(dict(name='two_external_six',tested=tested))
                    return done(None,'deadline_two_external_six')
                for l in range(k+1,n):
                    tested+=1
                    match=goals.get(z^codes[l])
                    if match is not None:
                        info['phases'].append(dict(name='two_external_six',tested=tested))
                        return done((i,j,k,l,*match),'mixed_hub_match')
    info['phases'].append(dict(name='two_external_six',tested=tested,complete=True))
    info['six_scope_complete']=True
    return done(None,'complete_scoped_mixed_hub_no_match')
