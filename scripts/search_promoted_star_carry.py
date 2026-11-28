"""Exact targeted five-majority-star carry search, not a uniform theorem.

The known short lifts have Maj(s,a,b)cells sharing one selector s. Restricting
to that evidence-backed family reduces a five-cell XOR search to2+3 meet-in-
the-middle over at most210pair choices,not all1771arbitrary gates. A global
quadratic-ANF span test runs first. No QUBO or all-width claim follows from
an identity until the separate exact conditional compiler accepts it.
"""
from itertools import combinations
from pathlib import Path
import argparse
import json
import sys
import time

ROOT=Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:sys.path.insert(0,str(ROOT))
from scripts.derive_dyadic_quadratic_gate_lift import BinarySpan,Signal
from scripts.probe_promoted_orbit_parent_band import audited_active_core
from scripts.probe_promoted_orbit_carry_cells import promoted_geometry,gate_coefficients
from scripts.synthesize_semantic_group_scalar_lift import read_parent_source
from scripts.scan_fractional_translation_parent_lifts import interpolation,translated_parent
from scripts.compile_conditional_promoted_carry import compile_record
from scripts.polish_streaming_fixed_leaf import atomic_json


def six_star_join(items,target,*,deadline,maximum_table_entries=1500000):
    """Exact three-plus-three join with a hard bounded hash table.

    Partition stored triple sums by integer hash,then stream their exact
    complements. Hash collisions only affect bucket occupancy,never equality.
    Every bucket must finish before a complete negative may be reported.
    """
    if type(maximum_table_entries)is not int or maximum_table_entries<2:
        raise ValueError('positive bounded triple-table budget required')
    n=len(items);count=n*(n-1)*(n-2)//6;buckets=1
    while count>buckets*max(1,maximum_table_entries//2):buckets*=2
    peak=0;tested=0
    for bucket in range(buckets):
        triples={}
        for index,(i,j,k)in enumerate(combinations(range(n),3)):
            tested+=1
            if index%8192==0 and time.monotonic()>=deadline:
                return None,dict(status='deadline_six_star_search',buckets=buckets,
                    completed_buckets=bucket,triple_table_peak=peak,triples_tested=tested)
            value=items[i][0]^items[j][0]^items[k][0]
            if hash(value)&(buckets-1)!=bucket:continue
            if value not in triples:
                if len(triples)>=maximum_table_entries:
                    return None,dict(status='resource_capped_six_star_search',buckets=buckets,
                        completed_buckets=bucket,triple_table_peak=len(triples),triples_tested=tested)
                triples[value]=(i,j,k)
        peak=max(peak,len(triples))
        for index,(i,j,k)in enumerate(combinations(range(n),3)):
            tested+=1
            if index%8192==0 and time.monotonic()>=deadline:
                return None,dict(status='deadline_six_star_search',buckets=buckets,
                    completed_buckets=bucket,triple_table_peak=peak,triples_tested=tested)
            other=triples.get(target^items[i][0]^items[j][0]^items[k][0])
            if other is not None and len(set((i,j,k,*other)))==6:
                return [items[t][1]for t in(i,j,k,*other)],dict(status='six_star_gates',
                    buckets=buckets,completed_buckets=bucket,triple_table_peak=peak,triples_tested=tested)
    return None,dict(status='complete_six_star_join_no_match',buckets=buckets,
        completed_buckets=buckets,triple_table_peak=peak,triples_tested=tested)


def star_search(columns,span,target,selector,*,deadline,maximum_gates=5):
    if maximum_gates not in (4,5,6):raise ValueError('finite four/five/six star search required')
    bank={}
    for a,b in combinations((i for i in range(len(columns)) if i!=selector),2):
        x,y,z=columns[selector],columns[a],columns[b]
        value=(x&y)|(x&z)|(y&z);r=span.reduce(value)[0]
        if r:bank.setdefault(r,Signal('majority-star',value,0,'majority',(selector,a,b),(0,0,0)))
    if BinarySpan(tuple(bank)).reduce(target)[0]:return None,dict(status='exact_outside_star_span',gates=len(bank))
    items=list(bank.items());pairs={}
    if target in bank:return [bank[target]],dict(status='one_star_gate',gates=len(bank))
    for i,(a,_) in enumerate(items):
        for j in range(i+1,len(items)):pairs.setdefault(a^items[j][0],(i,j))
    if target in pairs:return [items[i][1] for i in pairs[target]],dict(status='two_star_gates',gates=len(bank))
    for i,(a,g) in enumerate(items):
        pair=pairs.get(target^a)
        if pair is not None and i not in pair:return [g,*(items[j][1] for j in pair)],dict(status='three_star_gates',gates=len(bank))
    for a,ij in pairs.items():
        other=pairs.get(target^a)
        if other is not None and len(set((*ij,*other)))==4:
            return [items[i][1] for i in (*ij,*other)],dict(status='four_star_gates',gates=len(bank))
    if maximum_gates==4:
        return None,dict(status='complete_star_up_to_four_no_match',gates=len(bank))
    tested=0
    for i,j,k in combinations(range(len(items)),3):
        tested+=1
        if tested%8192==0 and time.monotonic()>=deadline:
            return None,dict(status='deadline_five_star_search',gates=len(bank),triples_tested=tested)
        pair=pairs.get(target^items[i][0]^items[j][0]^items[k][0])
        if pair is not None and len(set((i,j,k,*pair)))==5:
            return [items[t][1] for t in (i,j,k,*pair)],dict(status='five_star_gates',gates=len(bank),triples_tested=tested)
    if maximum_gates==6:
        cells,diagnostic=six_star_join(items,target,deadline=deadline)
        if cells or diagnostic['status']!='complete_six_star_join_no_match':
            return cells,dict(gates=len(bank),**diagnostic)
    return None,dict(status='complete_star_up_to_five_no_match' if maximum_gates==5 else 'complete_star_up_to_six_no_match',gates=len(bank),triples_tested=tested)


def run(source,output,*,seconds=60,C=0,maximum_gates=5,try_AND_first=False,selectors=None):
    start=time.monotonic();base=audited_active_core(source)
    if C:
        got=translated_parent(source,base,C,interpolation(base))
        if got is None:raise ValueError('translation not affine-representable')
        source,base,_=got
    g=promoted_geometry(base);target=g['span'].reduce(g['carry'])[0]
    quadratic=BinarySpan(tuple(g['span'].reduce(g['columns'][i]&g['columns'][j])[0]
        for i,j in combinations(range(len(g['columns'])),2)))
    chosen=tuple(range(len(g['columns'])))if selectors is None else tuple(selectors)
    if (not chosen or len(set(chosen))!=len(chosen)
            or any(type(i)is not int or not 0<=i<len(g['columns'])for i in chosen)):
        raise ValueError('nonempty distinct literal selector axes required')
    all_selectors=set(chosen)==set(range(len(g['columns'])))
    report=dict(format='cryptoqubo.promoted-five-star-carry.v1',source=source,C=C,
        parent_modulus=base['modulus'],modulus=g['modulus'],status='running',selectors=[],
        requested_selectors=chosen,all_selectors_requested=all_selectors,
        exact_quadratic_ANF_span_contains_carry=not bool(quadratic.reduce(target)[0]),
        public_catalog_mutated=False,uniform_linear_compiler_proved=False)
    if quadratic.reduce(target)[0]:report['status']='exact_outside_all_parallel_quadratic_gate_span'
    else:
        deadline=start+seconds
        families=([('AND2',-1)] if try_AND_first else [])+[('majority-star',s) for s in chosen]
        for family,selector in families:
            if family=='AND2':
                # Maj(0,a,b)=AND(a,b). The zero is a mathematical constant,
                # NOT a physical coordinate;convert back to an actualAND2.
                cells,diagnostic=star_search((0,*g['columns']),g['span'],target,0,deadline=deadline,maximum_gates=min(5,maximum_gates))
                if cells:cells=[Signal('direct-AND',c.column,0,'and',tuple(i-1 for i in c.inputs[1:]),(0,0)) for c in cells]
            else:cells,diagnostic=star_search(g['columns'],g['span'],target,selector,deadline=deadline,maximum_gates=maximum_gates)
            report['selectors'].append(dict(selector=selector,family=family,**diagnostic))
            if cells:
                report.update(status='exact_star_carry_identity',cells=[dict(kind=c.kind,inputs=c.inputs) for c in cells])
                parity=0
                for c in cells:parity^=c.column
                if g['span'].reduce(g['carry']^parity)[0]:raise ValueError('star identity failed exact quotient replay')
                inputs=len(g['columns']);k=len(cells);width=inputs+k;q=[0]*(width*(width+1)//2+1)
                for j,c in enumerate(cells):q=[int(a+b) for a,b in zip(q,gate_coefficients(c,inputs+j,width))]
                record=dict(source=source,input_axes=tuple(range(inputs)),outputs=k,integer_cell=dict(coefficients=q),
                    parity_by_live_pattern=tuple((w,int(parity>>i&1)) for i,w in enumerate(g['words'])),
                    nonnegative_gate_sum=report['cells'])
                report['cell']=record
                if k<=4 and base['modulus']<=4096:
                    report['compiled']=compile_record(record,exact_local_minimum=True);report['status']='verified_star_lift'
                else:report['status']='larger_star_identity_requires_extended_finite_compiler'
                break
            if diagnostic['status'].startswith(('deadline','resource_capped')):
                report['status']=diagnostic['status'];break
            atomic_json(output,report)
        else:report['status']=('complete_all_selectors'if all_selectors else 'complete_selected_selectors')+'_star_up_to_'+{4:'four',5:'five',6:'six'}[maximum_gates]+'_no_match'
    report.update(seconds=time.monotonic()-start,maximum_star_gates=maximum_gates,AND_first=try_AND_first);atomic_json(output,report)
    print({k:report.get(k) for k in ('status','exact_quadratic_ANF_span_contains_carry','cells','seconds')},flush=True)
    return report


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--source',type=Path,required=True)
    p.add_argument('--parent',type=int);p.add_argument('--C',type=int,default=0)
    p.add_argument('--output',type=Path,required=True);p.add_argument('--seconds',type=float,default=60)
    p.add_argument('--maximum-gates',type=int,choices=(4,5,6),default=5);p.add_argument('--try-AND-first',action='store_true')
    p.add_argument('--selectors',help='comma-separated literal selector axes;omitting selects all')
    a=p.parse_args();run(read_parent_source(a.source,a.parent),a.output,seconds=a.seconds,C=a.C,
        maximum_gates=a.maximum_gates,try_AND_first=a.try_AND_first,
        selectors=None if a.selectors is None else tuple(map(int,a.selectors.split(','))))
