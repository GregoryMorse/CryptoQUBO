"""Joint zero-cost high-orbit radix lifts and small carry-gate synthesis.

For M>=128,H=M/8, change R+=H*phi,L-=H*phi, with phi an integer
affine function of existing core bits. Q is unchanged and the three free
high axes permute within each inverse-pair orbit. Modulo old affine truth
columns, the NEXT carry changes by D*(phi mod2), D=((X-Y)/8)mod2.
All identities and all actual unit orbits are checked, never inferred from
metadata. Shared-port odd/even high-lift choices enter the GF2 quotient
jointly. Odd left-only H-multiples can migrate sides at equal parent cost;
for those chosen axes omit the corresponding affine phase column so their
child L port stays absent. This is a finite constructor grammar,not a
uniform bound or global radix/variable optimality claim.
"""
from copy import deepcopy
from itertools import combinations
from pathlib import Path
import argparse
import json
import sys
import time
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:sys.path.insert(0,str(ROOT))
from scripts.derive_dyadic_quadratic_gate_lift import BinarySpan,_column
from scripts.probe_promoted_orbit_parent_band import audited_active_core
from scripts.probe_promoted_orbit_carry_cells import promoted_geometry,direct_gate_bank,small_gate_sum,gate_coefficients
from scripts.compile_conditional_promoted_carry import compile_record
from scripts.polish_streaming_fixed_leaf import atomic_json
from scripts.bounded_xor_four_sum import four_xor
from scripts.search_promoted_star_carry import star_search


def shared_odd_choices(base):
    m=base['modulus'];H=m//8;choices={}
    for i,(l,r) in enumerate(zip(base['left_weights'],base['right_weights'])):
        if l and r:
            allowed=tuple(t for t in (1,3,5,7) if (l-H*t)%m and (r+H*t)%m)
            if not allowed:raise ValueError('no support-preserving odd high lift on a shared port')
            choices[i]=allowed
    return choices


def parent_rechart(source,base,shifts):
    m=base['modulus'];H=m//8;new=deepcopy(source)
    # Drop old decoder-dependent claims;the actual polynomial is unchanged.
    for key in ('verification','metrics','COPY_quality','symbolic_unit_audit'):
        new.pop(key,None)
    left=list(source['left_weights']);right=list(source['right_weights'])
    for i,t in shifts.items():
        if type(i) is not int or not 0<=i<base['width'] or type(t) is not int or not 0<=t<8:
            raise ValueError('literal bounded core-coordinate high shifts required')
        axis=base['active_source_axes'][i];left[axis]=(left[axis]-H*t)%m;right[axis]=(right[axis]+H*t)%m
        if not left[axis] and not right[axis]:raise ValueError('high lift created a hidden auxiliary')
    new['left_weights']=tuple(left);new['right_weights']=tuple(right)
    changed=dict(base,left_weights=tuple(left[i] for i in base['active_source_axes']),
        right_weights=tuple(right[i] for i in base['active_source_axes']))
    changed['parent']=dict(base['parent'],source=new)
    oldports=sum(bool(v) for v in (*base['left_weights'],*base['right_weights']))
    newports=sum(bool(v) for v in (*changed['left_weights'],*changed['right_weights']))
    if oldports!=newports:raise ValueError('the proposed zero-cost parent gauge changes physical ports')
    covered=set()
    for word in base['selected']:
        x=changed['left_offset']+sum(v*(word>>i&1) for i,v in enumerate(changed['left_weights']))
        y=changed['right_offset']+sum(v*(word>>i&1) for i,v in enumerate(changed['right_weights']))
        for t in range(8):
            pair=((x-H*t)%m,(y+H*t)%m)
            if pair[0]*pair[1]%m!=1:raise ValueError('high-lift zero is not an inverse pair')
            covered.add(pair)
    if covered!={(a,pow(a,-1,m)) for a in range(1,m,2)}:raise ValueError('high-lift orbit loses unit coverage')
    new['carry_aware_high_lift']=dict(core_shifts=sorted(shifts.items()),unit_pairs=len(covered),
        QUBO_coefficientwise_unchanged=True,parent_physical_port_count_unchanged=True)
    return new,changed


def gauge_geometry(base):
    g=promoted_geometry(base);m=base['modulus'];n=base['width']
    if m<128:raise ValueError('this next-carry formula requires M>=128')
    values=[]
    for w in g['words']:
        old=w&((1<<n)-1)
        x=base['left_offset']+sum(v*(old>>i&1) for i,v in enumerate(base['left_weights']))
        y=base['right_offset']+sum(v*(old>>i&1) for i,v in enumerate(base['right_weights']))
        if (x-y)%8:raise ValueError('parent zero lacks the inverse mod8 identity')
        values.append(((x-y)//8)&1)
    D=_column(values);shared=shared_odd_choices(base)
    migrations=tuple(i for i,(l,r) in enumerate(zip(base['left_weights'],base['right_weights'])) if l and not r and l%(m//8)==0 and (l//(m//8))%2)
    return g,D,shared,migrations


def check_shift_identity(source,base,g,D,shifts):
    new,changed=parent_rechart(source,base,shifts);after=promoted_geometry(changed)
    ell=0
    for i,t in shifts.items():
        if t&1:ell^=g['columns'][i]
    remainder,phase=g['span'].reduce(after['carry']^g['carry']^(D&ell))
    if remainder:raise ValueError('exact next-carry high-lift identity failed')
    if after['words']!=g['words'] or after['columns']!=g['columns']:raise ValueError('gauge changed actual physical zero chart')
    return new,changed,after,phase


def profile(source,*,include_migrations=True):
    base=audited_active_core(source);g,D,shared,migrations=gauge_geometry(base);checks=[]
    for i,allowed in shared.items():
        for t in allowed:
            _,_,_,phase=check_shift_identity(source,base,g,D,{i:t});checks.append(dict(axis=i,shift=t,affine_wrap_phase=phase))
    if include_migrations:
        for i in migrations:
            t=base['left_weights'][i]//(base['modulus']//8)
            _,_,_,phase=check_shift_identity(source,base,g,D,{i:t});checks.append(dict(axis=i,shift=t,migration=True,affine_wrap_phase=phase))
    coefficientwise=(base['left_offset']-base['right_offset'])%8==0 and all((l-r)%8==0 for l,r in zip(base['left_weights'],base['right_weights']))
    affine_remainder,affine_mask=g['span'].reduce(D)
    if coefficientwise:
        proposed=((base['left_offset']-base['right_offset'])//8)&1
        value=((1<<len(g['words']))-1) if proposed else 0
        for i,(l,r) in enumerate(zip(base['left_weights'],base['right_weights'])):
            if ((l-r)//8)&1:value^=g['columns'][i]
        if value!=D:raise ValueError('coefficientwise D formula failed')
    return base,g,D,shared,migrations,dict(parent_modulus=base['modulus'],care_rows=len(g['words']),
        shared_odd_shift_axes=tuple(shared),zero_cost_odd_migration_axes=migrations,
        D_coefficientwise_affine=coefficientwise,D_affine_on_actual_parent_domain=not bool(affine_remainder),
        D_affine_mask=(affine_mask if not affine_remainder else None),
        all_single_shift_identities_and_unit_orbits_verified=checks,
        source_active_cube_audit=base['independent_active_cube_audit'])


def run(source,output,*,seconds=40,maximum_cells=4,include_migrations=False,profile_only=False,strategy='direct'):
    if not 1<=seconds<=120 or maximum_cells not in (1,2,3,4) or strategy not in ('direct','bucketed','star'):raise ValueError('bounded high-lift/gate grammar required')
    start=time.monotonic();deadline=start+seconds;base,g,D,shared,migrations,info=profile(source,include_migrations=include_migrations)
    report=dict(format='cryptoqubo.carry-aware-high-lift-search.v1',source=source,profile=info,
        status='verified_high_lift_profile' if profile_only else 'running',regimes=[],strategy=strategy,
        public_catalog_mutated=False,uniform_linear_compiler_proved=False)
    if not profile_only:
        choices=migrations if include_migrations else ()
        if len(choices)>8:raise ValueError('finite migration subset cap exceeded')
        for bits in range(1<<len(choices)):
            if time.monotonic()>=deadline:report['status']='deadline_partial_gauge_grammar';break
            chosen=tuple(i for j,i in enumerate(choices) if bits>>j&1)
            # Force odd migration terms;omit their affine columns, enforcing
            # zero child-L phase on these now-right-only digits.
            columns=[(1<<len(g['words']))-1];labels=[('affine',0)]
            for i,c in enumerate(g['columns']):
                if i not in chosen:columns.append(c);labels.append(('affine',i+1))
            for i in shared:columns.append(D&g['columns'][i]);labels.append(('gauge',i))
            target=g['carry']
            for i in chosen:target^=D&g['columns'][i]
            span=BinarySpan(tuple(columns));residual=span.reduce(target)[0]
            bank,physical=direct_gate_bank(g['columns'],span)
            if strategy=='star':
                if maximum_cells!=4:raise ValueError('finite four-star strategy required')
                cells=None;selectors=[]
                for selector in range(len(g['columns'])):
                    cells,d=star_search(g['columns'],span,residual,selector,deadline=deadline,maximum_gates=4)
                    selectors.append(dict(selector=selector,**d))
                    if cells is not None:break
                decision=dict(status='star_match' if cells is not None else 'complete_four_star_no_match',selectors=selectors)
            elif strategy=='bucketed':
                cells,decision=small_gate_sum(residual,bank,maximum_cells=min(3,maximum_cells),deadline=deadline)
                if cells is None and maximum_cells==4 and not decision['status'].startswith('deadline'):
                    items=list(bank.items());answer,decision=four_xor(tuple(v for v,c in items),residual,maximum_pairs=1000000,deadline=deadline)
                    if answer is not None:cells=[items[j][1] for j in answer]
            else:cells,decision=small_gate_sum(residual,bank,maximum_cells=maximum_cells,deadline=deadline)
            regime=dict(migrations=chosen,physical_gates=physical,gauge_quotient_gates=len(bank),decision=decision)
            report['regimes'].append(regime)
            if cells is None and (decision['status'].startswith('deadline') or decision['status']=='pair_memory_guard'):
                report['status']=decision['status']+'_partial_gauge_grammar';break
            if cells is not None:
                parity=0
                for cell in cells:parity^=cell.column
                rem,mask=span.reduce(target^parity)
                if rem:raise ValueError('joint radix/carry quotient match failed replay')
                shifts={i:base['left_weights'][i]//(base['modulus']//8) for i in chosen}
                for j,label in enumerate(labels):
                    if mask>>j&1 and label[0]=='gauge':shifts[label[1]]=shared[label[1]][0]
                new,changed,after,wrap=check_shift_identity(source,base,g,D,shifts)
                rem,affine=after['span'].reduce(after['carry']^parity)
                if rem:raise ValueError('recovered concrete radices do not realize the joint match')
                if any((affine>>(i+1))&1 for i in chosen):raise ValueError('migration incurs an uncounted child COPY port')
                k=len(cells);inputs=base['width']+1;width=inputs+k;q=[0]*(width*(width+1)//2+1)
                for j,c in enumerate(cells):q=[int(a+b) for a,b in zip(q,gate_coefficients(c,inputs+j,width))]
                record=dict(source=new,input_axes=tuple(range(inputs)),outputs=k,integer_cell=dict(coefficients=q),
                    parity_by_live_pattern=tuple((w,int(parity>>r&1)) for r,w in enumerate(g['words'])),
                    nonnegative_gate_sum=[dict(kind=c.kind,inputs=c.inputs) for c in cells])
                report.update(status='exact_joint_gauge_carry_identity',cell=record,
                    cells=record['nonnegative_gate_sum'],selected_high_lifts=sorted(shifts.items()),
                    forced_migrations=chosen,new_output_states=k)
                if k and base['modulus']<=4096:
                    built=compile_record(record,exact_local_minimum=True)
                    report.update(status='verified_joint_gauge_leaf',compiled=built)
                break
        else:report['status']='complete_finite_high_lift_gate_grammar_no_match'
    report['seconds']=time.monotonic()-start;atomic_json(output,report)
    print({k:report.get(k) for k in ('status','new_output_states','selected_high_lifts','seconds')},flush=True)
    return report


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--source',type=Path,required=True)
    p.add_argument('--output',type=Path,required=True);p.add_argument('--seconds',type=float,default=40)
    p.add_argument('--maximum-cells',type=int,default=4);p.add_argument('--include-migrations',action='store_true')
    p.add_argument('--profile-only',action='store_true');p.add_argument('--strategy',choices=('direct','bucketed','star'),default='direct')
    a=p.parse_args();data=json.loads(a.source.read_text())
    if 'sources' in data:raise ValueError('select one explicit parent,not an implicit bundle')
    if 'shared_leaf' in data:source=data['shared_leaf']
    elif 'source' in data and isinstance(data['source'],dict):source=data['source']
    elif 'cell' in data:source=data['cell']['source']
    else:source=data
    run(source,a.output,seconds=a.seconds,maximum_cells=a.maximum_cells,include_migrations=a.include_migrations,profile_only=a.profile_only,strategy=a.strategy)
