"""Resynthesize next-width carry windows using inherited real Boolean roots.

The root pool is constructive:transport previously certified roots,keep
existing coordinates,and expose each known majority cell's integer
remainder sum(inputs)-2output. No exponential root census is required.
All functions are independently replayed Boolean on actual current care.
"""
from pathlib import Path
from itertools import combinations
import argparse,hashlib,json,sys,time
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT)not in sys.path:sys.path.insert(0,str(ROOT))
from compiler.affine_root_qubo import affine_count_gate_penalty
from compiler.integer_gate_roots import compose_gate_roots
from scripts.profile_composed_next_carry import run as prepare,composed_base_identity
from scripts.probe_promoted_orbit_carry_cells import promoted_geometry
from scripts.decompose_verified_root_cells import inverse_expressions
from scripts.prepare_hybrid_projected_carry import substitute_form
from scripts.verify_collective_release_rechart import verify_record
from scripts.polish_streaming_fixed_leaf import atomic_json
from sat_qubo.dyadic_decoder_gauge import verify_common_half,balance_promoted_top_phase
from sat_qubo.modular_qubo import qubo_energy


def run(reference,old_reference,geometry,census,parent_carry,parent_proof,carry,output,*,seconds=80,full_gate_root_closure=False):
    if not 10<=seconds<=120:raise ValueError('bounded10..120second root-window search required')
    started=time.monotonic();deadline=started+seconds
    profile=prepare(reference,parent_carry,parent_proof,output.with_suffix('.preflight.json'))
    base=profile['source_base'];g=promoted_geometry(base);inputs=len(g['columns']);n=base['width']
    current=json.loads(reference.read_text());old=json.loads(old_reference.read_text());chart=json.loads(geometry.read_text())
    roots=json.loads(census.read_text());parent=json.loads(parent_carry.read_text());prior=json.loads(carry.read_text())
    if(roots['reference_sha256']!=hashlib.sha256(old_reference.read_bytes()).hexdigest()or roots['case']!=old['case']
            or chart['source_case']!=old['case']or prior['parent_proof_sha256']!=hashlib.sha256(parent_proof.read_bytes()).hexdigest()
            or prior['status']!='verified_finite_composed_carry_identity_REQUIRES_compilation'
            or composed_base_identity(prior['parent_base'])!=composed_base_identity(base)or inputs!=33):
        raise ValueError('matching verified finite parent,root transport,and completed actual carry required')
    matches=[r for r in chart['cases']if r['case']==current['case']]
    if len(matches)!=1:raise ValueError('unique reviewed native root transport required')
    chosen=matches[0];raw=chosen['pre_gauge_record'];derivation=raw['derivations'][0]
    verify_record(old['case'],derivation['forms'],raw)
    verify_common_half(raw['case'],chosen['case'],chosen['common_half_gauge_phase'])
    inverse=inverse_expressions(25,derivation)
    transported=[substitute_form(form,inverse)for form in roots['root_functions']]
    forms=[(c,(*row,*([0]*(inputs-25))))for c,row in transported]
    literal=lambda i:(0,tuple(int(j==i)for j in range(inputs)))
    forms.extend(literal(i)for i in range(inputs))
    if n!=26+len(parent['cells']):raise ValueError('parent state/gate count differs')
    # Every parent's root penalty being zero makes its integral argument a
    # new Boolean root. This is a constructive recurrence for the ROOT POOL,
    # not a theorem bounding the number of carry gates.
    for j,cell in enumerate(parent['cells']):
        c=sum(v[0]for v in cell['forms']);row=[0]*inputs
        for _,values in cell['forms']:
            for i,a in enumerate(values):row[i]+=a
        row[26+j]-=2;forms.append((c,tuple(row)))
        if full_gate_root_closure:forms.extend(compose_gate_roots(cell['kind'],cell['forms'],26+j,inputs))
    pool={};allones=(1<<len(g['words']))-1
    for c,row in forms:
        support=tuple((i,a)for i,a in enumerate(row)if a)
        values=[c+sum(a*(w>>i&1)for i,a in support)for w in g['words']]
        if any(v not in(0,1)for v in values):raise ValueError('inherited/remainder root not Boolean on actual new parent care')
        value=sum(v<<i for i,v in enumerate(values));form=(c,row)
        if value in(0,allones):continue
        if allones^value<value:value^=allones;form=(1-c,tuple(-a for a in row))
        quality=lambda f:sum(abs(v)for v in(f[0],*f[1]))
        if value not in pool or quality(form)<quality(pool[value]):pool[value]=form
    items=sorted(pool.items());R=len(items)
    if R>450:raise ValueError('finite450root pool guard exceeded')
    states=[]
    for cell in prior['cells']:
        cs=[g['columns'][i]for i in cell['inputs']]
        value=(cs[0]&cs[1])if cell['kind']=='and'else((cs[0]&cs[1])^(cs[0]&cs[2])^(cs[1]&cs[2]))
        states.append(dict(kind=cell['kind'],forms=[literal(i)for i in cell['inputs']],column=value,coset=g['span'].reduce(value)[0]))
    target=g['span'].reduce(g['carry'])[0]
    def checked(cells):
        value=0
        for cell in cells:value^=cell['coset']
        if value!=target:raise ValueError('root window lost exact complete carry quotient')
    checked(states);pairs={(a,b):g['span'].reduce(items[a][0]&items[b][0])[0]for a,b in combinations(range(R),2)}
    trace=[];examined=0
    for iteration in range(4):
        wanted={}
        for size in(2,3,4):
            for group in combinations(range(len(states)),size):
                value=0
                for i in group:value^=states[i]['coset']
                if value and(value not in wanted or len(group)>len(wanted[value])):wanted[value]=group
        matches=[];complete=True
        for indices,value in pairs.items():
            if value in wanted:matches.append((wanted[value],indices,'and',value))
        for a,b,c in combinations(range(R),3):
            examined+=1
            if examined%8192==0 and time.monotonic()>=deadline:complete=False;break
            value=pairs[a,b]^pairs[a,c]^pairs[b,c]
            if value in wanted:matches.append((wanted[value],(a,b,c),'majority',value))
        trace.append(dict(iteration=iteration,outputs=len(states),matches=len(matches),complete_root_AND2_Maj3_scan=complete,seconds=time.monotonic()-started))
        if not matches:break
        group,indices,kind,value=min(matches,key=lambda v:(-len(v[0]),sum(abs(a)for i in v[1]for a in(items[i][1][0],*items[i][1][1])),v[1]))
        cs=[items[i][0]for i in indices]
        col=(cs[0]&cs[1])if kind=='and'else((cs[0]&cs[1])^(cs[0]&cs[2])^(cs[1]&cs[2]))
        states=[s for i,s in enumerate(states)if i not in group]+[dict(kind=kind,forms=[items[i][1]for i in indices],column=col,coset=value)]
        checked(states)
        if not complete:break
    k=len(states);width=inputs+k;parity=0;q=[0]*(width*(width+1)//2+1)
    for j,state in enumerate(states):
        parity^=state['column'];term=affine_count_gate_penalty(state['forms'],inputs+j,width);q=[a+b for a,b in zip(q,term)]
    rem,mask=g['span'].reduce(g['carry']^parity)
    if rem:raise ValueError('new root circuit lost exact arithmetic carry')
    for j,w in enumerate(g['words']):
        bits=[w>>i&1 for i in range(inputs)]+[s['column']>>j&1 for s in states]
        if qubo_energy(q,bits):raise ValueError('root circuit lost actual required care zero')
    phase=tuple(mask>>i&1 for i in range(inputs+1));accounting=balance_promoted_top_phase(base,phase,k)
    report=dict(format='cryptoqubo.composed-next-root-window-carry.v1',status='verified_composed_root_carry_REQUIRES_compilation',
        reference_sha256=hashlib.sha256(reference.read_bytes()).hexdigest(),parent_carry_sha256=hashlib.sha256(parent_carry.read_bytes()).hexdigest(),
        parent_proof_sha256=hashlib.sha256(parent_proof.read_bytes()).hexdigest(),carry_sha256=hashlib.sha256(carry.read_bytes()).hexdigest(),
        parent_base=base,inherited_plus_literal_plus_remainder_roots=R,initial_outputs=len(prior['cells']),outputs=k,
        complete_small_cell_root_closure_used=full_gate_root_closure,
        trace=trace,root_majority_triples_examined=examined,balanced_port_accounting=accounting,
        cells=[dict(kind=s['kind'],forms=s['forms'])for s in states],
        cell_record=dict(input_axes=tuple(range(inputs)),outputs=k,affine_phase=phase,integer_cell=dict(coefficients=q),
            nonnegative_affine_root_sum=[dict(kind=s['kind'],forms=s['forms'])for s in states],balance_top_phase=True,
            parity_by_live_pattern=tuple((w,parity>>i&1)for i,w in enumerate(g['words']))),
        root_pool_constructive_but_gate_count_growth_NOT_bounded=True,
        public_catalog_mutated=False,uniform_linear_compiler_proved=False,seconds=time.monotonic()-started)
    atomic_json(output,report);print({k:report[k]for k in('status','inherited_plus_literal_plus_remainder_roots','initial_outputs','outputs','seconds')},flush=True)
    return report


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for name in('reference','old-reference','geometry','census','parent-carry','parent-proof','carry','output'):p.add_argument('--'+name,type=Path,required=True)
    p.add_argument('--seconds',type=float,default=80);p.add_argument('--full-gate-root-closure',action='store_true');a=p.parse_args()
    run(a.reference,a.old_reference,a.geometry,a.census,a.parent_carry,a.parent_proof,a.carry,a.output,seconds=a.seconds,
        full_gate_root_closure=a.full_gate_root_closure)
