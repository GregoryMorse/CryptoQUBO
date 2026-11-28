"""Rewrite 2/3 existing carry gates into one real integer-affine-root cell.

The parent care domain supplies free Boolean integer-affine coordinates.
Every new gate is implemented by t(t-1)/2 with integral t, hence globally
nonnegative even off care. Full care arithmetic and polynomial coefficients
are replayed. A finite window search is not a global minimum or recurrence.
"""
from pathlib import Path
from itertools import combinations
import argparse,hashlib,json,sys,time
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT)not in sys.path:sys.path.insert(0,str(ROOT))
from compiler.affine_root_qubo import affine_count_gate_penalty
from scripts.decompose_verified_root_cells import inverse_expressions
from scripts.prepare_hybrid_projected_carry import substitute_form
from scripts.verify_collective_release_rechart import verify_record
from scripts.probe_promoted_orbit_parent_band import audited_active_core
from scripts.probe_promoted_orbit_carry_cells import promoted_geometry
from scripts.polish_streaming_fixed_leaf import atomic_json
from sat_qubo.dyadic_decoder_gauge import verify_common_half,balance_promoted_top_phase
from sat_qubo.modular_qubo import qubo_energy


def run(reference,old_reference,geometry,census,carry,output,*,seconds=80):
    if not 10<=seconds<=120:raise ValueError('bounded finite window budget required')
    started=time.monotonic();deadline=started+seconds
    ref=json.loads(reference.read_text());old=json.loads(old_reference.read_text());chart=json.loads(geometry.read_text())
    roots=json.loads(census.read_text());prior=json.loads(carry.read_text());n=ref['case']['width'];inputs=n+1
    oldhash=hashlib.sha256(old_reference.read_bytes()).hexdigest()
    if(roots['reference_sha256']!=oldhash or roots['case']!=old['case']
            or prior['reference_sha256']!=hashlib.sha256(reference.read_bytes()).hexdigest()
            or chart['source_case']!=old['case']or n!=25 or ref['case']['modulus']!=8192):
        raise ValueError('matching fixed current/old parent,root census,and real carry required')
    matches=[r for r in chart['cases']if r['case']==ref['case']]
    if len(matches)!=1:raise ValueError('unique reviewed affine/gauge transport required')
    current=matches[0];raw=current['pre_gauge_record'];derivation=raw['derivations'][0]
    verify_record(old['case'],derivation['forms'],raw)
    verify_common_half(raw['case'],current['case'],current['common_half_gauge_phase'])
    inverse=inverse_expressions(n,derivation)
    extended=tuple((c,(*row,0))for c,row in inverse)+((0,(*([0]*n),1)),)
    base=audited_active_core(ref['shared_leaf'],deadline=deadline);g=promoted_geometry(base)
    allones=(1<<len(g['words']))-1;by_value={}
    literal=lambda axis:(0,tuple(int(i==axis)for i in range(inputs)))
    forms=[substitute_form((c,(*row,0)),extended)for c,row in roots['root_functions']]
    forms.extend(literal(i)for i in range(inputs))
    for form in forms:
        c,row=form;values=[c+sum(a*(w>>i&1)for i,a in enumerate(row))for w in g['words']]
        if any(v not in(0,1)for v in values):raise ValueError('root input not Boolean on actual parent care')
        value=sum(v<<i for i,v in enumerate(values))
        if value in(0,allones):continue
        other=(1-c,tuple(-a for a in row))
        if allones^value<value:value^=allones;form=other
        score=lambda f:sum(abs(v)for v in(f[0],*f[1]))
        if value not in by_value or score(form)<score(by_value[value]):by_value[value]=form
    items=sorted(by_value.items());R=len(items)
    if R>450:raise ValueError('finite450-root memory/work guard exceeded')
    states=[];target=g['span'].reduce(g['carry'])[0]
    for cell in prior['cells']:
        columns=[g['columns'][i]for i in cell['inputs']]
        value=(columns[0]&columns[1])if cell['kind']=='and'else((columns[0]&columns[1])^(columns[0]&columns[2])^(columns[1]&columns[2]))
        states.append(dict(forms=[literal(i)for i in cell['inputs']],kind=cell['kind'],column=value,
            coset=g['span'].reduce(value)[0]))
    def check_states(cells):
        value=0
        for c in cells:value^=c['coset']
        if value!=target:raise ValueError('window rewrite lost complete exact carry quotient')
    check_states(states)
    report=dict(format='cryptoqubo.seeded-affine-root-window-rewriting.v1',status='searching',
        reference_sha256=hashlib.sha256(reference.read_bytes()).hexdigest(),
        carry_sha256=hashlib.sha256(carry.read_bytes()).hexdigest(),census_sha256=hashlib.sha256(census.read_bytes()).hexdigest(),
        actual_transferred_root_functions=R,initial_outputs=len(states),root_inputs_freshly_replayed_on_all_parent_care=True,
        trace=[],public_catalog_mutated=False,uniform_linear_compiler_proved=False)
    pairs={}
    for a,b in combinations(range(R),2):pairs[a,b]=g['span'].reduce(items[a][0]&items[b][0])[0]
    examined=0
    for iteration in range(3):
        wanted={}
        for size in(2,3):
            for group in combinations(range(len(states)),size):
                value=0
                for i in group:value^=states[i]['coset']
                if value:wanted.setdefault(value,group)
        matches=[];complete=True
        for(a,b),value in pairs.items():
            if value in wanted:matches.append((wanted[value],(a,b),'and',value))
        for a,b,c in combinations(range(R),3):
            examined+=1
            if examined%8192==0 and time.monotonic()>=deadline:complete=False;break
            value=pairs[a,b]^pairs[a,c]^pairs[b,c]
            if value in wanted:matches.append((wanted[value],(a,b,c),'majority',value))
        report['trace'].append(dict(iteration=iteration,outputs=len(states),matching_windows=len(matches),
            complete_all_transferred_root_AND2_Maj3_scan=complete,seconds=time.monotonic()-started))
        if not matches:break
        # Prefer the largest guaranteed gate saving,then the smaller root
        # coefficient mass. No arbitrary parity product is a candidate gate.
        group,indices,kind,value=min(matches,key=lambda m:(-len(m[0]),sum(abs(v)for i in m[1]for v in(items[i][1][0],*items[i][1][1])),m[1]))
        cols=[items[i][0]for i in indices]
        truth=(cols[0]&cols[1])if kind=='and'else((cols[0]&cols[1])^(cols[0]&cols[2])^(cols[1]&cols[2]))
        states=[s for i,s in enumerate(states)if i not in group]+[dict(forms=[items[i][1]for i in indices],kind=kind,column=truth,coset=value)]
        check_states(states)
        if not complete:break
    k=len(states);width=inputs+k;q=[0]*(width*(width+1)//2+1);parity=0
    for j,state in enumerate(states):
        term=affine_count_gate_penalty(state['forms'],inputs+j,width)
        q=[a+b for a,b in zip(q,term)];parity^=state['column']
    rem,mask=g['span'].reduce(g['carry']^parity)
    if rem:raise ValueError('root circuit failed final full carry truth identity')
    for j,w in enumerate(g['words']):
        bits=[w>>i&1 for i in range(inputs)]+[s['column']>>j&1 for s in states]
        if qubo_energy(q,bits):raise ValueError('root cell sum failed every required zero code')
    phase=tuple(mask>>i&1 for i in range(inputs+1));accounting=balance_promoted_top_phase(base,phase,k)
    report.update(status='verified_finite_root_window_carry_NOT_compiled_leaf',final_outputs=k,
        globally_nonnegative_by_explicit_integer_adjacent_root_sum=True,exact_full_care_energy_and_carry_checked=True,
        prospective_port_accounting=accounting,root_majority_triples_examined=examined,
        cells=[dict(kind=s['kind'],forms=s['forms'])for s in states],
        cell_record=dict(source=ref['shared_leaf'],input_axes=tuple(range(inputs)),outputs=k,affine_phase=phase,
            integer_cell=dict(coefficients=q),nonnegative_affine_root_sum=[dict(kind=s['kind'],forms=s['forms'])for s in states],
            balance_top_phase=True,parity_by_live_pattern=tuple((w,parity>>i&1)for i,w in enumerate(g['words']))),
        seconds=time.monotonic()-started)
    atomic_json(output,report);print({k:report[k]for k in('status','actual_transferred_root_functions','initial_outputs','final_outputs','seconds')},flush=True)
    return report


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for name in('reference','old-reference','geometry','census','carry','output'):p.add_argument('--'+name,type=Path,required=True)
    p.add_argument('--seconds',type=float,default=80);a=p.parse_args()
    run(a.reference,a.old_reference,a.geometry,a.census,a.carry,a.output,seconds=a.seconds)
