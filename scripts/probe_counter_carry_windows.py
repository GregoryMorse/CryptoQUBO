"""Test actual two-output counter replacements for3..6existing carry cells.

Only existing literal/root input coordinates are used. Counter input forms
are rechecked Boolean on all parent care; two outputs are fully counted.
This tests a finite small-window family, not arbitrary symmetric synthesis.
"""
from pathlib import Path
from itertools import combinations
import argparse,hashlib,json,sys,time
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT)not in sys.path:sys.path.insert(0,str(ROOT))
from compiler.affine_root_counter import binary_counter_columns,counter_penalty
from compiler.affine_root_qubo import affine_count_gate_penalty
from scripts.probe_promoted_orbit_parent_band import audited_active_core
from scripts.probe_promoted_orbit_carry_cells import promoted_geometry
from scripts.polish_streaming_fixed_leaf import atomic_json
from sat_qubo.dyadic_decoder_gauge import balance_promoted_top_phase
from sat_qubo.modular_qubo import qubo_energy


def prepare_counter_case(reference,carry,*,deadline=None):
    ref=json.loads(reference.read_text());old=json.loads(carry.read_text())
    if(old['reference_sha256']!=hashlib.sha256(reference.read_bytes()).hexdigest()
            or old['status']!='verified_finite_root_window_carry_NOT_compiled_leaf'):
        raise ValueError('matching verified current parent and real root-cell circuit required')
    base=audited_active_core(ref['shared_leaf'],deadline=deadline);g=promoted_geometry(base);n=len(g['columns'])
    root_forms=[(0,tuple(int(i==j)for i in range(n)))for j in range(n)]
    root_forms.extend((c,tuple(row))for cell in old['cells']for c,row in cell['forms'])
    roots={};allones=(1<<len(g['words']))-1
    for c,row in root_forms:
        values=[c+sum(a*(w>>i&1)for i,a in enumerate(row))for w in g['words']]
        if any(v not in(0,1)for v in values):raise ValueError('existing input form not Boolean on actual care')
        value=sum(v<<i for i,v in enumerate(values));form=(c,row)
        if allones^value<value:value^=allones;form=(1-c,tuple(-a for a in row))
        roots.setdefault(value,form)
    items=sorted(roots.items())
    if len(items)>34:raise ValueError('finite34existing-root counter input pool guard exceeded')
    columns=[]
    for cell in old['cells']:
        cs=[]
        for c,row in cell['forms']:
            cs.append(sum((c+sum(a*(w>>i&1)for i,a in enumerate(row)))<<j for j,w in enumerate(g['words'])))
        value=(cs[0]&cs[1])if cell['kind']=='and'else((cs[0]&cs[1])^(cs[0]&cs[2])^(cs[1]&cs[2]))
        columns.append(value)
    return ref,old,base,g,items,columns


def run(reference,carry,output,*,seconds=80):
    if not 10<=seconds<=120:raise ValueError('finite10..120second counter-window probe required')
    started=time.monotonic();deadline=started+seconds
    ref,old,base,g,items,columns=prepare_counter_case(reference,carry,deadline=deadline);n=len(g['columns'])
    wanted={}
    for size in range(3,len(columns)+1):
        for group in combinations(range(len(columns)),size):
            value=0
            for i in group:value^=columns[i]
            value=g['span'].reduce(value)[0]
            if value not in wanted or len(group)>len(wanted[value]):wanted[value]=group
    counts={};best=None;complete=True;matches=0
    for size in(4,5,6):
        counts[size]=0
        for indices in combinations(range(len(items)),size):
            counts[size]+=1
            if counts[size]%1024==0 and time.monotonic()>=deadline:complete=False;break
            a,b=binary_counter_columns(items[i][0]for i in indices)
            value=g['span'].reduce(a^b)[0]
            if value not in wanted:continue
            group=wanted[value];matches+=1
            quality=(-len(group),sum(abs(v)for i in indices for v in(items[i][1][0],*items[i][1][1])),indices)
            if best is None or quality<best[0]:best=(quality,group,indices,(a,b))
        if not complete:break
    report=dict(format='cryptoqubo.finite-two-output-counter-carry-window.v1',
        reference_sha256=hashlib.sha256(reference.read_bytes()).hexdigest(),carry_sha256=hashlib.sha256(carry.read_bytes()).hexdigest(),
        status='no_match_in_tested_counter_window_family_NOT_general_infeasibility',existing_input_roots=len(items),
        candidates_by_fanin=counts,complete_unphased4to6counter_scan_on_this_input_pool=complete,matches=matches,
        public_catalog_mutated=False,uniform_linear_compiler_proved=False)
    if best is not None:
        _,group,indices,out_columns=best;retained=[cell for i,cell in enumerate(old['cells'])if i not in group]
        k=len(retained)+2;width=n+k;q=[0]*(width*(width+1)//2+1);parity=0
        for j,cell in enumerate(retained):
            term=affine_count_gate_penalty(cell['forms'],n+j,width);q=[a+b for a,b in zip(q,term)]
        for i,col in enumerate(columns):
            if i not in group:parity^=col
        forms=[items[i][1]for i in indices];term=counter_penalty(forms,(width-2,width-1),width)
        q=[a+b for a,b in zip(q,term)];parity^=out_columns[0]^out_columns[1]
        rem,mask=g['span'].reduce(g['carry']^parity)
        if rem:raise ValueError('counter replacement lost exact full care arithmetic carry')
        for j,w in enumerate(g['words']):
            bits=[w>>i&1 for i in range(n)]+[col>>j&1 for i,col in enumerate(columns)if i not in group]+[col>>j&1 for col in out_columns]
            if qubo_energy(q,bits):raise ValueError('counter sum lost an actual care zero')
        phase=tuple(mask>>i&1 for i in range(n+1))
        report.update(status='verified_two_output_counter_carry_identity_REQUIRES_compilation',old_outputs=len(columns),new_outputs=k,
            replaced_gate_indices=group,counter_input_forms=forms,retained_cells=retained,
            balanced_port_accounting=balance_promoted_top_phase(base,phase,k),
            integer_cell=dict(coefficients=q),affine_phase=phase,
            parity_by_live_pattern=tuple((w,parity>>i&1)for i,w in enumerate(g['words'])))
    report['seconds']=time.monotonic()-started;atomic_json(output,report)
    print({k:report.get(k)for k in('status','new_outputs','matches','candidates_by_fanin','seconds')},flush=True)
    return report


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for name in('reference','carry','output'):p.add_argument('--'+name,type=Path,required=True)
    p.add_argument('--seconds',type=float,default=80);a=p.parse_args();run(a.reference,a.carry,a.output,seconds=a.seconds)
