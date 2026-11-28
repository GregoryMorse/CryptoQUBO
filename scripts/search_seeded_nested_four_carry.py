"""Targeted depth-two carry DAG: one seeded helper plus up to three gates.

The helper is selected from the known successful six-majority teacher, or
from an exact next-carry AND identity. Outer gates may reuse that helper.
Its nonlinear truth column is NOT made a free arithmetic phase: all outputs
retain their half-modulus radix weight. Literal gauges consuming a helper
have two distinct old-affine cosets and both are searched. Joint shared
high-orbit gauges are optional. A positive topology gets all8**k technology
literal choices scored cheaply before the exact counted constructor replay.
"""
from itertools import combinations,product
from pathlib import Path
import argparse
import json
import sys
import time
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:sys.path.insert(0,str(ROOT))
from scripts.derive_dyadic_quadratic_gate_lift import Signal,BinarySpan
from scripts.probe_promoted_orbit_parent_band import audited_active_core
from scripts.probe_promoted_orbit_carry_cells import promoted_geometry,direct_gate_bank,small_gate_sum
from scripts.search_carry_aware_high_lifts import profile,check_shift_identity
from scripts.compile_conditional_promoted_carry import compile_record,direct_literal_gate_polynomial
from scripts.polish_streaming_fixed_leaf import atomic_json
from sat_qubo.shared_inverse_leaf import restrict_coefficients


def gate_column(columns,kind,ports,phases,mask,output_phase=0):
    c=[columns[i]^(mask if p else 0) for i,p in zip(ports,phases)]
    value=c[0]&c[1] if kind=='and' else (c[0]&c[1])|(c[0]&c[2])|(c[1]&c[2])
    return value^(mask if output_phase else 0)


def outer_bank(columns,helper,span,oldbank):
    bank=dict(oldbank);n=len(columns)
    # mask is not used for complements below: use exact Boolean identities
    # Maj(h,!a,b)=Maj(h,a,b) XOR h XOR b, AND(h,!a)=h XOR h*a.
    def add(kind,ports,phases,value):
        rem=span.reduce(value)[0]
        if rem:bank.setdefault(rem,Signal('helper-reuse',value,0,kind,ports,phases))
    for i,a in enumerate(columns):
        value=helper&a
        add('and',(n,i),(0,0),value);add('and',(n,i),(0,1),value^helper)
    for i,j in combinations(range(n),2):
        a,b=columns[i],columns[j];value=(helper&a)|(helper&b)|(a&b)
        add('majority',(n,i,j),(0,0,0),value);add('majority',(n,i,j),(0,1,0),value^helper^b)
    return bank


def find_nested(columns,span,target,helpers,*,rows,deadline):
    oldbank,_=direct_gate_bank(columns,span);seen=set();cases=[];mask=(1<<rows)-1;n=len(columns)
    literals={0,mask,*columns,*(c^mask for c in columns)}
    for prototype in helpers:
        size=len(prototype['inputs']);kind=prototype['kind'];ports=tuple(prototype['inputs'])
        phases=product((0,1),repeat=2) if kind=='and' else ((0,*p) for p in product((0,1),repeat=2))
        for p in phases:
            if time.monotonic()>=deadline:return None,dict(status='deadline_seeded_nested_grammar',cases=cases)
            h=gate_column(columns,kind,ports,p,mask);key=min(h,h^mask)
            if key in seen or h in literals:continue
            seen.add(key);inner=Signal('seeded-helper',h,0,kind,ports,tuple(p))
            bank=outer_bank(columns,h,span,oldbank);wanted=span.reduce(target^h)[0]
            if BinarySpan(tuple(bank)).reduce(wanted)[0]:
                cases.append(dict(helper_kind=kind,helper_inputs=ports,helper_phases=p,status='exact_outside_selected_helper_outer_span'));continue
            rest,decision=small_gate_sum(wanted,bank,maximum_cells=3,deadline=deadline)
            cases.append(dict(helper_kind=kind,helper_inputs=ports,helper_phases=p,**decision))
            if rest is not None:
                cells=[inner,*rest];parity=0
                for c in cells:parity^=c.column
                if span.reduce(target^parity)[0]:raise ValueError('nested XOR identity failed replay')
                return cells,dict(status='seeded_nested_identity',cases=cases)
            if decision['status'].startswith('deadline'):return None,dict(status='deadline_seeded_nested_grammar',cases=cases)
    return None,dict(status='complete_selected_helper_depth_two_grammar_no_match',cases=cases)


def polish_literal_programs(base,g,span,cells,*,deadline):
    if any(not v for v in base['left_weights']):raise ValueError('this finite COPY objective requires all old core L ports')
    inputs=len(g['columns']);k=len(cells);width=inputs+k;mask=(1<<len(g['words']))-1
    parent=np.asarray(restrict_coefficients(base['seed'],tuple((i,0,1) for i in range(base['width'])),width),dtype=np.int64)
    shift=np.zeros(len(parent),dtype=np.int64);shift[-1]=1
    for i,v in enumerate((*base['right_weights'],g['unit'])):shift[i]=int(bool(v))
    options=[]
    for j,cell in enumerate(cells):
        choices=[]
        if cell.kind=='majority':literals=[(tuple(v>>p&1 for p in range(3)),0) for v in range(8)]
        else:literals=[(tuple(v>>p&1 for p in range(2)),out) for out in (0,1) for v in range(4)]
        for phases,out in literals:
            q=direct_literal_gate_polynomial(cell.kind,cell.inputs,phases,inputs+j,width,output_phase=out)
            choices.append((phases,out,np.asarray(q,dtype=np.int64)))
        options.append(choices)
    best=None;tested=0;feasible=0
    for program in product(range(8),repeat=k):
        if time.monotonic()>=deadline:break
        columns=list(g['columns']);parity=0;q=parent.copy();descriptors=[]
        for j,v in enumerate(program):
            phases,out,poly=options[j][v];c=cells[j]
            value=gate_column(columns,c.kind,c.inputs,phases,mask,out);columns.append(value);parity^=value;q+=poly
            descriptors.append(dict(kind=c.kind,inputs=c.inputs,phases=phases,output_phase=out))
        tested+=1
        if span.reduce(g['carry']^parity)[0]:continue
        feasible+=1;moving=q+shift;rank=(max(2,int(np.max(np.abs(moving)))),int(np.count_nonzero(moving)),int(np.sum(np.abs(moving))))
        if best is None or rank<best[0]:best=(rank,descriptors,parity)
    if best is None:raise ValueError('literal search lost the already verified raw program')
    return best,dict(programs_tested=tested,affine_or_gauge_compatible_programs=feasible,
        all8powerk_programs_completed=tested==8**k,objective='actual_COPY_norm_then_NNZ_then_L1;fixed_wrapper_terms_omitted_only_from_constant_tiebreaks')


def run(source,helpers,output,*,seconds=50,joint_high_lifts=False):
    if not 1<=seconds<=120 or not 1<=len(helpers)<=32:raise ValueError('finite seeded helper grammar required')
    start=time.monotonic();deadline=start+seconds
    if joint_high_lifts:
        base,g,D,shared,migrations,info=profile(source,include_migrations=False)
        span=BinarySpan(((1<<len(g['words']))-1,*g['columns'],*(D&g['columns'][i] for i in shared)))
    else:
        base=audited_active_core(source);g=promoted_geometry(base);span=g['span'];shared={};D=0;info=None
    cells,decision=find_nested(g['columns'],span,g['carry'],helpers,rows=len(g['words']),deadline=deadline)
    report=dict(format='cryptoqubo.seeded-depth-two-four-carry.v1',source=source,helper_grammar=helpers,decision=decision,
        joint_shared_high_lifts=joint_high_lifts,high_lift_profile=info,status=decision['status'],
        public_catalog_mutated=False,uniform_linear_compiler_proved=False)
    if cells is not None:
        (rank,descriptors,parity),polish=polish_literal_programs(base,g,span,cells,deadline=max(deadline,time.monotonic()+2))
        rem,mask=span.reduce(g['carry']^parity)
        if rem:raise ValueError('polished nested program is not a carry identity')
        shifts={i:allowed[0] for j,(i,allowed) in enumerate(shared.items()) if mask>>(len(g['columns'])+1+j)&1}
        new,changed,after,phase=check_shift_identity(source,base,g,D,shifts) if joint_high_lifts else (source,base,g,0)
        if after['span'].reduce(after['carry']^parity)[0]:raise ValueError('concrete nested radix recovery failed')
        k=len(cells);inputs=len(g['columns']);width=inputs+k;q=np.zeros(width*(width+1)//2+1,dtype=np.int64)
        for j,d in enumerate(descriptors):q+=np.asarray(direct_literal_gate_polynomial(d['kind'],d['inputs'],d['phases'],inputs+j,width,output_phase=d['output_phase']),dtype=np.int64)
        record=dict(source=new,input_axes=tuple(range(inputs)),outputs=k,integer_cell=dict(coefficients=tuple(map(int,q))),
            nonnegative_gate_sum=descriptors,parity_by_live_pattern=tuple((w,int(parity>>j&1)) for j,w in enumerate(g['words'])))
        report.update(status='exact_seeded_nested_carry_identity',cell=record,literal_program_polish=polish,selected_high_lifts=sorted(shifts.items()),new_output_states=k,predicted_moving_score=rank)
        if base['modulus']<=4096:
            built=compile_record(record,exact_local_minimum=True);report.update(status='verified_seeded_nested_leaf',compiled=built)
            if built['disjoint_leaf']['max_abs_coefficient']!=rank[0]:raise ValueError('nested actual COPY norm differs from literal objective')
    report['seconds']=time.monotonic()-start;atomic_json(output,report)
    print({k:report.get(k) for k in ('status','new_output_states','predicted_moving_score','seconds')},flush=True);return report


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--source',type=Path,required=True)
    p.add_argument('--helpers',type=Path,required=True);p.add_argument('--output',type=Path,required=True)
    p.add_argument('--seconds',type=float,default=50);p.add_argument('--joint-high-lifts',action='store_true');a=p.parse_args()
    data=json.loads(a.source.read_text());h=json.loads(a.helpers.read_text())
    source=data.get('shared_leaf',data.get('source',data))
    helpers=h.get('cells') or [dict(kind='and',inputs=pair) for pair in h['one_exact_AND_identity']]
    run(source,helpers,a.output,seconds=a.seconds,joint_high_lifts=a.joint_high_lifts)
