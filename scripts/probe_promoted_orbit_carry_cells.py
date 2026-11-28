"""Promote one free dyadic orbit digit and synthesize ONLY its new carry.

Different from refitting the failed Z/8 decoder: keep the certified4096
polynomial,make the old free512-bit an active opposite-shift input,and lift
the two affine decoders to8192. Search exact GF(2) quotient identities for
one to four direct AND2/Maj3 cells on the existing physical signals. A match
is a finite carry identity,not an all-width recurrence or a published leaf.
The direct gate grammar is restricted;its failure is not leaf infeasibility.
"""
from __future__ import annotations

from dataclasses import asdict
from itertools import combinations
from pathlib import Path
import argparse
import json
import sys
import time

ROOT=Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:sys.path.insert(0,str(ROOT))

from scripts.derive_dyadic_quadratic_gate_lift import BinarySpan,Signal,_column
from scripts.polish_streaming_fixed_leaf import atomic_json
from scripts.search_counted_half_state_merges import contracted_case
from sat_qubo.modular_cache import _zero_auxiliary_vector
from sat_qubo.shared_inverse_leaf import restrict_coefficients


def promoted_geometry(base):
    m=base['modulus'];n=base['width'];H=m//8
    if (type(m) is not int or m<128 or m>16384 or m&(m-1) or not 1<=n<=34):
        raise ValueError('finite dyadic128..16384 core with<=34 counted states required')
    words=tuple(w|(u << n) for w in base['selected'] for u in (0,1))
    if not words or len(words)>2048 or len(set(words))!=len(words):
        raise ValueError('complete bounded parent prefix chart required')
    columns=tuple(_column(w >> i & 1 for w in words) for i in range(n+1))
    carry=[]
    for w in words:
        old=w&((1 << n)-1);u=w >> n
        x=base['left_offset']+sum(v*(old >> i & 1) for i,v in enumerate(base['left_weights']))
        y=base['right_offset']+sum(v*(old >> i & 1) for i,v in enumerate(base['right_weights']))
        if x*y % m!=1 or (x-y)%8:raise AssertionError('source is not an odd inverse pair')
        a,b=x-H*u,y+H*u
        if a*b % m!=1:raise AssertionError('promoted digit lost the parent modulus')
        carry.append(((a*b-1)//m)&1)
    for j in range(0,len(words),2):
        w=words[j];y=base['right_offset']+sum(v*(w >> i & 1) for i,v in enumerate(base['right_weights']))
        if carry[j]^carry[j+1] != ((y >> 1)^(y >> 2))&1:
            raise AssertionError('exact promoted-orbit derivative identity failed')
    span=BinarySpan(((1 << len(words))-1,*columns))
    return dict(base=base,words=words,columns=columns,carry=_column(carry),span=span,
                old_width=n,core_input_width=n+1,parent_modulus=m,modulus=2*m,unit=H,
                derivative_identity_verified_on_all_parent_prefixes=True)


def direct_gate_bank(columns,span):
    """All unphased AND2/Maj3 cosets;literal gauges differ only affinely.

For AND,complementing one input adds the other input overGF(2). For
majority,complementing one input adds the other two. Output complement
adds1. Hence all literal/output gauges have the SAME affine quotient.
Physical gauges may still matter later for assembled coefficient quality.
"""
    bank={};physical=0
    for size,kind in ((2,'and'),(3,'majority')):
        for inputs in combinations(range(len(columns)),size):
            c=[columns[i] for i in inputs]
            value=c[0]&c[1] if size==2 else ((c[0]&c[1])|(c[0]&c[2])|(c[1]&c[2]))
            signal=Signal(kind+str(inputs),value,0,kind,inputs,(0,)*size)
            physical+=1;rem,_=span.reduce(value)
            if rem and rem not in bank:bank[rem]=signal
    return bank,physical


def small_gate_sum(target,bank,*,maximum_cells=4,maximum_pairs=1500000,deadline=None):
    """Exact finite1/2/3/4-XOR-sum search with explicit time and RAM guards."""
    if maximum_cells not in (1,2,3,4) or not 1<=maximum_pairs<=2000000:
        raise ValueError('finite direct-cell and pair-table limits required')
    if not target:return [],dict(status='affine_carry',pairs_examined=0)
    if target in bank:return [bank[target]],dict(status='one_cell',pairs_examined=0)
    items=list(bank.items());lookup={r:i for i,(r,g) in enumerate(items)};pairs_examined=0
    if maximum_cells>=2:
        for i,(r,g) in enumerate(items):
            j=lookup.get(target^r)
            if j is not None and j!=i:
                return [g,items[j][1]],dict(status='two_cells',pairs_examined=0)
    if maximum_cells>=3:
        for i,(a,ga) in enumerate(items):
            for j in range(i+1,len(items)):
                pairs_examined+=1
                if pairs_examined%1024==0 and deadline is not None and time.monotonic()>=deadline:
                    return None,dict(status='deadline_three_cell_search',pairs_examined=pairs_examined)
                k=lookup.get(target^a^items[j][0])
                if k is not None and k not in (i,j):
                    return [ga,items[j][1],items[k][1]],dict(status='three_cells',pairs_examined=pairs_examined)
    if maximum_cells>=4:
        pairs={}
        for i,(a,ga) in enumerate(items):
            for j in range(i+1,len(items)):
                pairs_examined+=1
                if pairs_examined%1024==0 and deadline is not None and time.monotonic()>=deadline:
                    return None,dict(status='deadline_four_cell_search',pairs_examined=pairs_examined,
                                     pair_table_entries=len(pairs))
                value=a^items[j][0];other=pairs.get(target^value)
                if other is not None and len({i,j,*other})==4:
                    return [ga,items[j][1],items[other[0]][1],items[other[1]][1]],dict(
                        status='four_cells',pairs_examined=pairs_examined,pair_table_entries=len(pairs))
                if value not in pairs:
                    if len(pairs)>=maximum_pairs:
                        return None,dict(status='pair_memory_guard',pairs_examined=pairs_examined,
                                         pair_table_entries=len(pairs))
                    pairs[value]=(i,j)
    return None,dict(status='no_match_in_complete_direct_cell_grammar',pairs_examined=pairs_examined,
                     maximum_cells=maximum_cells,global_leaf_UNSAT=False)


def gate_coefficients(gate,output,width):
    """Certified nonnegative gate graph,with no new hidden auxiliary."""
    inputs=gate.inputs
    if gate.kind not in ('and','majority') or len(inputs)!=(2 if gate.kind=='and' else 3):
        raise ValueError('AND2 or Maj3 cell required')
    if len(set(inputs))!=len(inputs) or output in inputs or any(not 0<=i<width for i in (*inputs,output)):
        raise ValueError('distinct counted cell ports required')
    linear=[0]*width;linear[output]=3
    pairs={tuple(sorted((i,output))):-2 for i in inputs}
    pairs.update({tuple(sorted((i,j))):1 for i,j in combinations(inputs,2)})
    return tuple(_zero_auxiliary_vector(0,linear,pairs))


def compile_core(g,cells):
    n=g['old_width'];width=n+1+len(cells);m=g['parent_modulus'];base=g['base']
    remainder=g['carry']
    for cell in cells:remainder^=cell.column
    residual,mask=g['span'].reduce(remainder)
    if residual:raise ValueError('chosen cells do not encode the carry modulo affine coordinates')
    phase=tuple(mask >> i & 1 for i in range(n+2))
    aliases=tuple((i,0,1) for i in range(n))
    parent=restrict_coefficients(tuple(base['seed']),aliases,width)
    tiles=tuple(gate_coefficients(cell,n+1+j,width) for j,cell in enumerate(cells))
    q=tuple(sum(v) for v in zip(parent,*tiles)) if tiles else parent
    left=tuple((a+m*d)%(2*m) for a,d in zip((*base['left_weights'],-g['unit']),phase[1:]))+(m,)*len(cells)
    right=(*base['right_weights'],g['unit'])+(0,)*len(cells)
    child=dict(modulus=2*m,width=width,left_offset=(base['left_offset']+m*phase[0])%(2*m),
               right_offset=base['right_offset'],left_weights=left,right_weights=right,seed=q)
    chosen=[]
    for j,w in enumerate(g['words']):
        word=w+sum((cell.column >> j & 1) << (n+1+i) for i,cell in enumerate(cells));chosen.append(word)
        x=child['left_offset']+sum(a*(word >> i & 1) for i,a in enumerate(left))
        y=child['right_offset']+sum(a*(word >> i & 1) for i,a in enumerate(right))
        if x*y % (2*m)!=1:raise AssertionError('compiled carry/phase identity is not a lifted inverse')
    child.update(selected=tuple(sorted(chosen)),lift_phase=phase,
                 parent_polynomial_component=parent,cell_polynomial_components=tiles)
    if any(not a and not b for a,b in zip(left,right)):raise AssertionError('lift emitted a hidden auxiliary')
    return child


def run(source_report,output,*,seconds=90,maximum_cells=4):
    if not 1<=seconds<=150:raise ValueError('finite bounded experiment required')
    started=time.monotonic();saved=json.loads(source_report.read_text());base=contracted_case(source=saved['source'])
    g=promoted_geometry(base);bank,physical=direct_gate_bank(g['columns'],g['span'])
    target,_=g['span'].reduce(g['carry'])
    cells,search=small_gate_sum(target,bank,maximum_cells=maximum_cells,deadline=started+seconds)
    result=dict(format='cryptoqubo.promoted-orbit-direct-carry-cells.v1',source=saved['source'],
                parent_modulus=4096,modulus=8192,parent_core_width=20,promoted_input_bit=20,
                physical_gate_candidates=physical,nonzero_gate_cosets=len(bank),search=search,
                derivative_identity_verified=True,old_teacher_rows=len(base['selected']),new_teacher_rows=len(g['words']),
                solver_invoked=False,public_catalog_mutated=False,uniform_linear_compiler_proved=False,
                status='finite_carry_identity' if cells is not None else 'no_constructed_lift',
                global_leaf_UNSAT_claimed=False,
                scope='Fixed existing4096 chart;promote one free orbit digit;affine coefficient lifts plus <=4direct AND2/Maj3 cells. A match still requires independent compositional proof.')
    if cells is not None:
        child=compile_core(g,cells)
        result.update(cells=[asdict(cell) for cell in cells],compiled_core=child,
                      proposed_disjoint_variables=(8+sum(bool(w) for w in child['left_weights'])+
                                                     sum(bool(w) for w in child['right_weights'])),
                      gate_count=len(cells),max_core_coefficient=max(map(abs,child['seed'])))
    result['seconds']=time.monotonic()-started;atomic_json(output,result)
    print({k:result.get(k) for k in ('status','physical_gate_candidates','nonzero_gate_cosets','proposed_disjoint_variables','gate_count','max_core_coefficient','seconds')},flush=True)
    return result


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--source-report',type=Path,required=True)
    p.add_argument('--output',type=Path,required=True);p.add_argument('--seconds',type=float,default=90)
    p.add_argument('--maximum-cells',type=int,choices=(1,2,3,4),default=4);a=p.parse_args()
    run(a.source_report,a.output,seconds=a.seconds,maximum_cells=a.maximum_cells)
