"""Exact two-level carry synthesis rather than parallel-cell XOR fitting.

For each physical AND2/Maj3 inner cell h,compute only R(h*x_i) for existing
coordinates. Then every outer AND(h,x_i) or Maj(h,x_i,x_j) coset follows by
XOR,without rebuilding a truth table or solving a QUBO for every network.
Input literal gauges are included;both emitted states remain honest radix
digits. A negative excludes only this two-new-cell architecture.
"""
from itertools import combinations,product
from pathlib import Path
from dataclasses import asdict
import argparse
import json
import sys
import time

ROOT=Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:sys.path.insert(0,str(ROOT))

from scripts.derive_dyadic_quadratic_gate_lift import Signal
from scripts.probe_promoted_orbit_carry_cells import promoted_geometry,gate_coefficients
from scripts.probe_promoted_orbit_vector_carry import CarryTile,audit_local_tile,compile_core
from scripts.search_counted_half_state_merges import contracted_case
from scripts.polish_streaming_fixed_leaf import atomic_json
from sat_qubo.shared_inverse_leaf import restrict_coefficients


def physical_tile(kind,inputs,phases,columns,row_count):
    k=len(inputs);mask=(1 << row_count)-1
    c=[columns[i]^(mask if p else 0) for i,p in zip(inputs,phases)]
    value=c[0]&c[1] if kind=='and' else ((c[0]&c[1])|(c[0]&c[2])|(c[1]&c[2]))
    signal=Signal(kind,0,0,kind,tuple(range(k)),(0,)*k)
    q=gate_coefficients(signal,k,k+1)
    q=restrict_coefficients(q,tuple((i,p,1-2*p) for i,p in enumerate(phases))+((k,0,1),),k+1)
    words=[]
    for word in range(1 << k):
        bits=[(word >> i & 1)^p for i,p in enumerate(phases)]
        words.append(int(all(bits)) if kind=='and' else int(sum(bits)>=2))
    tile=CarryTile(kind,tuple(inputs),(value,),q,tuple(words));audit_local_tile(tile)
    return tile


def nested_two_cells(columns,span,target,*,rows,deadline=None):
    if not target:return [],dict(status='affine_no_new_state',emitted_outputs=0)
    n=len(columns);mask=(1 << rows)-1;seen=set();tested=0;outer_pairs=0
    old_pairs={(i,j):span.reduce(columns[i]&columns[j])[0] for i,j in combinations(range(n),2)}
    literal_columns={v for c in columns for v in (c,c^mask)}|{0,mask}
    for size,kind in ((2,'and'),(3,'majority')):
        for inputs in combinations(range(n),size):
            phases=product((0,1),repeat=2) if size==2 else ((0,*p) for p in product((0,1),repeat=2))
            for phase in phases:
                if deadline is not None and time.monotonic()>=deadline:
                    return None,dict(status='deadline',inner_cells=tested,outer_pairs=outer_pairs)
                inner=physical_tile(kind,inputs,phase,columns,rows);h=inner.column;key=min(h,h^mask)
                if key in seen or h in literal_columns:continue
                seen.add(key);tested+=1;r=span.reduce(h)[0]
                products=tuple(span.reduce(h&c)[0] for c in columns)
                # R[h XOR AND(h,x^p)] = R[h*x] XOR (1^p)*R[h].
                for i,pval in enumerate(products):
                    p=0 if target==pval^r else 1 if target==pval else None
                    if p is not None:
                        outer=physical_tile('and',(n,i),(0,p),(*columns,h),rows)
                        return [inner,outer],dict(status='nested_AND_outer',inner_cells=tested,
                                                  outer_pairs=outer_pairs,emitted_outputs=2)
                # Maj(h,a,b)=h*a XOR h*b XOR a*b overGF(2).
                # Complementing one old input toggles R[h],so only TWO
                # quotient cases represent all eight outer literal gauges.
                for i,j in combinations(range(n),2):
                    outer_pairs+=1;v=products[i]^products[j]^old_pairs[i,j]
                    p=0 if target==v^r else 1 if target==v else None
                    if p is not None:
                        outer=physical_tile('majority',(n,i,j),(0,p,0),(*columns,h),rows)
                        return [inner,outer],dict(status='nested_majority_outer',inner_cells=tested,
                                                  outer_pairs=outer_pairs,emitted_outputs=2)
    return None,dict(status='complete_two_level_two_cell_grammar_no_match',inner_cells=tested,
                     outer_pairs=outer_pairs,global_leaf_UNSAT=False)


def run(source_report,output,*,seconds=90):
    if not 1<=seconds<=150:raise ValueError('finite nested carry search required')
    started=time.monotonic();source=json.loads(source_report.read_text())['source']
    base=contracted_case(source=source);g=promoted_geometry(base);target=g['span'].reduce(g['carry'])[0]
    tiles,decision=nested_two_cells(g['columns'],g['span'],target,rows=len(g['words']),deadline=started+seconds)
    result=dict(format='cryptoqubo.promoted-orbit-nested-carry.v1',source=source,parent_modulus=4096,
                modulus=8192,status='finite_carry_identity' if tiles is not None else 'no_constructed_lift',
                decision=decision,solver_invoked=False,public_catalog_mutated=False,
                uniform_linear_compiler_proved=False,global_leaf_UNSAT_claimed=False,
                scope='One new AND2/Maj3 state followed by one new AND2/Maj3 state consuming it;all old-coordinate input literal gauges;no free-form or global lower bound.')
    if tiles is not None:
        child=compile_core(g,tiles)
        result.update(tiles=[asdict(t) for t in tiles],compiled_core=child,
                      proposed_disjoint_variables=8+sum(bool(w) for w in child['left_weights'])+sum(bool(w) for w in child['right_weights']),
                      max_core_coefficient=max(map(abs,child['seed'])))
    result['seconds']=time.monotonic()-started;atomic_json(output,result)
    print({k:result.get(k) for k in ('status','decision','proposed_disjoint_variables','max_core_coefficient','seconds')},flush=True)
    return result


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--source-report',type=Path,required=True)
    p.add_argument('--output',type=Path,required=True);p.add_argument('--seconds',type=float,default=90)
    a=p.parse_args();run(a.source_report,a.output,seconds=a.seconds)
