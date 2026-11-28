"""Exact small-support recognition using the promoted-bit derivative.

Ask whether carry = f(selected physical coordinates) XOR affine(all old
coordinates). The new input u must be selected,and its derivative must be
constant in each selected old-input fiber. Only then use exact GF(2) pattern
span elimination. This recognizes possible cell interfaces,NOT QUBO cells.
"""
from itertools import combinations
from pathlib import Path
import argparse
import json
import sys
import time

ROOT=Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:sys.path.insert(0,str(ROOT))

from scripts.derive_dyadic_quadratic_gate_lift import BinarySpan,_column
from scripts.search_counted_half_state_merges import contracted_case
from scripts.probe_promoted_orbit_carry_cells import promoted_geometry
from scripts.polish_streaming_fixed_leaf import atomic_json


def pattern_columns(columns,axes,rows):
    mask=(1 << rows)-1;patterns=[mask]
    for axis in axes:
        c=columns[axis]
        patterns=[p&(c^mask) for p in patterns]+[p&c for p in patterns]
    return tuple(patterns)


def solve_pattern_parities(target,patterns,span):
    """ALL truth tables in a particular+kernel representation;no arbitrary pick."""
    reduced=tuple(span.reduce(v)[0] for v in patterns);space=BinarySpan(());kernel=[]
    for i,v in enumerate(reduced):
        remainder,provenance=space.reduce(v)
        if not remainder:kernel.append((1 << i)^provenance)
        space._insert(v,1 << i)
    remainder,particular=space.reduce(target)
    if remainder:return None
    def total(code):
        value=0
        for i,c in enumerate(reduced):
            if code >> i & 1:value^=c
        return value
    if total(particular)!=target or any(total(k) for k in kernel):
        raise AssertionError('exact parity particular/kernel certificate failed')
    return dict(parity_particular=particular,parity_kernel=tuple(kernel),
                parity_solution_dimension=len(kernel),rank=len(space.basis))


def recognize(g,*,minimum_inputs=4,maximum_inputs=6,limit=32,deadline=None):
    if not 2<=minimum_inputs<=maximum_inputs<=8 or not 1<=limit<=128:
        raise ValueError('finite2..8input recognition range required')
    rows=len(g['words']);n=len(g['columns']);u=n-1
    if rows%2 or any((g['words'][i]^g['words'][i+1])!=(1 << u) for i in range(0,rows,2)):
        raise ValueError('paired complete old-chart×new-input rows required')
    derivative=_column(((g['carry'] >> (2*(i//2)))^(g['carry'] >> (2*(i//2)+1)))&1 for i in range(rows))
    if derivative in (0,(1 << rows)-1):raise ValueError('nonconstant promoted-bit derivative required for this pruning proof')
    target=g['span'].reduce(g['carry'])[0];records=[];census=[]
    for width in range(minimum_inputs,maximum_inputs+1):
        tested=0;derivative_rejections=0;algebraic_tests=0;complete=True
        for old_axes in combinations(range(u),width-1):
            if deadline is not None and time.monotonic()>=deadline:
                complete=False;break
            tested+=1;old_patterns=pattern_columns(g['columns'],old_axes,rows)
            if any((p&derivative) not in (0,p) for p in old_patterns):
                derivative_rejections+=1;continue
            algebraic_tests+=1;axes=(*old_axes,u);patterns=pattern_columns(g['columns'],axes,rows)
            solution=solve_pattern_parities(target,patterns,g['span'])
            if solution is not None:
                records.append(dict(input_axes=axes,live_patterns=sum(bool(p) for p in patterns),
                                    live_pattern_mask=sum(int(bool(p)) << i for i,p in enumerate(patterns)),**solution))
                if len(records)>=limit:complete=False;break
        census.append(dict(inputs=width,tested_windows=tested,derivative_rejections=derivative_rejections,
                           exact_pattern_span_tests=algebraic_tests,complete_fixed_width_scan=complete,
                           factorizations_found=sum(len(r['input_axes'])==width for r in records)))
        if not complete or records:break
    return dict(status='factorizable_windows_found' if records else 'none_in_completed_or_timed_scope',
                records=records,census=census,new_input_must_be_in_window=True,
                derivative_filter_exact=True,QUBO_feasibility_NOT_yet_tested=True,
                global_leaf_UNSAT_claimed=False)


def run(source_report,output,*,seconds=90,minimum_inputs=4,maximum_inputs=6):
    if not 1<=seconds<=150:raise ValueError('finite recognition deadline required')
    started=time.monotonic();source=json.loads(source_report.read_text())['source']
    base=contracted_case(source=source);g=promoted_geometry(base)
    result=dict(format='cryptoqubo.promoted-carry-small-window-recognition.v1',source=source,
                **recognize(g,minimum_inputs=minimum_inputs,maximum_inputs=maximum_inputs,
                            deadline=started+seconds),seconds=time.monotonic()-started,
                solver_invoked=False,public_catalog_mutated=False,uniform_linear_compiler_proved=False)
    atomic_json(output,result);print(dict(status=result['status'],census=result['census'],seconds=result['seconds']),flush=True)
    return result


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--source-report',type=Path,required=True)
    p.add_argument('--output',type=Path,required=True);p.add_argument('--seconds',type=float,default=90)
    p.add_argument('--minimum-inputs',type=int,default=4);p.add_argument('--maximum-inputs',type=int,default=6)
    a=p.parse_args();run(a.source_report,a.output,seconds=a.seconds,
                        minimum_inputs=a.minimum_inputs,maximum_inputs=a.maximum_inputs)
