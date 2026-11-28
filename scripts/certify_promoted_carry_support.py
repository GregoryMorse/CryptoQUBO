"""Replay the exact fixed-chart support floor and explicit raw-input upper bound.

This is NOT an auxiliary lower bound,radix lower bound,or all-width theorem.
The claim concerns one Boolean carry function modulo the available affine
coordinates at the frozen4096parent chart only.
"""
from pathlib import Path
import argparse
import hashlib
import json
import sys
import time

ROOT=Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:sys.path.insert(0,str(ROOT))

from scripts.search_counted_half_state_merges import contracted_case
from scripts.probe_promoted_orbit_carry_cells import promoted_geometry
from scripts.recognize_promoted_carry_windows import recognize,pattern_columns,solve_pattern_parities
from scripts.polish_streaming_fixed_leaf import atomic_json


def run(source_report,output):
    started=time.monotonic();source=json.loads(source_report.read_text())['source']
    base=contracted_case(source=source);g=promoted_geometry(base)
    lower=recognize(g,minimum_inputs=4,maximum_inputs=8,limit=1,deadline=time.monotonic()+75)
    if lower['records'] or len(lower['census'])!=5 or any(not c['complete_fixed_width_scan'] for c in lower['census']):
        raise ValueError('the full fixed-chart4..8 support exclusion did not replay')
    axes=tuple(i for i,w in enumerate(base['right_weights']) if w)+(base['width'],)
    patterns=pattern_columns(g['columns'],axes,len(g['words']))
    if len(axes)!=9 or len(patterns)!=512 or any(p.bit_count()!=1 for p in patterns):
        raise ValueError('nine raw physical inputs are not a complete bijective chart')
    truth=0
    for p,rows in enumerate(patterns):
        row=rows.bit_length()-1
        if g['carry'] >> row & 1:truth|=1 << p
    target=g['span'].reduce(g['carry'])[0];family=solve_pattern_parities(target,patterns,g['span'])
    if family is None:raise AssertionError('raw chart must represent its actual carry')
    result=dict(format='cryptoqubo.fixed-chart-promoted-carry-support.v1',source=source,
                source_report_sha256=hashlib.sha256(source_report.read_bytes()).hexdigest(),
                parent_modulus=4096,modulus=8192,minimum_physical_input_support=9,
                fixed_zero_chart_only=True,affine_existing_coordinate_adjustments_allowed=True,
                exact_lower_enumeration=lower['census'],
                smaller_than4_excluded_by_padding_to4=True,
                omitted_new_input_windows_excluded_by_nonconstant_derivative=True,
                raw_input_axes=axes,raw_carry_truth_table=truth,parity_family=family,
                upper_bijection_rows=512,integer_arithmetic_only=True,
                not_an_auxiliary_count_or_general_radix_lower_bound=True,
                uniform_linear_compiler_proved=False,public_catalog_mutated=False,
                seconds=time.monotonic()-started)
    atomic_json(output,result)
    print(dict(minimum_fixed_chart_input_support=9,tested_windows=sum(c['tested_windows'] for c in lower['census']),
               exact_pattern_span_tests=sum(c['exact_pattern_span_tests'] for c in lower['census']),
               parity_family_dimension=family['parity_solution_dimension'],seconds=result['seconds']),flush=True)
    return result


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--source-report',type=Path,required=True)
    p.add_argument('--output',type=Path,required=True);a=p.parse_args();run(a.source_report,a.output)
