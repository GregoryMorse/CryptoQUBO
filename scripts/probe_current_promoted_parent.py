"""Test the newly published parent explicitly, not stale server catalogs."""
from dataclasses import asdict
from pathlib import Path
import argparse
import json
import sys
import time
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:sys.path.insert(0,str(ROOT))
from scripts.probe_promoted_orbit_parent_band import audited_active_core
from scripts.probe_promoted_orbit_carry_cells import promoted_geometry
from scripts.probe_promoted_orbit_vector_carry import tile_bank,weighted_sum,compile_core
from scripts.probe_promoted_orbit_nested_carry import nested_two_cells
from scripts.audit_promoted_orbit_carry_chain import audit_step
from scripts.compile_conditional_promoted_carry import counted_export
from scripts.polish_streaming_fixed_leaf import atomic_json


def run(source,output,seconds=40):
    start=time.monotonic();saved=json.loads(source.read_text());base=audited_active_core(saved['source'])
    g=promoted_geometry(base);target=g['span'].reduce(g['carry'])[0]
    bank,alphabet=tile_bank(g,reuse_outputs=True)
    tiles,decision=weighted_sum(target,bank,deadline=start+seconds)
    if tiles is None and time.monotonic()<start+seconds:
        tiles,nested=nested_two_cells(g['columns'],g['span'],target,rows=len(g['words']),deadline=start+seconds)
        decision=dict(parallel=decision,nested=nested)
    report=dict(format='cryptoqubo.current-parent-promoted-carry-probe.v1',source=saved['source'],
        source_snapshot=str(source),source_zero_rows=len(base['selected']),new_zero_rows=len(g['words']),
        status='no_constructed_lift' if tiles is None else 'verified_constructed_functional_lift',
        alphabet=alphabet,decision=decision,solver_invoked=False,public_catalog_mutated=False,
        global_infeasibility_NOT_claimed=True,uniform_linear_compiler_proved=False)
    if tiles is not None:
        child=compile_core(g,tiles);proof=audit_step(base,[asdict(t) for t in tiles],child)
        actual=counted_export(proof['shared_leaf'],proof['shared_leaf']['verification']['all_zero_words'])
        report.update(tiles=[asdict(t) for t in tiles],compiled_core=child,proof=proof,disjoint_leaf=actual)
    report['seconds']=time.monotonic()-start;atomic_json(output,report)
    print({k:report[k] for k in ('status','source_zero_rows','new_zero_rows','decision','seconds')},flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--source',type=Path,required=True)
    p.add_argument('--output',type=Path,required=True);p.add_argument('--seconds',type=float,default=40)
    a=p.parse_args();run(a.source,a.output,a.seconds)
