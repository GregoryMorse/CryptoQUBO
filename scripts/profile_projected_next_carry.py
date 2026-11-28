"""Check quadratic-gate closure after the actual42-variable state compression.

This tests only the affine span of parallel AND/Maj truth columns, not all
QUBOs or nested/relation circuits. The source's complete active cube is
freshly checked by bounded half-cubes before computing the next carry.
"""
from itertools import combinations
from pathlib import Path
import argparse
import json
import sys
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:sys.path.insert(0,str(ROOT))
from scripts.probe_promoted_orbit_parent_band import audited_active_core
from scripts.probe_promoted_orbit_carry_cells import promoted_geometry
from scripts.derive_dyadic_quadratic_gate_lift import BinarySpan
from scripts.polish_streaming_fixed_leaf import atomic_json


def run(source,output):
    d=json.loads(source.read_text())
    if d['format']=='cryptoqubo.ratio-repaired-six-star-projection.v1':leaf=d['compiled']['shared_leaf']
    elif d['format']=='cryptoqubo.projected8192-core-polish.v1':leaf=d['shared_leaf']
    else:raise ValueError('explicit finite42port8192 projection source required')
    base=audited_active_core(leaf);g=promoted_geometry(base);target=g['span'].reduce(g['carry'])[0]
    pairs=tuple(combinations(range(len(g['columns'])),2))
    columns=tuple(g['span'].reduce(g['columns'][i]&g['columns'][j])[0] for i,j in pairs)
    span=BinarySpan(columns);remainder,mask=span.reduce(target)
    identity=[pairs[j] for j in range(len(pairs)) if mask>>j&1] if not remainder else None
    report=dict(format='cryptoqubo.projected8192-next-carry-profile.v1',source=source.as_posix(),
        parent_modulus=8192,next_modulus=16384,parent_active_variables=base['width'],
        source_active_cube_audit=base['independent_active_cube_audit'],care_rows=len(g['words']),
        quadratic_basis_columns=len(pairs),quadratic_quotient_rank=len(span.basis),
        carry_in_affine_quadratic_span=not bool(remainder),one_exact_AND_identity=identity,
        parallel_AND_Maj_closure_only=True,global_QUBO_or_nested_circuit_infeasibility_NOT_claimed=True,
        public_catalog_mutated=False,uniform_linear_compiler_proved=False)
    atomic_json(output,report);print({k:report[k] for k in ('next_modulus','parent_active_variables','care_rows','quadratic_quotient_rank','carry_in_affine_quadratic_span')},flush=True)
    return report


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--source',type=Path,required=True)
    p.add_argument('--output',type=Path,required=True);a=p.parse_args();run(a.source,a.output)
