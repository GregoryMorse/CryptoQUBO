"""Freeze an explicit earlier source for the generic spectral-root pipeline.

Metadata only proposes the input. Recompute the exact native cube, free-orbit
completion, COPY contraction,offset faces and full residue interfaces before
writing this research snapshot. This does not promote or rewrite a catalog.
"""
from pathlib import Path
import argparse,hashlib,json,sys,time

ROOT=Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:sys.path.insert(0,str(ROOT))
from scripts.probe_promoted_orbit_parent_band import audited_active_core
from scripts.polish_projected_six_star_core import export_audited_core
from scripts.polish_streaming_fixed_leaf import atomic_json
from scripts.publish_contextual_dyadic_lifts import legacy_entry
from sat_qubo.shared_inverse_leaf import metrics


def run(source_path,output,*,selector='cell.source'):
    started=time.monotonic();source=json.loads(source_path.read_text())
    for key in selector.split('.'):
        if not key or not isinstance(source,dict) or key not in source:raise ValueError('literal existing JSON key path required')
        source=source[key]
    base=audited_active_core(source);case={k:base[k] for k in ('modulus','width','left_offset','right_offset','left_weights','right_weights','selected')}
    q=tuple(base['seed']);audit=base['independent_active_cube_audit'];leaf,physical=export_audited_core(case,q,audit)
    L,R=physical['left_basis'],physical['right_basis'];N=physical['existing_variables']
    quality=metrics(dict(variables=N,coefficients=physical['coefficients'],left_weights=(*L,*([0]*len(R))),right_weights=(*([0]*len(L)),*R)))
    result=dict(format='cryptoqubo.audited-dyadic-root-source.v1',status='complete_source_integer_and_interface_audit',
        original_source_sha256=hashlib.sha256(source_path.read_bytes()).hexdigest(),selector=selector,
        source_face_sha256=hashlib.sha256(source_path.read_bytes()).hexdigest(),case=case,core_coefficients=q,native_audit=audit,
        shared_leaf=leaf,disjoint_leaf=physical,metrics=quality,legacy_entry=legacy_entry(physical),
        full_integer_native_cube_assignments=1<<case['width'],all_unit_pairs=case['modulus']//2,
        all_COPY_and_offset_ports_counted=True,public_catalog_mutated=False,uniform_linear_compiler_proved=False,
        seconds=time.monotonic()-started)
    atomic_json(output,result);print(dict(status=result['status'],modulus=case['modulus'],variables=N,**quality,seconds=result['seconds']),flush=True)
    return result


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--source',type=Path,required=True);p.add_argument('--output',type=Path,required=True)
    p.add_argument('--selector',default='cell.source');a=p.parse_args();run(a.source,a.output,selector=a.selector)
