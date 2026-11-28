"""Build the existing counted COPY/offset interface for a proved finite lift.

Do not label shared-core coefficients as disjoint coefficients. Recheck the
entire small shared cube using the existing independent oracle,then build
and audit every COPY and offset restriction. Export research data only.
"""
from pathlib import Path
import argparse
import json
import sys

ROOT=Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:sys.path.insert(0,str(ROOT))

from scripts.probe_promoted_orbit_parent_band import audited_active_core
from scripts.audit_promoted_orbit_carry_chain import audit_step
from scripts.disjoint_shared_inverse_leaf import compile_copy_compositional_leaf
from scripts.polish_streaming_fixed_leaf import atomic_json


def run(source_report,output):
    data=json.loads(source_report.read_text())
    if data.get('format')!='cryptoqubo.promoted-orbit-parent-band.v1' or data['status']!='finite_carry_identity':
        raise ValueError('one explicit positive finite parent-band construction required')
    base=audited_active_core(data['source']);checked=audit_step(base,data['tiles'],data['compiled_core'])
    leaf=checked['shared_leaf'];copy=compile_copy_compositional_leaf(leaf)
    actual=copy['verification']['source_shared_cube']['all_zero_words']
    if set(actual)!=set(leaf['verification']['all_zero_words']):
        raise ValueError('independent full source cube disagrees with compositional zero characterization')
    if copy['existing_variables']!=checked['disjoint_variables']:
        raise ValueError('COPY/offset compilation changed the counted variable total')
    result=dict(format='cryptoqubo.proved-promoted-carry-disjoint-export.v1',source_report=source_report.as_posix(),
                source_compositional_audit=checked,disjoint_leaf=copy,
                full_shared_cube_independently_enumerated=True,public_catalog_mutated=False,
                uniform_linear_compiler_proved=False)
    atomic_json(output,result)
    print({k:copy[k] for k in ('modulus','existing_variables','max_abs_coefficient','nonzero_coefficients','coefficient_l1')},flush=True)
    return result


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--source-report',type=Path,required=True)
    p.add_argument('--output',type=Path,required=True);a=p.parse_args();run(a.source_report,a.output)
