"""Continue strict port-cost descent without re-solving the same root family.

A no-retirement integer-unimodular coordinate change bijects ALL integer
Boolean affine functions on its two care charts. Transport the complete root
census, then perform the same finite pair-basis decoder screen. Parent here
is explicitly arithmetic metadata,not a fabricated QUBO proof or catalog entry.
"""
from pathlib import Path
import argparse,hashlib,json,sys

ROOT=Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:sys.path.insert(0,str(ROOT))
from scripts.decompose_verified_root_cells import inverse_expressions,transfer_root
from scripts.verify_collective_release_rechart import verify_record
from scripts.scan_complete_root_basis_recharts import run as scan
from scripts.polish_streaming_fixed_leaf import atomic_json


def run(reference,parent_source,census_path,output,*,parent_index=0,maximum_counted=38):
    old=json.loads(reference.read_text());data=json.loads(parent_source.read_text());census=json.loads(census_path.read_text())
    if (data['source_case']!=old['case'] or census['case']!=old['case']
            or census['reference_sha256']!=hashlib.sha256(reference.read_bytes()).hexdigest()):raise ValueError('parent source/census binding differs')
    record=data['cases'][parent_index];d=record['derivations'][0]
    if d['retired_axes']:raise ValueError('root completeness transport requires no native retirement')
    audit=verify_record(old['case'],d['forms'],record);inverse=inverse_expressions(old['case']['width'],d)
    forms=sorted({transfer_root(form,inverse) for form in census['root_functions']})
    if len(forms)!=census['root_count']:raise ValueError('unimodular root transport changed distinct function count')
    for c,row in forms:
        if any(c+sum(v*(w>>i&1) for i,v in enumerate(row)) not in (0,1) for w in record['case']['selected']):
            raise ValueError('transported function lost Boolean care values')
    parent=output.with_name(output.stem+'_arithmetic_parent.json')
    atomic_json(parent,dict(format='cryptoqubo.arithmetic-parent-NOT-QUBO-certificate.v1',case=record['case'],
        QUBO_feasibility_certificate=False,source_reference_sha256=hashlib.sha256(reference.read_bytes()).hexdigest(),
        source_record=record,decoder_identity_replay=audit))
    roots=output.with_name(output.stem+'_transported_roots.json')
    atomic_json(roots,dict(format='cryptoqubo.transported-complete-root-pool.v1',status='complete_exact_integer_affine_root_enumeration',
        reference_sha256=hashlib.sha256(parent.read_bytes()).hexdigest(),case=record['case'],root_functions=forms,root_count=len(forms),
        source_census_sha256=hashlib.sha256(census_path.read_bytes()).hexdigest(),
        completeness_by_exact_integer_unimodular_bijection=True,all_transported_roots_care_verified=True))
    return scan(parent,roots,output,maximum_counted=maximum_counted,maximum_cases=128,maximum_root_coefficient=16)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for name in ('reference','parent-source','census','output'):p.add_argument('--'+name,type=Path,required=True)
    p.add_argument('--parent-index',type=int,default=0);p.add_argument('--maximum-counted',type=int,default=38);a=p.parse_args()
    run(a.reference,a.parent_source,a.census,a.output,parent_index=a.parent_index,maximum_counted=a.maximum_counted)
