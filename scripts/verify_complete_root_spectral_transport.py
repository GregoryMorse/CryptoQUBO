"""Re-enumerate a recharted care set in reversed coordinates,then compare.

An integer-unimodular chart change bijects integer-affine Boolean functions.
Replay the decoder identities,transport the old COMPLETE pool,recompute the
new COMPLETE Walsh pool with reversed bit numbering,and require exact equality.
This independently checks the finite census/transport,not a uniform compiler.
"""
from pathlib import Path
import argparse,hashlib,json,sys,time

ROOT=Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:sys.path.insert(0,str(ROOT))
from scripts.enumerate_boolean_affine_roots_walsh import enumerate_roots
from scripts.decompose_verified_root_cells import inverse_expressions,transfer_root
from scripts.verify_collective_release_rechart import verify_record
from scripts.probe_promoted_orbit_parent_band import audited_active_core
from scripts.polish_streaming_fixed_leaf import atomic_json


def run(old_reference,new_reference,construction,census,output):
    started=time.monotonic();old=json.loads(old_reference.read_text());new=json.loads(new_reference.read_text())
    built=json.loads(construction.read_text());root_census=json.loads(census.read_text());record=built['record'];case=record['case'];n=case['width']
    if (new['case']!=case or old['case']!=built['source_case']
            or new['source_sha256']!=hashlib.sha256(construction.read_bytes()).hexdigest()
            or root_census['reference_sha256']!=hashlib.sha256(old_reference.read_bytes()).hexdigest()
            or root_census['case']!=old['case']):raise ValueError('independent construction/census bindings differ')
    decoder=verify_record(old['case'],record['derivations'][0]['forms'],record)
    base=audited_active_core(new['shared_leaf'])
    if tuple(base['selected'])!=tuple(case['selected']):raise ValueError('fresh source integer cube has different zeros')
    inverse=inverse_expressions(n,record['derivations'][0])
    expected={transfer_root(form,inverse) for form in root_census['root_functions']}
    reverse=lambda w:sum((w>>i&1)<<(n-1-i) for i in range(n))
    roots,proof=enumerate_roots(tuple(map(reverse,case['selected'])),n)
    actual={(c,tuple(reversed(row))) for c,row in roots}
    actual={min(form,(1-form[0],tuple(-v for v in form[1]))) for form in actual}
    if actual!=expected:raise ValueError('independent reversed spectral root census differs from unimodular transport')
    result=dict(format='cryptoqubo.independent-spectral-root-transport.v1',status='complete_root_census_transport_and_reverse_replay_verified',
        old_reference_sha256=hashlib.sha256(old_reference.read_bytes()).hexdigest(),
        new_reference_sha256=hashlib.sha256(new_reference.read_bytes()).hexdigest(),
        root_census_sha256=hashlib.sha256(census.read_bytes()).hexdigest(),root_count=len(actual),
        decoder_identity_replay=decoder,source_integer_cube=base['independent_active_cube_audit'],
        reversed_coordinate_spectral_proof=proof,all_integer_root_classes_equal_up_to_complement=True,
        public_catalog_mutated=False,uniform_linear_compiler_proved=False,seconds=time.monotonic()-started)
    atomic_json(output,result);print(dict(status=result['status'],roots=len(actual),seconds=result['seconds']),flush=True);return result


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for name in ('old-reference','new-reference','construction','census','output'):p.add_argument('--'+name,type=Path,required=True)
    a=p.parse_args();run(a.old_reference,a.new_reference,a.construction,a.census,a.output)
