"""Screen every one/two-root unimodular basis change from a spectral census.

Coordinate literals are part of the complete pool,so one-coordinate changes
are included as pairs with an unchanged literal. Count all matching decoder
geometries; materialize only a bounded best set. Arithmetic retirement is
NOT a QUBO feasibility certificate. Non-retiring charts admit domain repair.
"""
from pathlib import Path
import argparse,hashlib,json,sys,time

ROOT=Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:sys.path.insert(0,str(ROOT))
from scripts.rechart_pair_port_cells import port_hits,port_descriptor
from scripts.rechart_pair_zero_cells import chart_columns,descriptor_record
from scripts.verify_collective_release_rechart import verify_record
from scripts.polish_streaming_fixed_leaf import atomic_json


def run(reference,roots_path,output,*,maximum_counted=39,maximum_cases=256,maximum_root_coefficient=2):
    started=time.monotonic();frozen=json.loads(reference.read_text());census=json.loads(roots_path.read_text());base=frozen['case']
    if (census['status']!='complete_exact_integer_affine_root_enumeration' or census['case']!=base
            or census['reference_sha256']!=hashlib.sha256(reference.read_bytes()).hexdigest()):raise ValueError('matching complete spectral root census required')
    forms=tuple((c,tuple(row)) for c,row in census['root_functions']);columns=chart_columns(base,forms);unique={};raw=0;hist={}
    for pair,pivots,count in port_hits(base,forms,maximum_counted=maximum_counted,allow_retirement=True,
            maximum_root_coefficient=maximum_root_coefficient):
        raw+=1;key,score,derivation=port_descriptor(base,forms,columns,pair,pivots,allow_retirement=True)
        if score!=count:raise ValueError('scalar/vector port costs differ')
        if key in unique:continue
        hist[score]=hist.get(score,0)+1;unique[key]=(score,derivation)
        if len(unique)>20000:raise ValueError('finite20000matching decoder guard reached,NOT exhaustive completion')
    ranked=sorted(unique.items(),key=lambda item:(item[1][0],bool(item[1][1]['retired_axes']),
        sum(bool(v) for _,row in item[1][1]['forms'] for v in row),item[0]))
    records=[descriptor_record(base,key,score,derivation) for key,(score,derivation) in ranked[:maximum_cases]]
    audits=[verify_record(base,r['derivations'][0]['forms'],r) for r in records]
    constructive=[r for r in records if not r['derivations'][0]['retired_axes']]
    report=dict(format='cryptoqubo.complete-root-basis-rechart.v1',status='complete_finite_decoder_census_NOT_QUBO_feasibility',
        source_case=base,source_face_sha256=hashlib.sha256(reference.read_bytes()).hexdigest(),
        reference_sha256=hashlib.sha256(reference.read_bytes()).hexdigest(),root_census_sha256=hashlib.sha256(roots_path.read_bytes()).hexdigest(),
        root_functions=len(forms),root_pairs=len(forms)*(len(forms)-1)//2,
        all_one_two_unimodular_root_basis_changes_screened=True,maximum_counted=maximum_counted,
        raw_derivations=raw,total_unique_matching_geometries=len(unique),count_histogram=hist,
        cases=records,materialized_case_limit=maximum_cases,all_matching_geometries_materialized=len(records)==len(unique),
        permutation_distinct_compact_charts=len(records),decoder_replays=audits,
        constructive_nonretiring_materialized=len(constructive),public_catalog_mutated=False,
        uniform_linear_compiler_proved=False,seconds=time.monotonic()-started)
    atomic_json(output,report)
    atomic_json(output.with_name(output.stem+'_constructive.json'),dict(report,cases=constructive,
        permutation_distinct_compact_charts=len(constructive),all_matching_geometries_materialized=False))
    print(dict(status=report['status'],geometries=len(unique),histogram=hist,constructive=len(constructive),seconds=report['seconds']),flush=True)
    return report


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for name in ('reference','roots','output'):p.add_argument('--'+name,type=Path,required=True)
    p.add_argument('--maximum-counted',type=int,default=39);p.add_argument('--maximum-cases',type=int,default=256)
    p.add_argument('--maximum-root-coefficient',type=int,default=2);a=p.parse_args()
    run(a.reference,a.roots,a.output,maximum_counted=a.maximum_counted,maximum_cases=a.maximum_cases,maximum_root_coefficient=a.maximum_root_coefficient)
