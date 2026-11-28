"""Screen root-basis charts AFTER a product-preserving dyadic decoder gauge.

The old affine-identity census did not quotient this freedom:both operands
may move by M/2 times a native coordinate without changing their odd product.
Screen the gauged port cost before truncation,then store BOTH raw and gauged
charts. No QUBO is asserted until a fresh polynomial/interface proof.
"""
from pathlib import Path
import argparse,hashlib,json,sys,time
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT)not in sys.path:sys.path.insert(0,str(ROOT))
from sat_qubo.dyadic_decoder_gauge import normalize_common_half,verify_common_half
from scripts.rechart_pair_port_cells import port_hits,port_descriptor
from scripts.rechart_pair_zero_cells import chart_columns,descriptor_record
from scripts.verify_collective_release_rechart import verify_record
from scripts.polish_streaming_fixed_leaf import atomic_json
from sat_qubo.modular_qubo import _covered_residues


def run(reference,census,output,*,maximum_counted=35,maximum_cases=256):
    started=time.monotonic();saved=json.loads(reference.read_text());roots=json.loads(census.read_text());base=saved['case']
    digest=hashlib.sha256(reference.read_bytes()).hexdigest()
    if roots['case']!=base or roots['reference_sha256']!=digest or roots['status']!='complete_exact_integer_affine_root_enumeration':
        raise ValueError('matching complete finite root census required')
    forms=tuple((c,tuple(row))for c,row in roots['root_functions']);columns=chart_columns(base,forms)
    unique={};hist={};gauge_savings={};rawhits=0
    for pair,pivots,score in port_hits(base,forms,maximum_counted=maximum_counted,allow_retirement=False,common_half_gauge=True):
        rawhits+=1;key,oldscore,d=port_descriptor(base,forms,columns,pair,pivots)
        raw=descriptor_record(base,key,oldscore,d);changed,phase=normalize_common_half(raw['case'])
        if oldscore-sum(phase)!=score:raise ValueError('scalar/vector gauge costs differ')
        if not sum(phase):continue
        case=json.loads(json.dumps(changed));identity=hashlib.sha256(json.dumps(case,sort_keys=True).encode()).hexdigest()
        labels=list(range(base['width']))
        for axis,index in zip(pivots,pair):labels[axis]=base['width']+index
        canonical=(case['left_offset'],case['right_offset'],tuple(sorted(
            (case['left_weights'][j],case['right_weights'][j],columns[labels[axis]])
            for j,axis in enumerate(d['kept_old_axes']))))
        if canonical in unique:continue
        record=dict(id=identity,case=case,target_counted_variables=score,derivations=raw['derivations'],
            pre_gauge_record=raw,common_half_gauge_phase=phase,
            raw_affine_identity_only_before_gauge=True,actual_required_zero_words=len(case['selected']))
        unique[canonical]=record;hist[score]=hist.get(score,0)+1;gauge_savings[sum(phase)]=gauge_savings.get(sum(phase),0)+1
        if len(unique)>20000:raise ValueError('finite20000gauged-geometry guard reached;NOT exhaustive completion')
    ranked=sorted(unique.values(),key=lambda r:(r['target_counted_variables'],r['id']))
    records=ranked[:maximum_cases];audits=[]
    for r in records:
        raw=r['pre_gauge_record'];affine=verify_record(base,raw['derivations'][0]['forms'],raw)
        gauge=verify_common_half(raw['case'],r['case'],r['common_half_gauge_phase']);m=base['modulus']
        for side in ('left','right'):
            high=(m//8,m//4,m//2)
            if side=='left':high=tuple(-v%m for v in high)
            if _covered_residues(m,(r['case'][side+'_offset'],*r['case'][side+'_weights'],*high))!=frozenset(range(m)):
                raise ValueError('gauged full residue interface incomplete')
        audits.append(dict(affine=affine,gauge=gauge,full_residue_interfaces_DP_verified=True))
    report=dict(format='cryptoqubo.common-half-root-basis-census.v1',status='finite_gauged_decoder_census_NOT_QUBO_certificate',
        source_case=base,source_face_sha256=digest,reference_sha256=digest,
        root_census_sha256=hashlib.sha256(census.read_bytes()).hexdigest(),
        all_one_two_nonretiring_root_basis_changes_screened_with_gauge=True,raw_hits=rawhits,
        gauge_improved_geometries=len(unique),count_histogram=hist,saved_port_histogram=gauge_savings,
        cases=records,decoder_replays=audits,all_matching_geometries_materialized=len(records)==len(unique),
        public_catalog_mutated=False,uniform_linear_compiler_proved=False,seconds=time.monotonic()-started)
    atomic_json(output,report);print(dict(geometries=len(unique),histogram=hist,saved_ports=gauge_savings,seconds=report['seconds']),flush=True);return report


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for name in ('reference','census','output'):p.add_argument('--'+name,type=Path,required=True)
    p.add_argument('--maximum-counted',type=int,default=35);p.add_argument('--maximum-cases',type=int,default=256)
    a=p.parse_args();run(a.reference,a.census,a.output,maximum_counted=a.maximum_counted,maximum_cases=a.maximum_cases)
