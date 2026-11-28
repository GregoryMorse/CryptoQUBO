"""Independently verify a coarsened exact family certificate without a new LP."""
from pathlib import Path
import argparse,hashlib,json,sys
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT)not in sys.path:sys.path.insert(0,str(ROOT))
from compiler.signature_certificate_coarsening import terminal_count_coarsening,push_certificate
from compiler.count_face_quotient import verify_signature_certificate,certify_free_orbit_validity
from scripts.polish_streaming_fixed_leaf import atomic_json


def run(fine_path,coarse_path,output):
    if output.exists():raise ValueError('fresh transferred certificate output required')
    fine=json.loads(fine_path.read_bytes());coarse=json.loads(coarse_path.read_bytes())
    k=fine['prefix_bits'];signature=coarse['finite_signature'];maximum=signature['maximum_label']
    if k!=signature['prefix_bits']:raise ValueError('prefix changed')
    verdict=verify_signature_certificate(fine['exact_certificate'],fine['decoder'],k,
        fine['source_selected_zero_words'],fine['maximum_count'],fine['finite_signature'])
    lookup=terminal_count_coarsening(fine['finite_signature'],signature)
    certificate=push_certificate(fine['exact_certificate'],k,lookup)
    zeros=coarse['complete_good_zero_words'];allowed=set(zeros)
    mapped=lambda word:(word&((1<<k)-1))|(lookup[word>>k]<<k)
    if {mapped(w)for w in fine['source_selected_zero_words']}!=allowed:
        raise ValueError('coarsening did not preserve the complete required source witness chart')
    verified=verify_signature_certificate(certificate,coarse['decoder'],k,zeros,maximum,signature)
    report=dict(format='cryptoqubo.coarsened-joint-signature-obstruction.v1',
        status='joint_signature_family_exactly_excluded_by_refinement_certificate',
        fine_source=fine_path.as_posix(),fine_sha256=hashlib.sha256(fine_path.read_bytes()).hexdigest(),
        coarse_source=coarse_path.as_posix(),coarse_sha256=hashlib.sha256(coarse_path.read_bytes()).hexdigest(),
        prefix_bits=k,maximum_count=maximum,finite_signature=signature,decoder=coarse['decoder'],
        source_selected_zero_words=zeros,coarsening_map=lookup,exact_certificate=certificate,
        fine_exact_replay=verdict,independent_scalar_replay=verified,
        free_modes=certify_free_orbit_validity(coarse['decoder'],k+maximum.bit_length()),
        solver_used=False,public_catalog_mutated=False,
        other_decoders_or_zero_charts_NOT_excluded=True)
    atomic_json(output,report);print(report['status'],signature['retained_native_axes'],flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for name in('fine','coarse','output'):p.add_argument('--'+name,type=Path,required=True)
    a=p.parse_args();run(a.fine,a.coarse,a.output)
