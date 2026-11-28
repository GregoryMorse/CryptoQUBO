"""Change only a candidate's comparison snapshot, preserving its provenance.

Immutable producer inputs are hash-checked, literal decoder ports must match,
and the complete integer cube is replayed before a fresh independent audit.
The original candidate is never rewritten or claimed to use the new catalog.
"""
from pathlib import Path
import argparse,hashlib,json,sys
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT)not in sys.path:sys.path.insert(0,str(ROOT))
from sat_qubo.modular_cache import load_modular_cache
from scripts.polish_streaming_fixed_leaf import atomic_json,side_residues,separate,score
from scripts.verify_metric_prime_gain import run as independent_audit


def same_ports(original,current):
    if (original[:5]!=current[:5]or original[7]or current[7]
            or original[0]+original[1]>20):
        raise ValueError('only unchanged zero-auxiliary radix ports may be rebased')


def run(candidate,source_catalog,target_catalog,output,audit_output=None):
    sha=lambda p:hashlib.sha256(p.read_bytes()).hexdigest()
    if output.exists()or(audit_output is not None and audit_output.exists()):
        raise ValueError('fresh immutable rebase outputs required')
    d=json.loads(candidate.read_bytes());p=d['modulus'];key=(p,1,False)
    if(d.get('format')!='cryptoqubo.inequality-metric-prime-recovery.v1'
       or d.get('status')!='integer_prime_metric_HIT_REQUIRES_independent_replay'
       or d.get('catalog_sha256')!=sha(source_catalog)
       or d.get('left_offset',0)or d.get('right_offset',0)or d.get('auxiliary_bits')):
        raise ValueError('source-bound zero-offset verified integer candidate required')
    original=load_modular_cache(source_catalog)[key];current=load_modular_cache(target_catalog)[key]
    same_ports(original,current)
    if list(current[2])!=d['left_basis']or list(current[3])!=d['right_basis']:
        raise ValueError('candidate differs from literal catalog decoder')
    bad,audit=separate(d['coefficients'],side_residues(current[2],p),
        side_residues(current[3],p),p,1,exact=True)
    if bad or audit['status']!='verified':raise ValueError('complete candidate replay failed')
    d.update(catalog_sha256=sha(target_catalog),baseline_score=score(current[6]),
        comparison_rebase=dict(original_candidate_sha256=sha(candidate),
            original_catalog_sha256=sha(source_catalog),comparison_catalog_sha256=sha(target_catalog),
            original_candidate_not_mutated=True,literal_ports_unchanged=True,
            new_complete_cube_integer_audit=audit))
    atomic_json(output,d)
    if audit_output is not None:independent_audit(output,target_catalog,audit_output)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for name in('candidate','source-catalog','target-catalog','output'):
        p.add_argument('--'+name,type=Path,required=True)
    p.add_argument('--audit-output',type=Path);a=p.parse_args()
    run(a.candidate,a.source_catalog,a.target_catalog,a.output,a.audit_output)
