"""Independent reversed-coordinate cube and scalar binding proof of partial primal."""
from pathlib import Path
import argparse
import hashlib
import json
import sys
import time
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:sys.path.insert(0,str(ROOT))
from sat_qubo.shared_inverse_leaf import restrict_coefficients
from scripts.polish_streaming_fixed_leaf import atomic_json
from scripts.search_routed_copy_inverse_leaf import HalfCubeOracle
from scripts.probe_promoted_orbit_parent_band import audited_active_core
from scripts.verify_scalar_zero_face_exclusion import integer_energy


def reverse_word(word,width):return sum((word>>i&1)<<(width-1-i) for i in range(width))


def run(source,face_proof,direction,primal,output):
    started=time.monotonic();face=json.loads(face_proof.read_text());saved=json.loads(source.read_text())
    d=json.loads(direction.read_text());p=json.loads(primal.read_text())
    if (p['source_face_sha256']!=hashlib.sha256(face_proof.read_bytes()).hexdigest()
            or p['source_sha256']!=hashlib.sha256(source.read_bytes()).hexdigest()):raise ValueError('different frozen source/face')
    base=audited_active_core(saved['shared_leaf'],deadline=started+60);n=base['width'];den=p['denominator'];factor=p['domination']['multiplier']
    old=tuple(base['seed']);delta=tuple(d['native_quadratic_direction']['coefficients']);q=tuple(p['numerator_coefficients'])
    if den!=16 or q!=tuple(factor*a+b for a,b in zip(old,delta)):raise ValueError('numerator is not the exact source/direction combination')
    reversed_case=dict(base,left_weights=tuple(reversed(base['left_weights'])),right_weights=tuple(reversed(base['right_weights'])))
    aliases=tuple((n-1-i,0,1) for i in range(n));reverse_q=restrict_coefficients(q,aliases,n)
    bad,audit=HalfCubeOracle(reversed_case).scan(reverse_q,exact=True,deadline=started+60)
    if bad is None or bad or audit['status']!='verified' or audit['minimum_invalid_energy']<den:
        raise ValueError('reversed full-cube integer audit failed or expired')
    original_zeros=sorted(reverse_word(w,n) for w in audit['all_zero_words'])
    if original_zeros!=p['exact_numerator_cube_audit']['all_zero_words']:raise ValueError('reversed complete zero set differs')
    released=p['released_words'];kept=p['retained_zero_words']
    if any(integer_energy(q,w,n)!=den for w in released) or any(integer_energy(q,w,n) for w in kept):
        raise ValueError('independent scalar normalized release/retention energies differ')
    if set(original_zeros)!=set(kept):raise ValueError('partial primal has an unreported extra zero')
    witness=p['domination']['binding_word'];w=witness['word'];e=integer_energy(old,w,n);change=integer_energy(delta,w,n)
    x=(base['left_offset']+sum(c*(w>>i&1) for i,c in enumerate(base['left_weights'])))%base['modulus']
    y=(base['right_offset']+sum(c*(w>>i&1) for i,c in enumerate(base['right_weights'])))%base['modulus']
    bound=int(x*y%base['modulus']!=1)
    if not e>0 or (factor-1)*e+change>=den*bound or factor*e+change<den*bound:
        raise ValueError('minimal integer domination binding witness is wrong')
    labels={(base['right_offset']+sum(c*(w>>i&1) for i,c in enumerate(base['right_weights'])))%(base['modulus']//8) for w in original_zeros}
    result=dict(format='cryptoqubo.independent-partial-escape-primal.v1',status='verified_partial_primal_NOT_complete_leaf',
        assignments_reversed=1<<n,minimum_invalid_numerator_energy=audit['minimum_invalid_energy'],
        normalized_invalid_gap=[int(audit['minimum_invalid_energy']),den],kept_zeros=len(kept),released_zeros=len(released),
        actual_prefix_coverage=len(labels),missing_prefixes=sorted(set(range(1,base['modulus']//8,2))-labels),
        minimum_integer_lambda=factor,scalar_binding_word=dict(word=w,old_energy=e,direction_energy=change,invalid_bound=bound),
        coordinatewise_numerator_identity_verified=True,complete_zero_set_identical=True,
        public_catalog_mutated=False,seconds=time.monotonic()-started)
    atomic_json(output,result);print(result,flush=True);return result


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for name in ('source','face-proof','direction','primal','output'):p.add_argument('--'+name,type=Path,required=True)
    a=p.parse_args();run(a.source,a.face_proof,a.direction,a.primal,a.output)
