"""Independent complete integer audit of an unchanged-radix prime gain.

Use streaming direct energies,then a different reversed-coordinate half-cube
oracle. Rebuild EVERY actual raw zero minterm,check every semantic unit pair,
and recheck both complete residue interfaces. No catalog is modified.
"""
from pathlib import Path
import argparse,hashlib,json,sys
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT)not in sys.path:sys.path.insert(0,str(ROOT))
from scripts.recover_catalog_zero_lattice import profile_case
from scripts.polish_streaming_fixed_leaf import side_residues,separate,atomic_json
from scripts.search_routed_copy_inverse_leaf import HalfCubeOracle
from sat_qubo.integer_qubo_rechart import permute_qubo_coordinates
from sat_qubo.shared_inverse_leaf import metrics
from sat_qubo.modular_cache import load_modular_cache
from scripts.generate_qubo_mod_cache import cache_entry_score


def run(profile_path,candidate,catalog,output):
    profile=json.loads(profile_path.read_text());saved=json.loads(candidate.read_text());case,L,R=profile_case(profile);n=case['width'];m=case['modulus']
    if (saved['status']!='verified_conditioned_prime_gain_REQUIRES_independent_replay'or saved['case']!=json.loads(json.dumps(case))
            or saved['profile_sha256']!=hashlib.sha256(profile_path.read_bytes()).hexdigest()
            or profile['catalog_sha256']!=hashlib.sha256(catalog.read_bytes()).hexdigest()):
        raise ValueError('profile,candidate,and immutable catalog bindings differ')
    original=load_modular_cache(catalog)[m,1,False];q=tuple(saved['coefficients'])
    if tuple(original[6])!=tuple(profile['source_coefficients'])or tuple(original[2])!=L or tuple(original[3])!=R:
        raise ValueError('source catalog geometry or polynomial changed')
    if (len(q)!=n*(n+1)//2+1 or any(type(v)is not int for v in q)or sum(map(abs,q))>=1<<50):
        raise ValueError('finite exact integer coefficient vector required')
    left,right=side_residues(L,m),side_residues(R,m)
    if set(map(int,left))!=set(range(m))or set(map(int,right))!=set(range(m)):raise ValueError('radix interface incomplete')
    bad,source_audit=separate(tuple(original[6]),left,right,m,1,exact=True)
    if bad or source_audit['status']!='verified':raise ValueError('source direct integer cube failed')
    source_audit.update(integer_arithmetic=True,assignments=1<<n)
    bad,audit=separate(q,left,right,m,1,exact=True)
    if bad or audit['status']!='verified':raise ValueError('candidate direct integer cube failed')
    audit.update(integer_arithmetic=True,assignments=1<<n)
    order=tuple(reversed(range(n)));reverse=dict(case,left_weights=tuple(reversed(case['left_weights'])),right_weights=tuple(reversed(case['right_weights'])))
    bad,reversed_audit=HalfCubeOracle(reverse).scan(permute_qubo_coordinates(q,order),exact=True)
    flip=lambda w:sum((w>>i&1)<<(n-1-i)for i in range(n))
    if bad or reversed_audit['status']!='verified'or set(map(flip,audit['all_zero_words']))!=set(reversed_audit['all_zero_words']):
        raise ValueError('independent reversed-coordinate cube differs')
    pairs=set(audit['witnesses'][i][0]for i in range(len(audit['witnesses'])))
    if pairs!={(a,pow(a,-1,m))for a in range(1,m)}:raise ValueError('new polynomial misses semantic unit pairs')
    minterms=tuple((w&((1<<len(L))-1),w>>len(L),0)for w in audit['all_zero_words'])
    entry=(len(L),len(R),L,R,(),minterms,list(q),[])
    if json.loads(json.dumps(entry))!=saved['legacy_entry']or cache_entry_score(entry)>=cache_entry_score(original):
        raise ValueError('actual all-zero entry differs or is not a catalog improvement')
    quality=metrics(dict(variables=n,coefficients=q,left_weights=case['left_weights'],right_weights=case['right_weights']))
    result=dict(format='cryptoqubo.independent-conditioned-prime-gain.v1',status='complete_integer_prime_leaf_independently_verified',
        modulus=m,k=1,profile_sha256=hashlib.sha256(profile_path.read_bytes()).hexdigest(),
        candidate_sha256=hashlib.sha256(candidate.read_bytes()).hexdigest(),source_catalog_sha256=profile['catalog_sha256'],
        original_entry=original,legacy_entry=entry,metrics=quality,source_direct_integer_audit=source_audit,
        direct_integer_audit=audit,reversed_integer_audit=reversed_audit,unit_pairs=len(pairs),
        both_full_residue_interfaces_recomputed=True,all_actual_zero_minterms_rebuilt=True,
        all_original_variables_counted=True,auxiliary_bits=0,unchanged_disjoint_radices=True,
        public_catalog_mutated=False,global_coefficient_optimality_NOT_claimed=True,uniform_linear_compiler_proved=False)
    atomic_json(output,result);print(dict(modulus=m,variables=n,**quality),flush=True);return result


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for name in ('profile','candidate','catalog','output'):p.add_argument('--'+name,type=Path,required=True)
    a=p.parse_args();run(a.profile,a.candidate,a.catalog,a.output)
