"""Original-environment full integer cube audit of an isolated CP-SAT point."""
from pathlib import Path
import argparse,hashlib,json,sys
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:sys.path.insert(0,str(ROOT))
from scripts.solve_integer_box_cp_sat import check_delta
from scripts.recover_catalog_zero_lattice import profile_case,verify_actual_units
from scripts.polish_streaming_fixed_leaf import side_residues,separate,score,features,atomic_json


def run(profile_path,box_path,candidate,output):
    profile=json.loads(profile_path.read_text());saved=json.loads(candidate.read_text());case,L,R=profile_case(profile)
    if saved['status']!='integer_box_point_REQUIRES_independent_full_cube_audit' or saved['source_box_sha256']!=hashlib.sha256(box_path.read_bytes()).hexdigest():raise ValueError('source-bound integer point required')
    with np.load(box_path,allow_pickle=False) as f:
        meta=json.loads(str(f['metadata']));F=f['F'];Z=f['Z'];base=f['base'];lower=f['lower'];radius=int(f['radius'])
    if meta['profile_sha256']!=hashlib.sha256(profile_path.read_bytes()).hexdigest() or meta['case']!=json.loads(json.dumps(case)):raise ValueError('profile and box geometry differ')
    _,freshZ=features(case['selected'],case['width'])
    if not np.array_equal(freshZ,Z):raise ValueError('exported zero equations differ from actual teacher')
    q=check_delta(F,Z,lower,base,saved['integer_delta'],radius)
    if any(type(v)is not int for v in saved['coefficients']) or tuple(saved['coefficients'])!=q or max(map(abs,q))>=max(map(abs,profile['source_coefficients'])):raise ValueError('strict exact integer coefficient gain required')
    m=case['modulus'];n=case['width'];left,right=side_residues(L,m),side_residues(R,m);bad,audit=separate(q,left,right,m,1,exact=True)
    if bad or audit['status']!='verified':raise ValueError('CP-SAT repair failed independent entire integer cube')
    audit.update(integer_arithmetic=True,assignments=1<<n);pairs=verify_actual_units(case,q,audit)
    zeros=tuple((w&((1<<len(L))-1),w>>len(L),0) for w in audit['all_zero_words']);entry=(len(L),len(R),L,R,(),zeros,list(q),[])
    result=dict(format='cryptoqubo.independent-native-CP-SAT-prime-repair.v1',status='verified_conditioned_prime_gain_REQUIRES_independent_replay',
        modulus=m,case=case,profile_sha256=meta['profile_sha256'],source_catalog_sha256=profile['catalog_sha256'],
        coefficients=q,legacy_entry=entry,actual_score=score(q),integer_audit=audit,all_unit_pairs=len(pairs),
        source_box_sha256=saved['source_box_sha256'],candidate_sha256=hashlib.sha256(candidate.read_bytes()).hexdigest(),
        all_exported_integer_rows_and_full_native_cube_checked=True,global_optimality_NOT_claimed=True,
        public_modular_catalog_mutated=False,uniform_linear_compiler_proved=False)
    atomic_json(output,result);print(dict(modulus=m,score=score(q),unit_pairs=len(pairs),status=result['status']),flush=True);return result


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for name in('profile','box','candidate','output'):p.add_argument('--'+name,type=Path,required=True)
    a=p.parse_args();run(a.profile,a.box,a.candidate,a.output)
