"""Convert an exact joint CP point to a native integer-root carry certificate.

Rebuild ALL affine ranges,raw carry parity,and native coefficients. No CP
status flag authorizes catalog admission. Complete modular composition and
the independent dictionary-monomial proof must still run after this step.
"""
from pathlib import Path
import argparse,hashlib,json,sys
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT)not in sys.path:sys.path.insert(0,str(ROOT))
from scripts.probe_promoted_orbit_carry_cells import promoted_geometry
from scripts.profile_composed_next_carry import composed_base_identity
from scripts.compile_conditional_promoted_carry import audit_integer_count_care
from compiler.affine_root_qubo import adjacent_root_penalty
from scripts.polish_streaming_fixed_leaf import atomic_json


def run(problem,candidate,output,*,allow_reproduction=False):
    saved=json.loads(candidate.read_text())
    if saved['source_problem_sha256']!=hashlib.sha256(problem.read_bytes()).hexdigest()or saved['status']!='integer_affine_count_carry_candidate_REQUIRES_native_compilation':raise ValueError('source-bound exact joint candidate required')
    with np.load(problem,allow_pickle=False)as f:A=f['A'];meta=json.loads(str(f['metadata']))
    if meta['control']:raise ValueError('toy controls are not modular carry certificates')
    source=ROOT/meta['source'];carry=ROOT/meta['carry'];data=json.loads(source.read_text());old=json.loads(carry.read_text())
    if(hashlib.sha256(source.read_bytes()).hexdigest()!=meta['source_sha256']or hashlib.sha256(carry.read_bytes()).hexdigest()!=meta['carry_sha256']
            or composed_base_identity(data['parent_base'])!=composed_base_identity(old['parent_base'])):raise ValueError('actual source parent/carry changed')
    g=promoted_geometry(data['parent_base']);n=data['inputs'];words=data['input_words'];k=saved['best_cells']
    if(type(k)is not int or not 1<=k<=len(old['cells'])or (k>=len(old['cells'])and not allow_reproduction)
            or len(saved['integer_affine_forms'])!=k or tuple(words)!=tuple(g['words'])):raise ValueError('strict actual carry count improvement required')
    forms=[];parity=np.zeros(len(words),dtype=np.int64);q=[0]*((n+k)*(n+k+1)//2+1)
    for j,coeff in enumerate(saved['integer_affine_forms']):
        if len(coeff)!=n+1 or any(type(v)is not int for v in coeff)or sum(map(abs,coeff))>=1<<30:raise ValueError('literal bounded integer count form required')
        S=A@np.asarray(coeff,dtype=np.int64)
        if np.any(S<0)or np.any(S>3):raise ValueError('actual complete care count range failed')
        forms.append((coeff[0],tuple(coeff[1:])));parity^=S//2
        row=[*coeff[1:],*([0]*k)];row[n+j]=-2;term=adjacent_root_penalty(coeff[0],row);q=[a+b for a,b in zip(q,term)]
    raw=np.asarray([g['carry']>>i&1 for i in range(len(words))],dtype=np.int64);phase=tuple(saved['affine_phase'])
    if len(phase)!=n+1 or any(type(v)is not int or v not in(0,1)for v in phase)or not np.array_equal((A@np.asarray(phase))%2,raw^parity):raise ValueError('actual arithmetic phase differs from joint point')
    sparse=[(w,int(parity[i]))for i,w in enumerate(words)];audit=audit_integer_count_care(tuple(q),n,k,forms,sparse)
    result=dict(format='cryptoqubo.joint-affine-count-native-carry.v1',status='verified_composed_root_carry_REQUIRES_compilation',
        source_problem_sha256=saved['source_problem_sha256'],candidate_sha256=hashlib.sha256(candidate.read_bytes()).hexdigest(),
        reference_sha256=old['reference_sha256'],parent_carry_sha256=old['parent_carry_sha256'],parent_proof_sha256=old['parent_proof_sha256'],
        parent_base=data['parent_base'],outputs=k,cells=[dict(kind='integer_count_0_to_3',form=form)for form in forms],
        cell_record=dict(input_axes=list(range(n)),outputs=k,affine_phase=phase,integer_cell=dict(coefficients=q),
            nonnegative_integer_count_sum=forms,balance_top_phase=True,parity_by_live_pattern=sparse),integer_carry_audit=audit,
        strict_cell_count_improvement=k<len(old['cells']),reproduction_control_NOT_catalog_gain=allow_reproduction,
        public_modular_catalog_mutated=False,uniform_linear_compiler_proved=False)
    atomic_json(output,result);print(dict(status=result['status'],outputs=k,strict_improvement=k<len(old['cells'])),flush=True);return result


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for name in('problem','candidate','output'):p.add_argument('--'+name,type=Path,required=True)
    p.add_argument('--allow-reproduction',action='store_true');a=p.parse_args();run(a.problem,a.candidate,a.output,allow_reproduction=a.allow_reproduction)
