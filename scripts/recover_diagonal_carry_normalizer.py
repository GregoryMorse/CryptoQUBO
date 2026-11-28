"""Exact recovery when output-dependent coefficients are already integral.

Output gradients determine the Boolean thresholds. Solve only the old-input
quadratic normalizer on all actual care rows using an exact rational minor.
Unrelated fractional parent-zero noise is discarded rather than rounded.
The result remains conditional until off-parent positivity is proved.
"""
from pathlib import Path
from itertools import combinations
import argparse,hashlib,json,sys,time,math
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT)not in sys.path:sys.path.insert(0,str(ROOT))
from scripts.synthesize_projected_rank_carry_cells import care_geometry
from scripts.quadratic_teacher_rank_screen import modular_rank_certificate
from scripts.solve_streamed_carry_codebook import CareOutputOracle
from scripts.polish_streaming_fixed_leaf import features,atomic_json


def run(source,numeric,output):
    from sympy import Matrix,ZZ
    from sympy.polys.matrices import DomainMatrix
    started=time.monotonic();data=json.loads(source.read_text());saved=json.loads(numeric.read_text());index=saved['case_index']
    if saved['source_sha256']!=hashlib.sha256(source.read_bytes()).hexdigest()or saved['status']!='numeric_full_care_feasible_NOT_integer':
        raise ValueError('source-bound complete numeric care-feasible point required')
    record,teacher,target=care_geometry(data,index);n=data['inputs'];k=data['outputs'];width=n+k;point=saved['numeric_coefficients']
    pairs={ij:width+j for j,ij in enumerate(combinations(range(width),2))};q=[0]*(width*(width+1)//2+1)
    positions=[*range(n,width),*(p for ij,p in pairs.items()if ij[1]>=n)]
    for p in positions:
        if abs(point[p]-round(point[p]))>1e-6:raise ValueError('non-integral output block requires a different exact recovery')
        q[p]=round(point[p])
    if any(q[p]for ij,p in pairs.items()if ij[0]>=n):raise ValueError('diagonal-output recovery requires no output/output interactions')
    words=data['input_words'];codes=record['output_codes'];B,F=features(words,n);F=F.astype(np.int64)
    J=np.asarray([[q[pairs[i,n+j]]for j in range(k)]for i in range(n)],dtype=np.int64)
    gradients=B.astype(np.int64)@J+np.asarray(q[n:width]);Y=np.asarray([[code>>j&1 for j in range(k)]for code in codes],dtype=np.int64)
    gap=(1-2*Y)*gradients
    if np.min(gap)<1:raise ValueError('rounded gradients do not strictly enforce the chosen teacher bits')
    rhs=-np.sum(Y*gradients,axis=1);minor=modular_rank_certificate(F);rows=minor['row_indices'];cols=minor['column_indices']
    M=DomainMatrix.from_Matrix(Matrix(F[np.ix_(rows,cols)].tolist())).convert_to(ZZ)
    R=DomainMatrix.from_Matrix(Matrix(rhs[rows].tolist())).convert_to(ZZ)
    numerator,denominator=M.solve_den(R);nums=[int(v)for v in numerator.to_Matrix()];D=int(denominator)
    if D<0:nums=[-v for v in nums];D=-D
    divisor=math.gcd(D,*nums);D//=divisor;nums=[v//divisor for v in nums]
    if sum(map(abs,nums))+D*sum(map(abs,q))>=2**54:raise ValueError('finite exact integer energy envelope exceeded')
    coefficients=np.zeros(F.shape[1],dtype=np.int64);coefficients[cols]=nums
    if np.any(F@coefficients-D*rhs):raise ValueError('rational minor fit does not extend to every actual input row')
    full=[D*v for v in q];input_positions=[*range(n),*(pairs[i,j]for i,j in combinations(range(n),2)),len(q)-1]
    for p,v in zip(input_positions,coefficients):full[p]=int(v)
    common=math.gcd(*full);full=[v//common for v in full]
    oracle=CareOutputOracle(data,index);energy=oracle.energies(full,integer=True)
    if np.any(energy-oracle.rhs<0)or any(energy[i,c]for i,c in enumerate(codes)):raise ValueError('complete exact care verification failed')
    lower=full[-1]+sum(v for v in full[:-1]if v<0)
    report=dict(format='cryptoqubo.exact-diagonal-output-carry-recovery.v1',status='verified_exact_integer_conditional_carry_NOT_leaf',
        source_sha256=hashlib.sha256(source.read_bytes()).hexdigest(),numeric_sha256=hashlib.sha256(numeric.read_bytes()).hexdigest(),case_index=index,
        integer_cell=dict(coefficients=full,maxQ=max(map(abs,full)),NNZ=sum(v!=0 for v in full),L1=sum(map(abs,full)),
            complete_assignments=int(energy.size),all_chosen_codes_zero=True,all_wrong_parity_gap_at_least1=True,
            rigorous_off_parent_lower_bound=lower,safe_parent_multiplier=max(1,1-lower)),
        exact_normalizer_rank=minor['rank'],exact_normalizer_denominator=D,
        unimplemented_output_gates_NOT_assumed=True,off_parent_domain_proof_STILL_REQUIRED=True,
        cell_record=dict(source=data['source'],input_axes=tuple(range(n)),outputs=k,affine_phase=record['phase'],
            integer_cell=dict(coefficients=full),balance_top_phase=True,parity_by_live_pattern=tuple(target.items())),
        public_catalog_mutated=False,uniform_linear_compiler_proved=False,seconds=time.monotonic()-started)
    atomic_json(output,report);print({k:report[k]for k in('status','case_index','exact_normalizer_rank','exact_normalizer_denominator','seconds')},flush=True)
    print({k:report['integer_cell'][k]for k in('maxQ','NNZ','L1','safe_parent_multiplier')},flush=True);return report


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for name in('source','numeric','output'):p.add_argument('--'+name,type=Path,required=True)
    a=p.parse_args();run(a.source,a.numeric,a.output)
