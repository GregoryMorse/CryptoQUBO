"""Independently rebuild retained-count models from literal care and teacher data.

No exporter,geometry constructor,or count-search result is trusted for the
care,teacher,minor bounds,quadratic products,or retained linear terms.
Solver-reported CP UNSAT remains solver-reported,not an independent proof.
"""
from pathlib import Path
from itertools import combinations
import argparse,hashlib,json,sys,time
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT)not in sys.path:sys.path.insert(0,str(ROOT))
from scripts.verify_full_retained_fanout_bank import echelon,remainder,column
from scripts.polish_streaming_fixed_leaf import atomic_json


def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()


def source_case(base):
    source=base/'round902/atoms7.json';problem=base/'round970/root_problem.npz';carry=base/'round948/carry8.json';technology=base/'round1025/enriched_costs.npz'
    data=json.loads(source.read_text());known=json.loads(carry.read_text());seed=json.loads((base/'round1026/mip.json').read_text())['known_seed_indices']
    A=np.asarray([[1,*(int(w)>>j&1 for j in range(data['inputs']))]for w in data['input_words']],dtype=np.int64)
    pub=[]
    for cell in known['cells']:
        pieces=[cell['form']]if cell['kind']=='integer_count_0_to_3'else cell['forms']
        pub.append([sum(c for c,_ in pieces),*(sum(row[j]for _,row in pieces)for j in range(A.shape[1]-1))])
    pub=np.asarray(pub,dtype=np.int64)
    with np.load(technology,allow_pickle=False)as f:tech=f['scalar_forms'][seed]
    with np.load(problem,allow_pickle=False)as f:N=f['inverse'];minor=f['minor_rows']
    if not np.array_equal(N@A[minor],np.eye(len(N),dtype=np.int64)):raise ValueError('literal source care and parent inverse differ')
    return dict(A=A,N=N,minor=minor,pub=pub,tech=tech,carry=np.asarray(data['carry_bits'],dtype=np.int64),
        source_sha256=sha(source),problem_sha256=sha(problem),carry_sha256=sha(carry),technology_bank_sha256=sha(technology))


def audit(path,case):
    with np.load(path,allow_pickle=False)as f:a={k:f[k]for k in f.files if k!='metadata'};meta=json.loads(str(f['metadata']))
    if meta.get('control'):raise ValueError('use actual-source auditor only for actual-source models')
    for key in('source_sha256','problem_sha256','carry_sha256','technology_bank_sha256'):
        if meta[key]!=case[key]:raise ValueError('model source hash changed')
    label=meta.get('retained_teacher')
    if label=='published_exact_count_outputs':forms=case['pub'];selection='published'
    elif label=='phase_equivalent_technology_count_outputs':forms=case['tech'];selection='technology'
    elif label and label.startswith('hybrid_published_technology:'):
        mix=int(label.split(':',1)[1]);forms=case['pub'].copy()
        for j in range(len(forms)):
            if mix>>j&1:forms[j]=case['tech'][j]
        selection=f'hybrid:{mix}'
    elif label is None:
        if np.array_equal(a['teacher_forms'],case['tech']):forms=case['tech'];selection='legacy_technology_inferred_FROM_exact_forms'
        else:raise ValueError('unlabelled model is not the known legacy teacher')
    else:raise ValueError('unknown exact teacher selection')
    digest=hashlib.sha256(json.dumps(forms.tolist(),separators=(',',':')).encode()).hexdigest()
    if meta.get('retained_teacher_forms_sha256',digest)!=digest:raise ValueError('teacher digest differs')
    A=case['A'];old=A@forms.T//2;mask=meta['removed_mask'];retained=[j for j in range(len(forms))if not(mask>>j&1)];B0=np.column_stack([A,old[:,retained]]);active=np.flatnonzero(np.any(B0!=0,axis=0));B=B0[:,active]
    for key,value in dict(A=A,parent_inverse=case['N'],parent_minor=case['minor'],teacher_forms=forms,old=old,carry=case['carry'],Bfull=B0,active_columns=active).items():
        if not np.array_equal(a[key],value):raise ValueError('submitted model changed '+key)
    M=a['inverse_numerator'];D=int(a['denominator']);rows=a['count_minor']
    if not np.array_equal(M@B[rows],D*np.eye(len(M),dtype=np.int64))or not np.array_equal(a['C_numerator'],B@M):raise ValueError('submitted exact minor or whole care interpolation differs')
    low=[-(3*sum(-int(v)for v in row if v<0)//D)for row in M];high=[3*sum(int(v)for v in row if v>0)//D for row in M]
    if not np.array_equal(a['coefficient_low'],low)or not np.array_equal(a['coefficient_high'],high):raise ValueError('coefficient box is not the exact range-derived box')
    free=echelon(column(A[:,j])for j in range(A.shape[1]));cols=[column(B[:,j])for j in range(1,B.shape[1])]
    quad=[remainder(x&y,free)for x,y in combinations(cols,2)];kept=[j for j,v in enumerate(active)if v>=A.shape[1]];linear=[remainder(column(B[:,j]),free)for j in kept]
    target=remainder(column(np.bitwise_xor.reduce(old[:,[j for j in range(len(forms))if mask>>j&1]],axis=1)),free)
    full=echelon([*quad,*linear]);P=sorted(full);chunks=(len(P)+63)//64
    def pack(v):
        code=sum((v>>p&1)<<j for j,p in enumerate(P));return[(code>>(64*k))&((1<<64)-1)for k in range(chunks)]
    if not np.array_equal(a['quadratic'],np.asarray([pack(v)for v in quad],dtype=np.uint64).reshape(len(quad),chunks)):
        raise ValueError('actual care quadratic tensor differs')
    if not np.array_equal(a['linear'],np.asarray([pack(v)for v in linear],dtype=np.uint64).reshape(len(linear),chunks))or not np.array_equal(a['target'],pack(target))or not np.array_equal(a['retained_coefficient_axes'],kept):
        raise ValueError('retained-linear or target phase quotient differs')
    if len(P)!=meta['quadratic_dimension']:raise ValueError('actual geometry dimension differs')
    return dict(path=str(path),sha256=sha(path),teacher=selection,teacher_forms_sha256=digest,removed_mask=mask,
        coefficient_columns=len(M),minor_denominator=D,quadratic_rank=len(P),all_literal_care_and_exact_model_arrays_rebuilt=True,
        general_QUBO_or_independent_CP_UNSAT_proof_NOT_claimed=True)


def run(base,output,*,seconds=210):
    started=time.monotonic();case=source_case(base);paths=[*sorted((base/'round1049').glob('mask*.npz')),*sorted((base/'round1051').glob('*/*.npz')),
        *sorted((base/'round1053').glob('*/*.npz')),*sorted((base/'round1055').glob('*/*.npz')),*sorted((base/'round1057').glob('*.npz'))]
    result=dict(format='cryptoqubo.independent-retained-count-model-audit.v1',status='model_audit_unfinished',models=[],
        public_modular_catalog_mutated=False,uniform_linear_compiler_proved=False)
    for path in paths:
        if time.monotonic()-started>=seconds:break
        result['models'].append(audit(path,case))
        if len(result['models'])%10==0:atomic_json(output,result)
    result.update(status='all_submitted_finite_retained_count_models_independently_rebuilt'if len(result['models'])==len(paths)else'model_audit_deadline_NOT_invalidation',
        requested_models=len(paths),audited_models=len(result['models']),seconds=time.monotonic()-started);atomic_json(output,result)
    print({k:result[k]for k in('status','audited_models','requested_models','seconds')},flush=True);return result


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--base',type=Path,required=True);p.add_argument('--output',type=Path,required=True);p.add_argument('--seconds',type=float,default=210)
    a=p.parse_args();run(a.base,a.output,seconds=a.seconds)
