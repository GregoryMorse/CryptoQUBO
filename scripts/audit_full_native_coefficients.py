"""Independent source/cut/point/dual replay for full quadratic-space searches.

This certifies only submitted finite-domain claims,not global positivity.
"""
from pathlib import Path
from itertools import combinations
import argparse,hashlib,json,sys,time
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT)not in sys.path:sys.path.insert(0,str(ROOT))
from scripts.polish_streaming_fixed_leaf import atomic_json


def design(words,n):
    bits=((np.asarray(words,dtype=np.uint64)[:,None]>>np.arange(n,dtype=np.uint64))&1).astype(np.int64)
    return np.column_stack([bits,*(bits[:,i]*bits[:,j]for i,j in combinations(range(n),2)),np.ones(len(bits),dtype=np.int64)])


def verify_cap_trade(n,zeros,words,cap,proof):
    """Sparse reconstruction of every dual moment;Python integers throughout."""
    d=n*(n+1)//2+1;cut_start=2*d;cap_index=cut_start+len(words);zero_start=cap_index+1
    indices=[i for i,_ in proof['weights']]
    if len(indices)!=len(set(indices)):raise ValueError('repeated dual index')
    total=[0]*(d+1);rhs=0
    for index,weight in proof['weights']:
        if(type(index)is not int or type(weight)is not int or not weight or not 0<=index<zero_start+len(zeros)
                or(index<zero_start and weight>0)):raise ValueError('invalid full-space dual sign/index')
        if index<2*d:
            j=index%d;total[j]+=weight*(-1 if index<d else 1);total[-1]+=weight
        elif index<cap_index:
            row=design([words[index-cut_start]],n)[0]
            for j,value in enumerate(row):total[j]+=weight*int(value)
            rhs+=weight
        elif index==cap_index:total[-1]-=weight;rhs-=weight*cap
        else:
            row=design([zeros[index-zero_start]],n)[0]
            for j,value in enumerate(row):total[j]+=weight*int(value)
    if any(total)or rhs>=0 or rhs!=proof['exact_right_hand_sum']:raise ValueError('full-space exact dual moment contradiction failed')
    return True


def verify_basis_cap_trade(B,n,wrong,cuts,cap,proof):
    B=np.asarray(B,dtype=np.int64);k,d=B.shape;wrong_start=2*d;norm_index=wrong_start+len(wrong);cut_start=norm_index+1;cap_index=cut_start+len(cuts)
    total=[0]*(k+1);rhs=0;indices=[]
    for index,weight in proof['weights']:
        if type(index)is not int or type(weight)is not int or not weight or not 0<=index<=cap_index or weight>0:raise ValueError('invalid basis dual index/sign')
        indices.append(index)
        if index<2*d:
            row=B[:,index%d]*(-1 if index<d else 1)
            for j,value in enumerate(row):total[j]+=weight*int(value)
            total[-1]+=weight
        elif index<norm_index:
            row=design([wrong[index-wrong_start]],n)[0]@B.T
            for j,value in enumerate(row):total[j]+=weight*int(value)
            rhs+=weight
        elif index==norm_index:total[-1]+=weight
        elif index<cap_index:
            row=cuts[index-cut_start]['basis_energies']
            for j,value in enumerate(row):total[j]+=weight*int(value)
            rhs+=weight
        else:total[-1]-=weight;rhs-=weight*cap
    if len(indices)!=len(set(indices))or any(total)or rhs>=0 or rhs!=proof['exact_right_hand_sum']:raise ValueError('basis exact moment contradiction failed')
    return True


def run(source,carry,checkpoint,result,output,kernel=None):
    started=time.monotonic();saved=json.loads(result.read_text());prior=json.loads(checkpoint.read_text());known=json.loads(carry.read_text())
    for key,path in(('source_problem_sha256',source),('carry_sha256',carry),('checkpoint_sha256',checkpoint)):
        if saved[key]!=hashlib.sha256(path.read_bytes()).hexdigest():raise ValueError('native coefficient source binding changed')
    with np.load(source,allow_pickle=False)as f:A=f['A'];old=f['old'];teacher=f['teacher_forms']
    literal=[]
    for cell in known['cells']:
        pieces=[cell['form']]if cell['kind']=='integer_count_0_to_3'else cell['forms']
        literal.append([sum(c for c,_ in pieces),*(sum(row[i]for _,row in pieces)for i in range(A.shape[1]-1))])
    if not np.array_equal(literal,teacher)or not np.array_equal(A@teacher.T//2,old):raise ValueError('literal source truth differs')
    query=prior['source_query']
    if saved['source_query']!=query:raise ValueError('chart changed')
    phi=np.asarray([query['phase_mask']>>j&1 for j in range(A.shape[1])],dtype=np.int64)
    h=(old[:,query['pair'][0]]^old[:,query['pair'][1]])^(A@phi%2)
    bits=np.column_stack([A[:,1:],old[:,query['retained_input_axes']],h]);n=bits.shape[1]
    zeros=[sum(int(b)<<i for i,b in enumerate(row))for row in bits];wrong=[w^(1<<(n-1))for w in zeros]
    if zeros!=saved['complete_good_zero_words']or wrong!=saved['complete_conditional_wrong_words']or n!=saved['core_variables']:
        raise ValueError('complete required graph differs')
    words=saved['invalid_words'];zero_set=set(zeros)
    if len(set(words))!=len(words)or any(type(w)is not int or not 0<=w<1<<n or w in zero_set for w in words):raise ValueError('invalid finite positivity witness')
    inherited=prior['invalid_words']if 'invalid_words'in prior else[c['word']for c in prior['near_invalid_cuts']]
    if not set(wrong).issubset(words)or not set(inherited).issubset(words):raise ValueError('a saved source witness was lost')
    if kernel:
        exact=json.loads(kernel.read_text());B=np.asarray(saved['basis'],dtype=np.int64)
        if(saved['kernel_sha256']!=hashlib.sha256(kernel.read_bytes()).hexdigest()or saved['basis']!=exact['basis']
                or exact['checkpoint_sha256']!=hashlib.sha256(checkpoint.read_bytes()).hexdigest()):raise ValueError('complete kernel source binding differs')
        if np.any(design(zeros,n)@B.T):raise ValueError('kernel directions no longer vanish')
        for cut in saved['near_invalid_cuts']:
            if(cut['word']not in words or(design([cut['word']],n)[0]@B.T).tolist()!=cut['basis_energies']):raise ValueError('cached full-kernel energy row differs')
    point=bool(saved.get('coefficients'));checked=0
    if point:
        q=saved['coefficients'];d=n*(n+1)//2+1
        if len(q)!=d or any(type(v)is not int for v in q)or max(map(abs,q))>saved['cap']:raise ValueError('integer coefficient or cap failure')
        q=np.asarray(q,dtype=np.int64)
        if np.any(design(zeros,n)@q)or np.any(design(words,n)@q<1):raise ValueError('exact finite graph failed')
        # Independent direct monomials,not the producer's quadratic-flip identity.
        for axes in [*( (i,)for i in range(n)),*combinations(range(n),2)]:
            mask=sum(1<<i for i in axes);batch=[w^mask for w in zeros];energy=design(batch,n)@q
            if any(int(e)<(0 if w in zero_set else 1)for w,e in zip(batch,energy)):raise ValueError('radius-two direct monomial check failed')
            checked+=len(batch)
    rejections=[*saved.get('radius3_probes',[]),*saved.get('global_neighbor_queries',[])]
    rejected_points=0
    for witness in rejections:
        if witness.get('word')is None:continue
        word=witness['word'];q=witness['candidate_coefficients'];energy=int(design([word],n)[0]@np.asarray(q,dtype=np.int64))
        if(word not in words or word in zero_set or energy>0
                or energy!=witness.get('energy',witness.get('candidate_energy'))):raise ValueError('saved radius-three rejection is invalid')
        if np.any(design(zeros,n)@np.asarray(q,dtype=np.int64))or np.any(design(wrong,n)@np.asarray(q,dtype=np.int64)<1):
            raise ValueError('rejected candidate lost its exact complete conditional graph')
        rejected_points+=1
    if saved.get('farkas'):
        if kernel:verify_basis_cap_trade(B,n,wrong,saved['near_invalid_cuts'],saved['cap'],saved['farkas'])
        else:verify_cap_trade(n,zeros,words,saved['cap'],saved['farkas'])
    report=dict(status='full_native_source_witnesses_and_submitted_exact_claims_independently_replayed',result_sha256=hashlib.sha256(result.read_bytes()).hexdigest(),
                native_variables=n,all_quadratic_coefficients=n*(n+1)//2+1,good_rows=len(zeros),wrong_rows=len(wrong),exact_invalid_words=len(words),
                all_inherited_witnesses_preserved=True,integer_candidate_verified=point,radius_two_assignments_with_duplicates_checked=checked,
                rejected_radius_three_candidates_independently_replayed=rejected_points,
                exact_full_coefficient_cap_exclusion=bool(saved.get('farkas')),full_global_positivity_NOT_proved=True,seconds=time.monotonic()-started)
    atomic_json(output,report);print(report,flush=True);return report


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for name in('source','carry','checkpoint','result','output'):p.add_argument('--'+name,type=Path,required=True)
    p.add_argument('--kernel',type=Path);a=p.parse_args();run(a.source,a.carry,a.checkpoint,a.result,a.output,a.kernel)
