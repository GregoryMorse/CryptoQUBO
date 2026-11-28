"""Independent exact zero-direction,invalid-word and coefficient-cap audit."""
from pathlib import Path
from itertools import combinations
from fractions import Fraction
import argparse,hashlib,json,sys,time
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT)not in sys.path:sys.path.insert(0,str(ROOT))
from scripts.audit_conditional_scalar_charts import audit_trade
from scripts.polish_streaming_fixed_leaf import atomic_json


def monomials(bits):
    n=bits.shape[1]
    return np.column_stack([bits,*(bits[:,i]*bits[:,j]for i,j in combinations(range(n),2)),np.ones(len(bits),dtype=np.int64)])


def run(source,carry,lattice,gauge,result,output):
    started=time.monotonic();saved=json.loads(result.read_text());old=json.loads(lattice.read_text());known=json.loads(carry.read_text())
    for key,path in(('source_problem_sha256',source),('carry_sha256',carry),('lattice_sha256',lattice),('component_gauge_sha256',gauge)):
        if saved[key]!=hashlib.sha256(path.read_bytes()).hexdigest():raise ValueError('native audit source binding changed')
    with np.load(source,allow_pickle=False)as f:A=f['A'];truth=f['old'];teacher=f['teacher_forms']
    forms=[]
    for cell in known['cells']:
        pieces=[cell['form']]if cell['kind']=='integer_count_0_to_3'else cell['forms']
        forms.append([sum(c for c,_ in pieces),*(sum(row[i]for _,row in pieces)for i in range(A.shape[1]-1))])
    if not np.array_equal(forms,teacher)or not np.array_equal(A@teacher.T//2,truth):raise ValueError('literal teacher differs')
    query=old['source_query'];kept=query['retained_input_axes'];phi=np.asarray([query['phase_mask']>>j&1 for j in range(A.shape[1])],dtype=np.int64)
    h=np.bitwise_xor.reduce(truth[:,query['pair']],axis=1)^(A@phi%2)
    bits=np.column_stack([A[:,1:],truth[:,kept],h]);n=bits.shape[1];zeroes=[sum(int(v)<<i for i,v in enumerate(row))for row in bits]
    wrong_bits=bits.copy();wrong_bits[:,-1]^=1;wrong_words=[sum(int(v)<<i for i,v in enumerate(row))for row in wrong_bits]
    if zeroes!=saved['complete_good_zero_words']or wrong_words!=saved['complete_conditional_wrong_words']:raise ValueError('complete fixed zero/wrong graph changed')
    B=np.asarray(saved['basis'],dtype=np.int64);Z=monomials(bits);wrong=monomials(wrong_bits);k=len(B);d=B.shape[1]
    if np.max(abs(B),initial=0)>10**6 or np.any(Z@B.T):raise ValueError('integer direction fails source-zero equations')
    F=np.vstack([np.column_stack([-B.T,np.ones(d,dtype=np.int64)]),np.column_stack([B.T,np.ones(d,dtype=np.int64)]),
                 np.column_stack([wrong@B.T,np.zeros(len(wrong),dtype=np.int64)]),np.r_[np.zeros(k,dtype=np.int64),1]])
    rhs=np.r_[np.zeros(2*d,dtype=np.int64),np.ones(len(wrong),dtype=np.int64),0];zero_set=set(zeroes)
    words=[c['word']for c in saved['near_invalid_cuts']]
    if any(type(w)is not int or not 0<=w<1<<n or w in zero_set for w in words):raise ValueError('invalid cut word')
    cut_bits=np.asarray([[w>>i&1 for i in range(n)]for w in words],dtype=np.int64)
    if len(words):
        energies=monomials(cut_bits)@B.T
        if energies.tolist()!=[c['basis_energies']for c in saved['near_invalid_cuts']]:raise ValueError('invalid-word coefficient row differs')
        F=np.vstack([F,np.column_stack([energies,np.zeros(len(words),dtype=np.int64)])]);rhs=np.r_[rhs,np.ones(len(words),dtype=np.int64)]
    proof=saved.get('farkas');bound=None
    if proof:
        F=np.vstack([F,np.r_[np.zeros(k,dtype=np.int64),-1]]);rhs=np.r_[rhs,-saved['cap']]
        if any(i>=len(F)or w>0 for i,w in proof['weights']):raise ValueError('all native model constraints are GE')
        audit_trade(F,rhs,np.asarray([],dtype=np.int64),proof)
        weights=dict(proof['weights']);denominator=-weights.get(len(F)-1,0)
        if denominator<=0:raise ValueError('cap contradiction does not use the cap')
        bound=Fraction(-sum(w*int(rhs[i])for i,w in weights.items()if i<len(F)-1),denominator)
    near_checked=0
    if saved.get('coefficients'):
        coordinates=np.asarray(saved['basis_coordinates'],dtype=np.int64);q=np.asarray(saved['coefficients'],dtype=np.int64)
        if not np.array_equal(coordinates@B,q)or np.max(abs(q))>saved['cap']or np.any(Z@q)or np.any(wrong@q<1):raise ValueError('integer native point failed exact graph or cap')
        flips=[1<<i for i in range(n)]+[(1<<i)|(1<<j)for i,j in combinations(range(n),2)]
        allwords=(np.asarray(zeroes,dtype=np.uint64)[None,:]^np.asarray(flips,dtype=np.uint64)[:,None]).ravel()
        for first in range(0,len(allwords),4096):
            words_batch=allwords[first:first+4096];b=((words_batch[:,None]>>np.arange(n,dtype=np.uint64))&1).astype(np.int64)
            E=q[-1]+b@q[:n]
            for(i,j),v in zip(combinations(range(n),2),q[n:-1]):
                if v:E+=int(v)*b[:,i]*b[:,j]
            invalid=~np.isin(words_batch,np.asarray(zeroes,dtype=np.uint64))
            if np.any(E<0)or np.any(E[invalid]<1):raise ValueError('independent full radius-two integer audit failed')
            near_checked+=len(words_batch)
    report=dict(status='native_zero_basis_premises_and_exact_certificates_independently_replayed',
                result_sha256=hashlib.sha256(result.read_bytes()).hexdigest(),integer_zero_directions=k,
                complete_good_zero_rows=len(Z),conditional_wrong_rows=len(wrong),exact_invalid_word_cuts=len(words),
                exact_cap_Farkas_exclusion=bool(proof),exact_coefficient_norm_lower_bound=[bound.numerator,bound.denominator]if bound else None,
                integer_point_verified=bool(saved.get('coefficients')),radius_two_assignments_with_duplicates_checked=near_checked,
                full_global_positivity_NOT_proved=True,scope='Stored fixed96-direction integer-sublattice/fixed zero graph only;not arbitrary charts or all quadratics.',
                seconds=time.monotonic()-started)
    atomic_json(output,report);print(report,flush=True);return report


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for name in('source','carry','lattice','gauge','result','output'):p.add_argument('--'+name,type=Path,required=True)
    a=p.parse_args();run(a.source,a.carry,a.lattice,a.gauge,a.result,a.output)
