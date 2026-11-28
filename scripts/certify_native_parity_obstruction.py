"""Recover explicit exact row certificates for projected dyadic zero charts.

Try a forced-invalid-zero witness first. Otherwise a small projected Phase-I
LP proposes nonnegative weights. Exact kernel relations and an exact square
solve recover explicit original-zero weights. Scalar integer arithmetic, not
the LP or a completeness flag, decides whether a negative certificate exists.
"""
from pathlib import Path
from fractions import Fraction
from math import gcd, lcm
from itertools import product
import argparse, hashlib, json, sys, time
import numpy as np

ROOT=Path(__file__).resolve().parents[1]
if str(ROOT)not in sys.path:sys.path.insert(0,str(ROOT))
from compiler.native_zero_chart_obstruction import verify
from compiler.native_inverse_decoder import thresholds
from scripts.polish_streaming_fixed_leaf import features,atomic_json
from scripts.recover_sparse_conditional_lattice import independent_rows_mod_prime


def positive_kernel_weights(C,h,proposal):
    """Numerical supports propose; exact projected cancellation accepts."""
    from flint import fmpz_mat
    keep=np.flatnonzero(np.asarray(proposal)>1e-9)
    if not 1<=len(keep)<=512:return None
    A=C[keep];rhs=h[keep]
    def acceptable(v):
        if min(v,default=0)<0 or not any(v):return False
        if sum(int(a)*int(b)for a,b in zip(v,rhs))<=0:return False
        return all(sum(int(a)*int(b)for a,b in zip(v,column))==0 for column in A.T)
    fractions=[Fraction(float(proposal[i])).limit_denominator(10**6)for i in keep]
    D=lcm(*(v.denominator for v in fractions));v=[a.numerator*(D//a.denominator)for a in fractions]
    if D.bit_length()<=4096 and acceptable(v):return keep,v
    K,k=fmpz_mat(A.T.tolist()).nullspace()
    if not 1<=k<=4:return None
    basis=[[int(K[i,j])for i in range(len(keep))]for j in range(k)]
    choices=[tuple(int(i==j)for j in range(k))for i in range(k)]
    if k>1:choices.extend(product((-2,-1,0,1,2),repeat=k))
    for c in choices:
        v=[sum(c[j]*basis[j][i]for j in range(k))for i in range(len(keep))]
        if next((a for a in v if a),0)<0:v=[-a for a in v]
        if acceptable(v):return keep,v
    return None


def explicit_zero_weights(Z,independent,target):
    from flint import fmpz_mat
    I=Z[list(independent)];cols=independent_rows_mod_prime(I.T)
    if len(cols)!=len(I):raise ValueError('source zero minor lost rank')
    A=np.column_stack([I[:,cols].T,np.asarray(target,dtype=object)[cols]])
    reduced,D,rank=fmpz_mat([[int(v)for v in row]for row in A]).rref();D=int(D)
    if int(rank)!=len(I)or not D:raise ValueError('exact zero projection is singular')
    multipliers=[int(reduced[i,len(I)])for i in range(len(I))]
    if any(sum(multipliers[i]*int(I[i,j])for i in range(len(I)))!=D*int(target[j])for j in range(Z.shape[1])):
        raise ValueError('proposed moment is not in the required zero row span')
    return D,multipliers


def run(source,output,seconds=65):
    import gurobipy as gp
    began=time.monotonic();deadline=began+seconds;raw=source.read_bytes();d=json.loads(raw)
    if output.exists()or not 15<=seconds<=100:raise ValueError('fresh bounded certificate recovery required')
    n=d['mapping']['core_bits'];decoder=d['decoder'];zeros=d['complete_good_zero_words']
    B=np.asarray(d['full_rational_zero_basis'],dtype=np.int64);_,Z=features(zeros,n)
    if n>40 or len(zeros)>4096 or B.shape[1]!=Z.shape[1]or np.max(np.abs(B),initial=0)>10**7:
        raise ValueError('reviewed bounded native chart required')
    report=dict(format='cryptoqubo.exact-native-parity-chart-obstruction.v1',
        status='searching_exact_native_obstruction',source_sha256=hashlib.sha256(raw).hexdigest(),
        source=source.as_posix(),core_bits=n,decoder=decoder,
        source_selected_zero_words=zeros,public_catalog_mutated=False,
        global_decoder_or_other_chart_infeasibility_NOT_claimed=True)
    def save():report['seconds']=time.monotonic()-began;atomic_json(output,report)
    save();proposal=None;words=[]
    candidates=list(dict.fromkeys([int(w)^(1<<(n-1))for w in zeros[:128]]+d['known_words'][:1024]))
    for start in range(0,len(candidates),64):
        sample=candidates[start:start+64];_,F=features(sample,n);h=thresholds(sample,decoder,n)
        image=F.astype(np.int64)@B.T
        hit=np.flatnonzero((h==1)&np.all(image==0,axis=1))
        if len(hit):
            words=[sample[int(hit[0])]];proposal=[1];report['origin']='single_invalid_word_forced_zero';break
    if proposal is None:
        words=sorted(set(d['known_words']));_,F=features(words,n);h=thresholds(words,decoder,n)
        C=F.astype(np.int64)@B.T
        with gp.Env(params={'OutputFlag':0,'ThreadLimit':1})as env,gp.Model(env=env)as model:
            model.Params.Threads=1;model.Params.SoftMemLimit=2;model.Params.Method=1
            model.Params.FeasibilityTol=1e-9;model.Params.TimeLimit=max(.01,min(30,deadline-time.monotonic()-8))
            a=model.addMVar(len(B),lb=-gp.GRB.INFINITY);t=model.addVar(lb=0,ub=1)
            constraints=model.addConstr(C.astype(float)@a+t>=h.astype(float));model.setObjective(t);model.optimize()
            report.update(numeric_status=int(model.Status),numeric_phase_I=float(t.X)if model.SolCount else None);save()
            if model.Status==gp.GRB.OPTIMAL and t.X>1e-7:
                result=positive_kernel_weights(C,h,constraints.Pi)
                if result is not None:
                    indices,proposal=result;words=[words[int(i)]for i in indices];report['origin']='nonnegative_exact_projected_Farkas_ray'
    if proposal is None:
        report['status']='bounded_exact_recovery_unresolved_NOT_infeasibility';save();return
    _,F=features(words,n)
    target=[sum(int(a)*int(b)for a,b in zip(proposal,column))for column in F.T]
    D,mu=explicit_zero_weights(Z,d['exact_zero_kernel_proof']['independent_zero_rows'],target)
    zero_words=[zeros[int(i)]for i in d['exact_zero_kernel_proof']['independent_zero_rows']]
    y=[int(v)*D for v in proposal];mu=[-int(v)for v in mu]
    common=gcd(*[abs(v)for v in y+mu]);y=[v//common for v in y];mu=[v//common for v in mu]
    proof=dict(inequality_word_weights=[[int(w),int(v)]for w,v in zip(words,y)if v],
               zero_word_weights=[[int(w),int(v)]for w,v in zip(zero_words,mu)if v])
    audit=verify(proof,decoder,n,zeros)
    report.update(status='exact_fixed_projected_chart_infeasible',exact_certificate=proof,
                  independent_scalar_replay=audit,LP_and_kernel_completeness_flags_NOT_used_by_scalar_verifier=True)
    save();print(n,report['origin'],len(proof['inequality_word_weights']),len(proof['zero_word_weights']),audit['positive_rhs'],report['seconds'],flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for name in('source','output'):p.add_argument('--'+name,type=Path,required=True)
    p.add_argument('--seconds',type=float,default=65);a=p.parse_args();run(a.source,a.output,a.seconds)
