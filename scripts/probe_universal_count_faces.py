"""LP-first necessary test for ALL deterministic count-only state encoders.

Use original zero equations directly. Recover exact dual support only if a
floating LP reports infeasibility; no full kernel/LLL is needed beforehand.
Every accepted negative is a scalar integer moment identity, not LP status.
"""
from pathlib import Path
from fractions import Fraction
from math import gcd,lcm
import argparse,hashlib,json,sys,time
import numpy as np
from scipy import sparse
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT)not in sys.path:sys.path.insert(0,str(ROOT))
from compiler.count_face_quotient import verify_certificate,verify_signature_certificate
from compiler.native_inverse_decoder import thresholds
from scripts.polish_streaming_fixed_leaf import atomic_json,features


def universal_features(words,prefix_bits,maximum_count=7):
    words=np.asarray(words,dtype=np.uint64);counts=words>>np.uint64(prefix_bits)
    if np.any(counts>maximum_count):raise ValueError('bounded count required')
    bits,base=features(words&np.uint64((1<<prefix_bits)-1),prefix_bits)
    result=np.zeros((len(words),base.shape[1]+maximum_count*(prefix_bits+1)),dtype=np.int8)
    result[:,:base.shape[1]]=base
    for count in range(1,maximum_count+1):
        rows=np.flatnonzero(counts==count);start=base.shape[1]+(count-1)*(prefix_bits+1)
        result[rows,start:start+prefix_bits]=bits[rows];result[rows,start+prefix_bits]=1
    return result


def exact_dual(Z,F,h,zero_dual,row_dual):
    z=np.flatnonzero(np.abs(zero_dual)>1e-9);r=np.flatnonzero(np.abs(row_dual)>1e-9)
    if not 1<=len(z)+len(r)<=Z.shape[1]+2:return None
    rows=np.vstack((Z[z],F[r]));rhs=np.r_[np.zeros(len(z),dtype=np.int64),h[r]]
    proposed=np.r_[-zero_dual[z],-row_dual[r]]
    def acceptable(v):
        return (all(a>=0 for a in v[len(z):])and sum(int(a)*int(b)for a,b in zip(v,rhs))>0
                and all(sum(int(a)*int(b)for a,b in zip(v,column))==0 for column in rows.T))
    fractions=[Fraction(float(v)).limit_denominator(10**6)for v in proposed]
    D=lcm(*(f.denominator for f in fractions));v=[f.numerator*(D//f.denominator)for f in fractions]
    if D.bit_length()>4096 or not acceptable(v):
        from flint import fmpz_mat
        K,k=fmpz_mat(rows.T.tolist()).nullspace()
        from compiler.exact_farkas_support import recover_direction
        columns=[[int(K[i,j])for i in range(len(rows))]for j in range(k)]
        v=recover_direction(columns,proposed,acceptable)
        if v is None:return None
    divisor=max(1,gcd(*v));return z,r,[a//divisor for a in v]


def run(source,output,seconds=70):
    import gurobipy as gp
    if output.exists()or not 15<=seconds<=110:raise ValueError('fresh bounded universal-face test required')
    began=time.monotonic();raw=source.read_bytes();d=json.loads(raw);n=d['mapping']['core_bits']
    signature=d.get('finite_signature')
    if signature is not None:
        k=signature['prefix_bits'];maximum=signature['maximum_label']
        if(k!=33 or maximum!=15 or n!=37 or signature.get('kind')!='one_retained_terminal_plus_count'
           or len(signature.get('retained_native_axes',[]))!=1 or len(signature.get('counted_native_axes',[]))!=7):
            raise ValueError('reviewed joint count/context signature required')
    else:
        groups=d['mapping']['groups']
        maximum=len(groups[0]['original_axes']);k=n-maximum.bit_length()
        if((k,maximum)not in((33,7),(33,8),(34,7),(35,6),(36,5))or len(groups)!=1
           or groups[0].get('count_codes',list(range(maximum+1)))!=list(range(maximum+1))
           or list(groups[0]['new_axes'])!=list(range(k,n))):
            raise ValueError('reviewed full or context-retaining binary-count source required')
    decoder=d['decoder'];zeros=d['complete_good_zero_words']
    if any(thresholds(zeros,decoder,n)):raise ValueError('required zeros must remain arithmetic-valid')
    # Every count over each selected prefix is a necessary semantic row.
    all_faces={int(w)&((1<<k)-1)|(c<<k)for w in zeros for c in range(maximum+1)}
    known=sorted(set(d['known_words'])|all_faces)
    Z=universal_features(zeros,k,maximum);F=universal_features(known,k,maximum);h=thresholds(known,decoder,n)
    report=dict(format='cryptoqubo.universal-count-face-necessary-test.v1',
        status='universal_count_face_LP_in_progress',source_sha256=hashlib.sha256(raw).hexdigest(),
        source=source.as_posix(),prefix_bits=k,maximum_count=maximum,decoder=decoder,source_selected_zero_words=zeros,
        retained_context_axes=d.get('retained_context_axes',[]),
        finite_signature=signature,
        known_words=known,universal_real_coefficients=Z.shape[1],
        no_count_encoding_or_coefficient_cap_assumed=True,exact_kernel_NOT_required_before_LP=True,
        other_charts_or_prefix_dependent_states_NOT_excluded=True,public_catalog_mutated=False,
        uniform_linear_compiler_proved=False)
    def save():report['seconds']=time.monotonic()-began;atomic_json(output,report)
    save()
    with gp.Env(params={'OutputFlag':0,'ThreadLimit':1})as env,gp.Model(env=env)as model:
        model.Params.Threads=1;model.Params.SoftMemLimit=3;model.Params.Method=1
        model.Params.InfUnbdInfo=1;model.Params.DualReductions=0;model.Params.FeasibilityTol=1e-9
        q=model.addMVar(Z.shape[1],lb=-gp.GRB.INFINITY)
        zc=model.addMConstr(sparse.csr_matrix(Z),q,'=',np.zeros(len(Z)))
        fc=model.addMConstr(sparse.csr_matrix(F),q,'>',h.astype(float))
        model.setObjective(0);model.Params.TimeLimit=max(.01,seconds-(time.monotonic()-began)-8)
        model.optimize();report.update(solver_status=int(model.Status),solver_solutions=int(model.SolCount),
            solver_seconds=float(model.Runtime));save()
        if model.Status==gp.GRB.INFEASIBLE:
            result=exact_dual(Z,F,h,np.asarray(zc.FarkasDual),np.asarray(fc.FarkasDual))
            if result is not None:
                iz,ir,weights=result;cert=dict(zero_word_weights=[(int(zeros[int(i)]),int(w))for i,w in zip(iz,weights[:len(iz)])if w],
                    inequality_word_weights=[(int(known[int(i)]),int(w))for i,w in zip(ir,weights[len(iz):])if w])
                verdict=(verify_certificate(cert,decoder,k,zeros,maximum)if signature is None else
                         verify_signature_certificate(cert,decoder,k,zeros,maximum,signature))
                report.update(status='all_count_only_encoders_exactly_excluded_on_fixed_chart'if signature is None else'joint_context_count_encoders_exactly_excluded_on_fixed_chart',
                    exact_certificate=cert,independent_scalar_replay=verdict)
            else:report['status']='numeric_universal_face_infeasible_NOT_exact_certificate'
        elif model.SolCount:
            point=q.X;report.update(status='sampled_universal_face_feasible_NOT_QUBO',numeric_coefficients=point.tolist())
            if(np.any(Z.astype(float)@point>1e-6)or np.any(Z.astype(float)@point< -1e-6)
               or np.any(F.astype(float)@point<h-1e-6)):raise ValueError('floating primal failed original rows')
        else:report['status']='bounded_universal_face_search_unresolved_NOT_infeasibility'
    save();print(report['status'],report['seconds'],flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for name in('source','output'):p.add_argument('--'+name,type=Path,required=True)
    p.add_argument('--seconds',type=float,default=70);a=p.parse_args();run(a.source,a.output,a.seconds)
