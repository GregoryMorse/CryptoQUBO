"""Warm-started constraint generation for necessary universal joint-state faces.

Same real LP as the one-shot model, with monotonically added violated rows.
No coefficient cap or state-code size assumption. LP points are NOT QUBOs.
"""
from pathlib import Path
import argparse,hashlib,json,sys,time
import numpy as np
from scipy import sparse
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT)not in sys.path:sys.path.insert(0,str(ROOT))
from scripts.probe_universal_count_faces import universal_features,exact_dual
from compiler.native_inverse_decoder import thresholds
from compiler.count_face_quotient import verify_signature_certificate,validate_terminal_count_signature
from scripts.polish_streaming_fixed_leaf import atomic_json


def inequality_residuals(F,h,point,chunk=4096):
    """Separate every finite row without a dense float copy of the full matrix."""
    if chunk<1:raise ValueError('positive separation chunk required')
    residuals=np.empty(len(F),dtype=np.float64)
    for start in range(0,len(F),chunk):
        stop=min(start+chunk,len(F))
        residuals[start:stop]=h[start:stop]-F[start:stop].astype(float)@point
    return residuals


def incremental_lp(Z,F,h,seconds=100,initial=512,batch=512,checkpoint=None):
    import gurobipy as gp
    Z=np.asarray(Z,dtype=np.int8);F=np.asarray(F,dtype=np.int8);h=np.asarray(h,dtype=np.int64)
    if Z.ndim!=2 or F.ndim!=2 or Z.shape[1]!=F.shape[1]or len(F)!=len(h):
        raise ValueError('aligned necessary LP matrices required')
    began=time.monotonic();active=[];selected=set();trace=[]
    answer=dict(status='incremental_necessary_face_LP_running',iterations=trace,
        total_inequality_rows=len(F),all_zero_equations=len(Z),universal_features=F.shape[1])
    if not len(F):raise ValueError('nonempty inequality family required')
    new=sorted(set(map(int,np.linspace(0,len(F)-1,min(initial,len(F)),dtype=np.int64))))
    with gp.Env(params={'OutputFlag':0,'ThreadLimit':1})as env,gp.Model(env=env)as m:
        m.Params.Threads=1;m.Params.Method=1;m.Params.PreDual=0;m.Params.SoftMemLimit=2
        m.Params.InfUnbdInfo=1;m.Params.DualReductions=0;m.Params.FeasibilityTol=1e-9
        q=m.addMVar(F.shape[1],lb=-gp.GRB.INFINITY)
        zc=m.addMConstr(sparse.csr_matrix(Z),q,'=',np.zeros(len(Z)));blocks=[]
        m.setObjective(0)
        while time.monotonic()-began<seconds-5:
            active.extend(new);selected.update(new)
            blocks.append(m.addMConstr(sparse.csr_matrix(F[new]),q,'>',h[new].astype(float)))
            m.Params.TimeLimit=max(.01,seconds-(time.monotonic()-began)-5)
            m.optimize()
            row=dict(iteration=len(trace),active_rows=len(active),new_rows=len(new),
                solver_status=int(m.Status),solver_seconds=float(m.Runtime),seconds=time.monotonic()-began)
            trace.append(row)
            if m.Status==gp.GRB.INFEASIBLE:
                dual=np.concatenate([np.asarray(block.FarkasDual)for block in blocks])
                proof=exact_dual(Z,F[active],h[active],np.asarray(zc.FarkasDual),dual)
                answer['status']='numeric_incremental_face_infeasible_NOT_exact_certificate'
                if proof is not None:
                    iz,ir,weights=proof
                    answer.update(status='exact_matrix_Farkas_identity_found_NEEDS_semantic_replay',
                        exact_matrix_certificate=dict(zero_indices=list(map(int,iz)),
                            inequality_indices=[int(active[int(i)])for i in ir],weights=list(map(int,weights))))
                break
            if not m.SolCount:
                answer['status']='bounded_incremental_LP_unresolved_NOT_infeasibility';break
            point=q.X;violation=inequality_residuals(F,h,point)
            row.update(worst_zero_equation=float(np.max(np.abs(Z.astype(float)@point),initial=0)),
                remaining_violated_rows=int(np.sum(violation>1e-6)),worst_violation=float(np.max(violation,initial=0)))
            if row['worst_zero_equation']>1e-6 or np.max(violation[active],initial=0)>1e-6:
                answer['status']='numeric_primal_inaccurate_NOT_feasibility';break
            if not row['remaining_violated_rows']:
                answer.update(status='all_required_finite_faces_feasible_NOT_a_QUBO',numeric_coefficients=point.tolist());break
            candidates=np.flatnonzero(violation>1e-6)
            candidates=np.asarray([int(i)for i in candidates if int(i)not in selected],dtype=np.int64)
            if not len(candidates):
                answer['status']='numeric_active_row_stall_NOT_infeasibility';break
            # Stable deterministic top violations; all previous rows/bases retained.
            order=np.argsort(-violation[candidates],kind='stable')[:batch]
            new=list(map(int,candidates[order]))
            if checkpoint is not None:checkpoint(answer)
        else:answer['status']='bounded_incremental_LP_unresolved_NOT_infeasibility'
    answer['seconds']=time.monotonic()-began
    if checkpoint is not None:checkpoint(answer)
    return answer


def run(source,output,seconds=100):
    if output.exists()or not 15<=seconds<=150:raise ValueError('fresh bounded output required')
    began=time.monotonic();raw=source.read_bytes();d=json.loads(raw);s=d['finite_signature']
    k=s['prefix_bits'];maximum=s['maximum_label']
    validate_terminal_count_signature(s,k,maximum)
    n=k+maximum.bit_length();zeros=d['complete_good_zero_words'];decoder=d['decoder']
    if d['mapping']['core_bits']!=n:raise ValueError('signature arithmetic width differs')
    if any(thresholds(zeros,decoder,n)):raise ValueError('invalid required zeros')
    known=sorted(set(d['known_words'])|{int(w)&((1<<k)-1)|(c<<k)for w in zeros for c in range(maximum+1)})
    Z=universal_features(zeros,k,maximum);F=universal_features(known,k,maximum);h=thresholds(known,decoder,n)
    report=dict(format='cryptoqubo.incremental-joint-state-face-LP.v1',source=source.as_posix(),
        source_sha256=hashlib.sha256(raw).hexdigest(),
        implementation_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
        prefix_bits=k,maximum_count=maximum,finite_signature=s,decoder=decoder,
        source_selected_zero_words=zeros,known_words=known,
        no_coefficient_cap_or_code_size_assumed=True,public_catalog_mutated=False,
        scope='Necessary LP on a fixed required zero chart and finite arithmetic rows,not an energy on the full Boolean cube or a constructive linear compiler.')
    def save(answer):
        report.update(answer);report['total_seconds']=time.monotonic()-began;atomic_json(output,report)
    answer=incremental_lp(Z,F,h,max(5,seconds-(time.monotonic()-began)),checkpoint=save)
    if 'exact_matrix_certificate'in answer:
        matrix=answer['exact_matrix_certificate'];iz=matrix['zero_indices'];ir=matrix['inequality_indices'];v=matrix['weights']
        cert=dict(zero_word_weights=[(int(zeros[i]),int(w))for i,w in zip(iz,v[:len(iz)])if w],
            inequality_word_weights=[(int(known[i]),int(w))for i,w in zip(ir,v[len(iz):])if w])
        verdict=verify_signature_certificate(cert,decoder,k,zeros,maximum,s)
        answer.update(status='joint_signature_family_exactly_excluded_on_fixed_chart',
            exact_certificate=cert,independent_scalar_replay=verdict)
    save(answer);print(report['status'],len(report['iterations']),report['total_seconds'],flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for name in('source','output'):p.add_argument('--'+name,type=Path,required=True)
    p.add_argument('--seconds',type=float,default=100);a=p.parse_args();run(a.source,a.output,a.seconds)
