"""Interior-point alternative for a source-bound unresolved joint-state LP.

This changes the LP algorithm, not the family or target. Numeric infeasibility
is never a certificate; simplex cleanup is attempted only after barrier has
reported infeasibility, followed by exact integer moment cancellation.
"""
from pathlib import Path
import argparse,hashlib,json,sys,time
import numpy as np
from scipy import sparse
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT)not in sys.path:sys.path.insert(0,str(ROOT))
from scripts.probe_universal_count_faces import universal_features,exact_dual
from compiler.native_inverse_decoder import thresholds
from compiler.count_face_quotient import verify_signature_certificate
from scripts.polish_streaming_fixed_leaf import atomic_json


def run(source,output,seconds=150,pre_dual=-1):
    import gurobipy as gp
    if output.exists()or not 60<=seconds<=180 or pre_dual not in(-1,0,1):
        raise ValueError('fresh bounded IPM output and reviewed presolve option required')
    began=time.monotonic();raw=source.read_bytes();d=json.loads(raw);s=d['finite_signature']
    k=s['prefix_bits'];maximum=s['maximum_label'];n=d['mapping']['core_bits']
    if(k!=33 or maximum!=15 or n!=37 or s['kind']!='one_retained_terminal_plus_count'):
        raise ValueError('reviewed joint bit/count source required')
    zeros=d['complete_good_zero_words'];decoder=d['decoder']
    if any(thresholds(zeros,decoder,n)):raise ValueError('source zeros invalid')
    known=sorted(set(d['known_words'])|{int(w)&((1<<k)-1)|(c<<k)for w in zeros for c in range(16)})
    Z=universal_features(zeros,k,maximum);F=universal_features(known,k,maximum)
    h=thresholds(known,decoder,n)
    report=dict(format='cryptoqubo.universal-joint-face-interior-point.v1',
        status='interior_point_in_progress',source=source.as_posix(),
        source_sha256=hashlib.sha256(raw).hexdigest(),
        implementation_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
        prefix_bits=k,maximum_count=maximum,finite_signature=s,decoder=decoder,
        source_selected_zero_words=zeros,known_words=known,
        universal_real_coefficients=Z.shape[1],public_catalog_mutated=False,
        presolve_dual=pre_dual,soft_memory_limit_GiB=4,
        no_count_encoding_or_coefficient_cap_assumed=True,
        scope='Only necessary face energies for deterministic codes of this fixed joint bit/count signature and required zero chart. Not a QUBO construction or a general complexity bound.')
    atomic_json(output,report)
    with gp.Env(params={'OutputFlag':0,'ThreadLimit':2})as env,gp.Model(env=env)as m:
        m.Params.Threads=2;m.Params.SoftMemLimit=4;m.Params.Method=2
        m.Params.PreDual=pre_dual
        m.Params.BarHomogeneous=1;m.Params.InfUnbdInfo=1;m.Params.DualReductions=0
        m.Params.FeasibilityTol=1e-9;m.Params.Crossover=1
        q=m.addMVar(Z.shape[1],lb=-gp.GRB.INFINITY)
        zc=m.addMConstr(sparse.csr_matrix(Z),q,'=',np.zeros(len(Z)))
        fc=m.addMConstr(sparse.csr_matrix(F),q,'>',h.astype(float))
        m.setObjective(0);m.Params.TimeLimit=max(.1,seconds-(time.monotonic()-began)-35)
        m.optimize();report.update(barrier_status=int(m.Status),barrier_seconds=float(m.Runtime),
            barrier_iterations=int(m.BarIterCount),solver_solutions=int(m.SolCount))
        if m.Status==gp.GRB.INFEASIBLE:
            try:zd,fd=np.asarray(zc.FarkasDual),np.asarray(fc.FarkasDual)
            except (gp.GurobiError,AttributeError):
                m.reset()
                m.Params.Method=1;m.Params.TimeLimit=max(.1,seconds-(time.monotonic()-began)-8)
                m.optimize();report['simplex_cleanup_status']=int(m.Status)
                if m.Status==gp.GRB.INFEASIBLE:zd,fd=np.asarray(zc.FarkasDual),np.asarray(fc.FarkasDual)
                else:zd=fd=None
            if zd is not None:
                exact=exact_dual(Z,F,h,zd,fd)
                if exact is not None:
                    iz,ir,v=exact
                    cert=dict(zero_word_weights=[(int(zeros[int(i)]),int(w))for i,w in zip(iz,v[:len(iz)])if w],
                        inequality_word_weights=[(int(known[int(i)]),int(w))for i,w in zip(ir,v[len(iz):])if w])
                    verdict=verify_signature_certificate(cert,decoder,k,zeros,maximum,s)
                    report.update(status='joint_signature_family_exactly_excluded_on_fixed_chart',
                        exact_certificate=cert,independent_scalar_replay=verdict)
                else:report['status']='numeric_infeasibility_NOT_exact_certificate'
            else:report['status']='unresolved_exact_dual_cleanup_NOT_infeasibility'
        elif m.SolCount:
            point=q.X
            if(np.any(np.abs(Z.astype(float)@point)>1e-6)or np.any(F.astype(float)@point<h-1e-6)):
                raise ValueError('IPM primal fails original literal rows')
            report.update(status='necessary_universal_faces_feasible_NOT_a_QUBO',numeric_coefficients=point.tolist())
        elif m.Status==gp.GRB.MEM_LIMIT:
            report['status']='bounded_IPM_soft_memory_limit_NOT_infeasibility'
        else:report['status']='bounded_IPM_unresolved_NOT_infeasibility'
    report['seconds']=time.monotonic()-began;atomic_json(output,report)
    print(report['status'],report.get('barrier_status'),report['seconds'],flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for name in('source','output'):p.add_argument('--'+name,type=Path,required=True)
    p.add_argument('--seconds',type=float,default=150)
    p.add_argument('--pre-dual',type=int,choices=(-1,0,1),default=-1)
    a=p.parse_args();run(a.source,a.output,a.seconds,a.pre_dual)
