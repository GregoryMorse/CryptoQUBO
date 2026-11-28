"""Full integer zero lattice for bounded dyadic rational kernels.

When the exact RREF denominator is2,integrality is only a GF2 congruence on
the FREE integer coefficients. A triangular basis with determinant2^rank
solves that congruence completely;no large Smith transformation is needed.
LLL/Babai then guide finite coefficient recovery. Only complete integer cube
and interface audits certify a positive;timeouts are not lower bounds.
Denominators4..256 are handled by exact iterative parity-congruence lifting.
"""
from pathlib import Path
import argparse,hashlib,json,sys,time
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT)not in sys.path:sys.path.insert(0,str(ROOT))
from scripts.probe_collective_rechart_teacher import exact_zero_parameterization
from scripts.polish_streaming_fixed_leaf import features,atomic_json
from scripts.recondition_leaf_integer_lattice import babai_nearest_rows,babai_qr_rows
from scripts.polish_promoted_carry_core import copy_objective_shift,assembled_score
from scripts.search_port_root_master import load_case
from scripts.search_routed_copy_inverse_leaf import HalfCubeOracle,rows
from scripts.polish_projected_six_star_core import export_audited_core


def binary_congruence_lattice(matrix):
    """Full row lattice {z in Z^f:matrix*z=0 mod2},with constructive proof."""
    A=np.asarray(matrix,dtype=np.int64)%2
    if A.ndim!=2 or A.shape[0]>1024 or A.shape[1]>512:raise ValueError('bounded binary congruence required')
    height,width=A.shape;pivots=[];rank=0
    for j in range(width):
        hit=np.flatnonzero(A[rank:,j])
        if not len(hit):continue
        i=rank+int(hit[0]);A[[rank,i]]=A[[i,rank]]
        for k in range(height):
            if k!=rank and A[k,j]:A[k]^=A[rank]
        pivots.append(j);rank+=1
        if rank==height:break
    free=tuple(j for j in range(width)if j not in pivots);H=[]
    for p in pivots:
        row=[0]*width;row[p]=2;H.append(row)
    for f in free:
        row=[0]*width;row[f]=1
        for i,p in enumerate(pivots):row[p]=int(A[i,f])
        H.append(row)
    H=np.asarray(H,dtype=np.int64).reshape((width,width))
    if np.any((np.asarray(matrix,dtype=np.int64)@H.T)%2):raise ValueError('integer congruence basis failed')
    return H,dict(binary_constraint_rank=rank,binary_pivots=pivots,binary_free=free,
        triangular_lattice_index=1<<rank,full_congruence_lattice_proved_by_free_coordinate_decomposition=True)


def prime_congruence_lattice(matrix,prime):
    """Full row lattice of A*z=0 mod a small explicit prime."""
    if prime==2:
        H,p=binary_congruence_lattice(matrix)
        return H,dict(prime=2,constraint_rank=p['binary_constraint_rank'],
            triangular_lattice_index=p['triangular_lattice_index'],
            full_congruence_lattice_proved_by_free_coordinate_decomposition=True)
    if prime not in (3,5,7,11,13,17,19,23,29,31):raise ValueError('explicit bounded small prime required')
    A=np.asarray(matrix,dtype=np.int64)%prime
    if A.ndim!=2 or A.shape[0]>1024 or A.shape[1]>512:raise ValueError('bounded modular congruence required')
    height,width=A.shape;rank=0;pivots=[]
    for j in range(width):
        hit=np.flatnonzero(A[rank:,j])
        if not len(hit):continue
        i=rank+int(hit[0]);A[[rank,i]]=A[[i,rank]];A[rank]=A[rank]*pow(int(A[rank,j]),-1,prime)%prime
        for k in range(height):
            if k!=rank and A[k,j]:A[k]=(A[k]-A[k,j]*A[rank])%prime
        pivots.append(j);rank+=1
        if rank==height:break
    free=tuple(j for j in range(width)if j not in pivots);H=[]
    for p in pivots:
        row=[0]*width;row[p]=prime;H.append(row)
    for f in free:
        row=[0]*width;row[f]=1
        for i,p in enumerate(pivots):row[p]=int(-A[i,f]%prime)
        H.append(row)
    H=np.asarray(H,dtype=np.int64).reshape((width,width))
    if np.any((np.asarray(matrix,dtype=np.int64)@H.T)%prime):raise ValueError('modular basis failed exact divisibility')
    return H,dict(prime=prime,constraint_rank=rank,triangular_lattice_index=prime**rank,
        full_congruence_lattice_proved_by_free_coordinate_decomposition=True)


def full_dyadic_kernel(Z):
    _,summary,proof=exact_zero_parameterization(Z);D=proof['denominator'];free=proof['free_columns'];pivots=proof['pivot_columns']
    if type(D)is not int or not 1<=D<=256 or D&(D-1):raise ValueError('this fast exact route needs a dyadic denominator<=256')
    d=Z.shape[1];f=len(free);N=np.zeros((d,f),dtype=np.int64)
    for j,axis in enumerate(free):N[axis,j]=D
    for row,axis in zip(proof['integer_reduced_rows'],pivots):N[axis]=[-int(row[j])for j in free]
    if np.max(np.abs(N),initial=0)>10**6:raise ValueError('finite small integer kernel envelope exceeded')
    H=np.eye(f,dtype=np.int64);levels=[];index=1
    for power in range(D.bit_length()-1):
        image=N@H.T
        if np.any(image%(1<<power)):raise ValueError('integer congruence lift lost a previous level')
        K,step=binary_congruence_lattice(image//(1<<power));H=K@H
        if np.max(np.abs(H),initial=0)>10**6:raise ValueError('bounded congruence lift coefficient guard exceeded')
        index*=step['triangular_lattice_index'];levels.append(dict(power=power+1,**step))
    congruence=dict(binary_constraint_rank=sum(s['binary_constraint_rank']for s in levels),
        binary_lift_levels=levels,triangular_lattice_index=index,
        full_congruence_lattice_proved_by_free_coordinate_decomposition=True)
    raw=H@N.T
    if np.any(raw%D):raise ValueError('free coefficient congruence did not clear denominator')
    B=raw//D
    if np.any(np.asarray(Z,dtype=np.int64)@B.T):raise ValueError('full integer kernel does not annihilate original zeros')
    return B,dict(exact_zero_parameterization=summary,congruence=congruence,
        native_free_columns=list(free),
        full_integer_kernel=True,argument='Every integral q has integral free entries z;integrality iffN*z divisible byD. H generates exactly those z.')


# Historical experiments/tests used this name before the exact dyadic lift.
full_denominator_two_kernel=full_dyadic_kernel


def full_smooth_kernel(Z):
    """Exact congruence lifting for denominators<=4096 with prime factors<=31."""
    _,summary,proof=exact_zero_parameterization(Z);D=proof['denominator'];remaining=D;factors=[]
    if type(D)is not int or not 1<=D<=4096:raise ValueError('finite smooth denominator<=4096required')
    for p in (2,3,5,7,11,13,17,19,23,29,31):
        while remaining%p==0:factors.append(p);remaining//=p
    if remaining!=1:raise ValueError('denominator has a prime outside the reviewed smooth set')
    free=proof['free_columns'];pivots=proof['pivot_columns'];d=Z.shape[1];f=len(free)
    N=np.zeros((d,f),dtype=np.int64)
    for j,axis in enumerate(free):N[axis,j]=D
    for row,axis in zip(proof['integer_reduced_rows'],pivots):N[axis]=[-int(row[j])for j in free]
    if np.max(np.abs(N),initial=0)>10**6:raise ValueError('finite integer-kernel height guard exceeded')
    H=np.eye(f,dtype=np.int64);divisor=1;index=1;levels=[]
    for prime in factors:
        image=N@H.T
        if np.any(image%divisor):raise ValueError('congruence lift lost its prior divisibility')
        K,step=prime_congruence_lattice(image//divisor,prime);H=K@H;divisor*=prime
        if np.max(np.abs(H),initial=0)>10**6:raise ValueError('bounded modular lift height exceeded')
        index*=step['triangular_lattice_index'];levels.append(dict(divisor=divisor,**step))
    raw=H@N.T
    if np.any(raw%D):raise ValueError('congruence lifting did not clear the full denominator')
    B=raw//D
    if np.any(np.asarray(Z,dtype=np.int64)@B.T):raise ValueError('smooth integer kernel lost an original zero equation')
    return B,dict(exact_zero_parameterization=summary,congruence=dict(prime_lift_levels=levels,triangular_lattice_index=index,
        full_congruence_lattice_proved_by_free_coordinate_decomposition=True),native_free_columns=list(free),
        full_integer_kernel=True,argument='Integral free entries generate every integer zero polynomial;each modular lift imposes exactly the next prime divisibility condition.')


def reduce_basis(B):
    from fpylll import IntegerMatrix,LLL
    b=IntegerMatrix.from_matrix(B.tolist());u=IntegerMatrix.identity(len(B));LLL.reduction(b,u,delta=.75,method='proved')
    reduced=np.asarray([[int(b[i,j])for j in range(b.ncols)]for i in range(b.nrows)],dtype=np.int64)
    U=[[int(u[i,j])for j in range(u.ncols)]for i in range(u.nrows)]
    if max(abs(x)for row in U for x in row)>10**7 or np.max(np.abs(B),initial=0)>10**7:
        raise ValueError('finite exact LLL transform envelope exceeded')
    det=exact_determinant(U)
    if abs(det)!=1 or np.any(np.asarray(U,dtype=np.int64)@B!=reduced):raise ValueError('LLL transformation is not an exact unimodular basis change')
    return reduced,dict(transform_determinant=det,integer_transformation_replayed=True,full_integer_lattice_preserved=True)


def exact_determinant(matrix):
    try:
        from flint import fmpz_mat
    except ImportError:
        from sympy import Matrix
        return int(Matrix(matrix).det(method='domain-ge'))
    return int(fmpz_mat(matrix).det())


def verify_cached_basis(raw,Z,free,expected_index):
    if any(type(v)is not int for row in raw for v in row):raise ValueError('exact integer cached rows required')
    C=np.asarray(raw,dtype=np.int64);Z=np.asarray(Z,dtype=np.int64)
    if (C.shape!=(len(free),Z.shape[1])or max(C.shape,default=0)>352
            or np.max(np.abs(C),initial=0)>10**6 or np.max(np.abs(Z),initial=0)>16 or np.any(Z@C.T)):
        raise ValueError('cached basis does not lie in this exact integer zero lattice')
    volume=abs(exact_determinant(C[:,free].tolist()))
    if volume!=expected_index:raise ValueError('cached integer basis is a proper sublattice,not the full zero lattice')
    return C,volume


def run(reference,relaxation,output,*,cap=25,seconds=110,basis_cache=None):
    import sympy as sp
    import gurobipy as gp
    if not 10<=seconds<=150 or not 2<=cap<=64:raise ValueError('finite lattice recovery budget required')
    started=time.monotonic();deadline=started+seconds;case,old=load_case(reference);prior=json.loads(relaxation.read_text())
    if prior['case']!=case or not prior.get('numeric_unit_gap_point'):raise ValueError('matching complete LP center required')
    _,Z=features(case['selected'],case['width']);Z=Z.astype(np.int64);B,proof=full_denominator_two_kernel(Z)
    if basis_cache is None:B,lll=reduce_basis(B)
    else:
        cache=json.loads(basis_cache.read_text())
        if cache['case']!=case:raise ValueError('cached basis belongs to another required chart')
        expected=proof['congruence'].get('triangular_lattice_index',1)
        C,volume=verify_cached_basis(cache['full_reduced_integer_basis'],Z,proof['native_free_columns'],expected)
        B=C;lll=dict(cached_basis_sha256=hashlib.sha256(basis_cache.read_bytes()).hexdigest(),
            free_coordinate_lattice_determinant=volume,exact_kernel_annihilation_and_equal_lattice_index_verified=True,
            full_integer_lattice_preserved=True)
    shift=copy_objective_shift(case);point=np.asarray(prior['numeric_unit_gap_point'])
    report=dict(format='cryptoqubo.denominator-two-integer-lattice-recovery.v1',status='lattice_prepared',case=case,
        reference_sha256=hashlib.sha256(reference.read_bytes()).hexdigest(),relaxation_sha256=hashlib.sha256(relaxation.read_bytes()).hexdigest(),
        source_face_sha256=prior['source_face_sha256'],integer_kernel_proof=proof,LLL=lll,
        full_reduced_integer_basis=B.tolist(),cap=cap,babai_trials=[],trace=[],public_catalog_mutated=False,
        global_coefficient_optimality_NOT_claimed=True,uniform_linear_compiler_proved=False)
    def save():report['seconds']=time.monotonic()-started;atomic_json(output,report)
    save();known=set(prior['known_constraint_words']);active=set();checker=HalfCubeOracle(case)
    _,F,h=rows(case,sorted(known));F=F.astype(np.int64);h=h.astype(np.int64)
    decomposition=babai_qr_rows(sp.Matrix(B.tolist()));hints=[];best_hint=None;best_quality=None;winner=None
    for scale in np.linspace(1,min(1.48,(cap-.25)/max(map(abs,point))),49):
        candidate,coordinates=babai_nearest_rows(sp.Matrix(B.tolist()),float(scale)*point,decomposition)
        q=np.asarray(candidate,dtype=np.int64);bound=assembled_score(candidate,shift)[0];bad=F@q<h
        quality=(max(0,bound-cap),int(np.count_nonzero(bad)),bound)
        if best_quality is None or quality<best_quality:best_quality=quality;best_hint=coordinates
        report['babai_trials'].append(dict(scale=float(scale),maxQ=bound,sampled_violations=quality[1]))
        if bound>cap or quality[1]:continue
        failed,audit=checker.scan(candidate,exact=True,deadline=deadline)
        if failed is None:break
        if failed:known.update(failed);continue
        winner=(candidate,audit);break
    save()
    if winner is None and deadline-time.monotonic()>5:
        with gp.Env(empty=True)as env:
            env.setParam('OutputFlag',0);env.setParam('ThreadLimit',1);env.start()
            with gp.Model('conditioned_full_integer_zero_lattice',env=env)as model:
                model.Params.Threads=1;model.Params.OutputFlag=0;model.Params.SoftMemLimit=1.
                model.Params.FeasibilityTol=1e-9;model.Params.IntFeasTol=1e-9;model.Params.MIPFocus=1;model.Params.Heuristics=.5;model.Params.SolutionLimit=1
                z=model.addMVar(len(B),vtype=gp.GRB.INTEGER,lb=-gp.GRB.INFINITY);q=B.T.astype(float)@z
                model.addConstr(q+shift<=cap);model.addConstr(q+shift>=-cap)
                z.Start=np.asarray(best_hint,dtype=float);z.VarHintVal=np.asarray(best_hint,dtype=float)
                distance=model.addMVar(len(old),lb=0);center=min(1.3,(cap-.5)/max(map(abs,point)))*point
                model.addConstr(distance>=q-center);model.addConstr(distance>=center-q);model.setObjective(distance.sum())
                def add(words):
                    fresh=sorted(set(map(int,words))-active)
                    if not fresh:return 0
                    active.update(fresh);known.update(fresh);_,A,b=rows(case,fresh)
                    projected=A.astype(np.int64)@B.T;model.addConstr(projected.astype(float)@z>=b.astype(float));return len(fresh)
                add(known)
                for iteration in range(30):
                    if deadline-time.monotonic()<3:break
                    model.Params.TimeLimit=min(10,deadline-time.monotonic()-2);model.optimize()
                    row=dict(iteration=iteration,status=int(model.Status),solutions=int(model.SolCount),active_rows=len(active));report['trace'].append(row);save()
                    if not model.SolCount:
                        if model.Status==gp.GRB.INFEASIBLE:report['status']='solver_full_coefficient_box_negative_NO_external_certificate';break
                        continue
                    coords=np.rint(z.X).astype(np.int64)
                    if np.max(np.abs(coords),initial=0)>10**7:raise ValueError('finite integer lattice coordinate envelope exceeded')
                    candidate=tuple(map(int,coords@B))
                    if np.any(Z@np.asarray(candidate))or assembled_score(candidate,shift)[0]>cap:raise ValueError('integer lattice candidate violated exact coefficient constraints')
                    bad,audit=checker.scan(candidate,exact=True,deadline=deadline)
                    if bad is None:break
                    if bad:
                        if not add(bad):raise ValueError('lattice integer counterexample was not new')
                        continue
                    winner=(candidate,audit);break
    if winner is not None:
        candidate,audit=winner;leaf,physical=export_audited_core(case,candidate,audit)
        report.update(status='verified_integer_counted_coefficient_improvement_REQUIRES_independent_replay',
            best_core_coefficients=candidate,integer_audit=audit,shared_leaf=leaf,disjoint_leaf=physical,actual_maxQ=physical['max_abs_coefficient'])
    elif report['status']=='lattice_prepared':report['status']='finite_lattice_recovery_no_incumbent_NOT_infeasibility'
    save();print(dict(status=report['status'],actual=report.get('actual_maxQ'),lattice_dimension=len(B),seconds=report['seconds']),flush=True);return report


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for name in ('reference','relaxation','output'):p.add_argument('--'+name,type=Path,required=True)
    p.add_argument('--cap',type=int,default=25);p.add_argument('--seconds',type=float,default=110)
    p.add_argument('--basis-cache',type=Path);a=p.parse_args()
    run(a.reference,a.relaxation,a.output,cap=a.cap,seconds=a.seconds,basis_cache=a.basis_cache)
