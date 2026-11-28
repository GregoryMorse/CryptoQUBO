"""Joint two-output code/phase search, small field LP first, exact cuts only.

Keep every inherited parent zero times the promoted input. A SAT master
chooses two output bits per care word, with their parity tied to the exact
carry and a free affine phase. First test output-energy differences (only
2*(input_width+1)+1 real variables). Survivors face the complete quadratic
zero/gap LP. Every learned clause has an integer Farkas replay; numerical
infeasibility, timeouts and master UNSAT are not global radix lower bounds.
"""
from itertools import combinations
from pathlib import Path
from threading import Timer
import argparse
import json
import sys
import time
import numpy as np

ROOT=Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:sys.path.insert(0,str(ROOT))
from scripts.compile_conditional_promoted_carry import compile_record
from scripts.probe_promoted_orbit_parent_band import audited_active_core
from scripts.probe_promoted_orbit_carry_cells import promoted_geometry
from scripts.search_canonical_monotone_pair_lift import field_matrix
from scripts.search_phase_threshold_benders import phase_cnf
from scripts.polish_streaming_fixed_leaf import features,common_denominator_candidates,atomic_json
from scripts.synthesize_promoted_carry_relation_cell import audit_sparse_conditional_cell
from scripts.synthesize_semantic_group_scalar_lift import read_parent_source


def exact_annihilation(G,Z,inequality_weights,zero_weights):
    """Fast int64 when proved safe; bounded Python big integers otherwise.

    Dual proof weights are NOT QUBO energy coefficients. A valid70-row
    field circuit can have L1>2**40 even when every design entry is0or+/-1.
    Never confuse a proof-recovery convenience cap with infeasibility.
    """
    l=tuple(map(int,inequality_weights));m=tuple(map(int,zero_weights))
    size=sum(map(abs,(*l,*m)))
    if size.bit_length()>4096:return False
    maximum=max(int(np.max(np.abs(G),initial=0)),int(np.max(np.abs(Z),initial=0)))
    if maximum==0:return True
    if size*maximum<2**61:
        total=np.asarray(l,dtype=np.int64)@G
        if m:total+=np.asarray(m,dtype=np.int64)@Z
        return not np.any(total)
    return all(sum(v*int(row[j]) for v,row in zip(l,G))+
        sum(v*int(row[j]) for v,row in zip(m,Z))==0 for j in range(G.shape[1]))


def recover_farkas(G,h,Z,inequality_ray,zero_ray):
    """Recover only dependencies that check exactly in bounded integers."""
    G=np.asarray(G,dtype=np.int64);h=np.asarray(h,dtype=np.int64);Z=np.asarray(Z,dtype=np.int64)
    ir=np.asarray(inequality_ray,dtype=float);zr=np.asarray(zero_ray,dtype=float)
    if not np.all(np.isfinite(ir)) or not np.all(np.isfinite(zr)):return None
    ii=np.flatnonzero(np.abs(ir)>1e-10);zz=np.flatnonzero(np.abs(zr)>1e-10)
    if not len(ii):return None
    gi=G[ii];zi=Z[zz];target=h[ii]
    def candidate(l,m):
        l=tuple(map(int,l));m=tuple(map(int,m))
        if any(v<0 for v in l) or sum(map(abs,(*l,*m))).bit_length()>4096:return None
        gap=sum(v*int(t) for v,t in zip(l,target))
        if gap<=0:return None
        if not exact_annihilation(gi,zi,l,m):return None
        return dict(inequality_weights=tuple((int(i),v) for i,v in zip(ii,l) if v),
            zero_weights=tuple((int(i),v) for i,v in zip(zz,m) if v),strict_integer_gap=gap)
    vals=np.abs(ir[ii]);mus=zr[zz]
    for scale in (*range(1,65),*(1<<j for j in range(7,21))):
        if max(np.max(vals*scale,initial=0),np.max(np.abs(mus*scale),initial=0))>=2**38:continue
        l=np.rint(scale*vals).astype(np.int64);m=np.rint(scale*mus).astype(np.int64)
        for sign in (-1,1):
            proof=candidate(l,sign*m)
            if proof:return proof
    # A three-output field at21inputs has69real parameters and can have a
    # minimal70-row dual circuit. The old64-row fallback silently missed it.
    if len(ii)+len(zz)>128:return None
    import sympy as sp
    from fractions import Fraction
    from math import gcd,lcm
    M=sp.Matrix(np.vstack((gi,zi)).T.tolist());basis=M.nullspace()
    attempts=list(basis)
    if len(basis)>1:
        _,pivots=M.rref();free=[i for i in range(len(ii)+len(zz)) if i not in pivots]
        for sign in (-1,1):
            estimate=(*vals,*(sign*mus))
            cs=[Fraction(float(estimate[i])).limit_denominator(1000000) for i in free]
            attempts.append(sum((sp.Rational(c.numerator,c.denominator)*b for c,b in zip(cs,basis)),sp.zeros(M.cols,1)))
    for vector in attempts:
        mult=lcm(*(int(v.q) for v in vector));v=[int(x*mult) for x in vector]
        divisor=gcd(*v)
        if not divisor:continue
        v=[x//divisor for x in v]
        for sign in (-1,1):
            proof=candidate([sign*x for x in v[:len(ii)]],[sign*x for x in v[len(ii):]])
            if proof:return proof
    return None


def replay_farkas(G,h,Z,proof):
    iw=proof['inequality_weights'];zw=proof['zero_weights'];G=np.asarray(G,dtype=np.int64)
    h=np.asarray(h,dtype=np.int64);Z=np.asarray(Z,dtype=np.int64)
    if not iw or len({i for i,v in iw})!=len(iw) or len({i for i,v in zw})!=len(zw):
        raise ValueError('distinct exact Farkas rows required')
    if (any(type(i) is not int or not 0<=i<len(G) or type(v) is not int or v<=0 for i,v in iw)
        or any(type(i) is not int or not 0<=i<len(Z) or type(v) is not int for i,v in zw)
        or sum(abs(v) for i,v in (*iw,*zw)).bit_length()>4096):
        raise ValueError('bounded literal Farkas integers required')
    gap=sum(v*int(h[i]) for i,v in iw)
    if (not exact_annihilation(G[[i for i,v in iw]],Z[[i for i,v in zw]],
        [v for i,v in iw],[v for i,v in zw]) or gap<=0 or gap!=proof['strict_integer_gap']):
        raise ValueError('integer Farkas dependence failed exact replay')
    return True


def code_master(X,carry,*,outputs=2,fix_first_code=True):
    """Phase order:constant,then each input coordinate. No fixed output chart."""
    A=np.column_stack((np.ones(len(X),dtype=np.int8),X));clauses,labels,nextvar=phase_cnf(A,carry)
    codes=[]
    if outputs not in (2,3,4):raise ValueError('two to four output code bits required')
    for t in labels:
        ports=tuple(nextvar+j+1 for j in range(outputs));nextvar+=outputs;codes.append(ports)
        a=ports[0]
        for j,b in enumerate(ports[1:],1):
            if j==outputs-1:target=t
            else:target=nextvar+1;nextvar+=1
            clauses.extend(([-a,-b,-target],[a,b,-target],[a,-b,target],[-a,b,target]))
            a=target
    # Independent global output complements put the first care code at00.
    # These only change the free constant arithmetic phase,not radix supports.
    if fix_first_code:clauses.extend([-v] for v in codes[0])
    return clauses,codes,nextvar,A


def potential_orders(outputs=2,canonical=False):
    """ALL17weak orders of V(a,b)=alpha*a+beta*b, including tie faces.

    The four lines alpha=0,beta=0,alpha=beta,alpha=-beta partition the
    plane into eight open cones,eight rays,and the origin. Integer interior
    representatives suffice because only signs of pair differences matter.
    """
    if canonical:
        if outputs==2:directions=[(-x-y,-y) for x,y in ((0,0),(1,0),(0,1),(1,1))]
        elif outputs==3:
            # WLOG alpha<=beta<=gamma<=0 using output complements/permutations.
            # Put a=-alpha,b=-beta,c=-gamma and x=a-b,y=b-c,z=c >=0.
            # The ONLY interior comparison plane is a=b+c, i.e. x=z.
            # Six faces in the x,z quadrant times y=0 or y>0 give12cases.
            directions=[(-x-y-z,-y-z,-z) for x,z in ((0,0),(1,0),(0,1),(1,1),(2,1),(1,2)) for y in (0,1)]
        else:raise ValueError('canonical two/three-state orders required')
        return tuple(tuple(sum(a*(c>>j&1) for j,a in enumerate(v)) for c in range(1<<outputs)) for v in directions)
    if outputs!=2:raise ValueError('full17orders are two-output only;three-output requires canonical gauge')
    directions=[(0,0),(1,0),(-1,0),(0,1),(0,-1),(1,1),(-1,-1),(1,-1),(-1,1)]
    directions.extend((a,b) for a in (-2,2) for b in (-1,1))
    directions.extend((a,b) for a in (-1,1) for b in (-2,2))
    return tuple(tuple(a*(c&1)+b*(c>>1) for c in range(4)) for a,b in directions)


def potential_order_filter(X,code_vars,lastvar,*,canonical=False):
    """Necessary QUBO property,not an optional Sidon or canonical-code proxy.

    E(x,1,a,b)-E(x,0,a,b)=D(x)+alpha*a+beta*b. If codes c0,c1
    are zeros at u=0,1,respectively,nonnegativity implies V(c1)<=V(c0).
    If their parities differ,both crossed codes have a positive wrong-parity
    gap,so the inequality is STRICT. Keep every weak-order face,including
    ties;dropping the rays would incorrectly exclude legitimate QUBOs.
    """
    if len(X)%2 or len(code_vars)!=len(X):raise ValueError('complete paired promoted inputs required')
    for i in range(0,len(X),2):
        if X[i,-1]!=0 or X[i+1,-1]!=1 or np.any(X[i,:-1]!=X[i+1,:-1]):
            raise ValueError('consecutive care rows must be the same old word at u0,u1')
    outputs=len(code_vars[0]);orders=potential_orders(outputs,canonical)
    selectors=tuple(lastvar+i+1 for i in range(len(orders)));clauses=[list(selectors)]
    for r,values in zip(selectors,orders):
        for i in range(0,len(X),2):
            for a in range(1<<outputs):
                for b in range(1<<outputs):
                    wrong=(a.bit_count()^b.bit_count())&1
                    if values[b]<values[a] or (values[b]==values[a] and not wrong):continue
                    clauses.append([-r,*(-v if a>>j&1 else v for j,v in enumerate(code_vars[i])),
                        *(-v if b>>j&1 else v for j,v in enumerate(code_vars[i+1]))])
    return clauses,selectors[-1],dict(weak_order_cases=len(orders),paired_rows=len(X)//2,
        exact_necessary_clauses=len(clauses),tie_faces_included=True,
        canonical_output_gauge=canonical,QUBO_maxQ_invariance_NOT_claimed=True)


def output_field_matrix(X,codes,outputs):
    if outputs==2:return field_matrix(X,codes)
    A=np.column_stack((X,np.ones(len(X),dtype=np.int8)))
    selected=np.asarray([[int(c)>>j&1 for j in range(outputs)] for c in codes],dtype=np.int8)
    parity=np.asarray([int(c).bit_count()&1 for c in codes],dtype=np.int8);parts=[];rhs=[]
    for out in range(1<<outputs):
        bits=tuple(out>>j&1 for j in range(outputs))
        columns=[(bits[j]-selected[:,j])[:,None]*A for j in range(outputs)]
        columns.extend((bits[j]*bits[k]-selected[:,j]*selected[:,k])[:,None] for j,k in combinations(range(outputs),2))
        parts.append(np.column_stack(columns));rhs.append(parity^(out.bit_count()&1))
    return np.vstack(parts),np.concatenate(rhs)


def oracle(env,X,codes,kind,seconds,outputs=2):
    import gurobipy as gp
    N=len(X);inputs=X.shape[1];words=np.asarray([sum(int(v)<<j for j,v in enumerate(row)) for row in X],dtype=np.uint64)
    parity=np.asarray([int(c).bit_count()&1 for c in codes],dtype=np.int8)
    if kind=='field':
        G,h=output_field_matrix(X,codes,outputs);Z=np.zeros((0,G.shape[1]),dtype=np.int8)
    elif kind=='quadratic':
        _,G=features(np.concatenate([words+(out<<inputs) for out in range(1<<outputs)]),inputs+outputs)
        h=np.concatenate([((out.bit_count()&1)!=parity).astype(np.int8) for out in range(1<<outputs)])
        _,Z=features(words+(codes.astype(np.uint64)<<inputs),inputs+outputs)
    else:raise ValueError('field or quadratic oracle required')
    with gp.Model('exact_cut_'+kind+'_two_output_relation',env=env) as model:
        model.Params.Threads=1;model.Params.SoftMemLimit=.6;model.Params.Method=1
        model.Params.TimeLimit=seconds;model.Params.FeasibilityTol=1e-9
        model.Params.DualReductions=0;model.Params.InfUnbdInfo=1
        q=model.addMVar(G.shape[1],lb=-gp.GRB.INFINITY)
        ci=model.addConstr(G.astype(float)@q>=h.astype(float))
        cz=model.addConstr(Z.astype(float)@q==0) if len(Z) else None
        model.optimize()
        if model.SolCount:
            if np.min(G@q.X-h)<-1e-7 or (len(Z) and np.max(np.abs(Z@q.X))>1e-7):
                return dict(status='numeric_point_failed_residual_check')
            if kind=='field':return dict(status='field_feasible')
            care=tuple((int(w),int(t)) for w,t in zip(words,parity))
            for candidate in common_denominator_candidates(q.X,Z,maximum=1000000,denominator_limit=1024):
                cell=audit_sparse_conditional_cell(inputs,outputs,candidate,care)
                if cell:return dict(status='integer_quadratic_care_graph',integer_cell=cell,parity_by_live_pattern=care)
            return dict(status='numeric_quadratic_point_NOT_integer_certificate',coefficients=tuple(map(float,q.X)))
        if model.Status!=gp.GRB.INFEASIBLE:return dict(status='oracle_timeout_or_unresolved',numeric_status=int(model.Status))
        proof=recover_farkas(G,h,Z,ci.FarkasDual,cz.FarkasDual if cz is not None else ())
        if proof is None:return dict(status='numeric_infeasibility_without_exact_cut',kind=kind,outputs=outputs,
            codes=tuple(map(int,codes)),numeric_inequality_ray=tuple(map(float,ci.FarkasDual)),
            numeric_zero_ray=tuple(map(float,cz.FarkasDual)) if cz is not None else (),
            field_or_quadratic_parameters=G.shape[1],
            nonzero_ray_support=int(np.sum(np.abs(ci.FarkasDual)>1e-10))+
                (int(np.sum(np.abs(cz.FarkasDual)>1e-10)) if cz is not None else 0))
        replay_farkas(G,h,Z,proof)
        rows=sorted({i%N for i,v in proof['inequality_weights']}|{i for i,v in proof['zero_weights']})
        return dict(status='exact_obstruction',kind=kind,outputs=outputs,rows=rows,
            codes=tuple(int(codes[i]) for i in rows),farkas=proof)


def replay_code_cut(X,proof):
    N=len(X);codes=np.zeros(N,dtype=np.int8);rows=proof['rows'];outputs=proof.get('outputs',2)
    if outputs not in (1,2,3,4,5):raise ValueError('finite literal output count required')
    if len(rows)!=len(proof['codes']) or len(set(rows))!=len(rows):raise ValueError('literal distinct code core required')
    for i,c in zip(rows,proof['codes']):
        if type(i) is not int or not 0<=i<N or type(c) is not int or not 0<=c<1<<outputs:raise ValueError('invalid code core')
        codes[i]=c
    if any(i%N not in rows for i,v in proof['farkas']['inequality_weights']) or any(i not in rows for i,v in proof['farkas']['zero_weights']):
        raise ValueError('Farkas support depends on missing code labels')
    if proof['kind']=='field':G,h=output_field_matrix(X,codes,outputs);Z=np.zeros((0,G.shape[1]),dtype=np.int8)
    elif proof['kind']=='quadratic':
        inputs=X.shape[1];words=np.asarray([sum(int(v)<<j for j,v in enumerate(row)) for row in X],dtype=np.uint64)
        _,G=features(np.concatenate([words+(out<<inputs) for out in range(1<<outputs)]),inputs+outputs)
        p=np.asarray([int(c).bit_count()&1 for c in codes],dtype=np.int8)
        h=np.concatenate([((out.bit_count()&1)!=p).astype(np.int8) for out in range(1<<outputs)])
        _,Z=features(words+(codes.astype(np.uint64)<<inputs),inputs+outputs)
    else:raise ValueError('unknown code-cut theory')
    return replay_farkas(G,h,Z,proof['farkas'])


def resume_code_cuts(prior,source,X,code_vars,outputs,filter_info):
    """Reuse only terminal incomplete work, after exact source/domain replay."""
    allowed={'deadline','iteration_limit','SAT_master_timeout','oracle_timeout_or_unresolved',
        'numeric_infeasibility_without_exact_cut','deadline_during_oracle'}
    if (prior.get('format')!='cryptoqubo.exact-code-field-Benders.v1' or prior.get('status') not in allowed
        or prior['source']!=json.loads(json.dumps(source)) or prior['outputs']!=outputs
        or not prior['all_parent_zero_codes_required'] or prior['max_port_increment']!=6):
        raise ValueError('matching terminal incomplete code/phase search required for resume')
    old=prior.get('potential_order_filter')
    if bool(old)!=bool(filter_info):raise ValueError('resume changed potential-order domain')
    if old and any(old.get(key,False)!=filter_info.get(key,False) for key in
        ('weak_order_cases','paired_rows','tie_faces_included','canonical_output_gauge')):
        raise ValueError('resume changed canonical output gauge or tie faces')
    cuts=[];clauses=[];seen=set()
    for proof in prior['cuts']:
        replay_code_cut(X,proof)
        clause=[-v if c>>j&1 else v for i,c in zip(proof['rows'],proof['codes']) for j,v in enumerate(code_vars[i])]
        if clause!=proof['learned_clause'] or tuple(clause) in seen:raise ValueError('resumed exact clause changed or repeated')
        seen.add(tuple(clause));cuts.append(proof);clauses.append(clause)
    return cuts,clauses


def run(source,output,*,seconds=60,iterations=3000,potential_filter=False,outputs=2,canonical_potential=False,resume=None):
    import gurobipy as gp
    from pysat.solvers import Solver
    from pysat.card import CardEnc
    if not 1<=seconds<=120 or not 1<=iterations<=5000 or outputs not in (2,3,4):raise ValueError('finite relation Benders experiment required')
    if outputs==4 and potential_filter:raise ValueError('four-state order enumeration not implemented;use the unfiltered exact field oracle')
    if canonical_potential and not potential_filter:raise ValueError('canonical gauge requires its potential filter')
    start=time.monotonic();base=audited_active_core(source);g=promoted_geometry(base);inputs=base['width']+1
    X=np.asarray([[w>>j&1 for j in range(inputs)] for w in g['words']],dtype=np.int8)
    carry=np.asarray([g['carry']>>i&1 for i in range(len(X))],dtype=np.int8)
    cnf,code_vars,nvars,A=code_master(X,carry,outputs=outputs,fix_first_code=not canonical_potential)
    filter_info=None
    if potential_filter:
        extra,nvars,filter_info=potential_order_filter(X,code_vars,nvars,canonical=canonical_potential);cnf.extend(extra)
    charged=[i+2 for i,v in enumerate(base['left_weights']) if not v]
    if len(charged)>4-outputs:
        bound=CardEnc.atmost(charged,bound=4-outputs,top_id=nvars);cnf.extend(bound.clauses);nvars=bound.nv
    cuts=[]
    if resume:
        prior=json.loads(resume.read_text());cuts,clauses=resume_code_cuts(prior,source,X,code_vars,outputs,filter_info);cnf.extend(clauses)
    report=dict(format='cryptoqubo.exact-code-field-Benders.v1',source=source,
        modulus=g['modulus'],status='running',care_rows=len(X),inputs=inputs,outputs=outputs,
        all_parent_zero_codes_required=True,max_port_increment=6,cuts=cuts,
        potential_order_filter=filter_info,
        resumed_from=str(resume) if resume else None,imported_exact_cuts=len(cuts),
        field_LPs=0,quadratic_LPs=0,public_catalog_mutated=False,uniform_linear_compiler_proved=False)
    deadline=start+seconds
    def save():report['seconds']=time.monotonic()-start;atomic_json(output,report)
    save()
    with gp.Env(empty=True) as env:
        env.setParam('OutputFlag',0);env.setParam('ThreadLimit',1);env.start()
        with Solver(name='g4',bootstrap_with=cnf,with_proof=True) as master:
            for iteration in range(iterations):
                if time.monotonic()>=deadline:report['status']='deadline';break
                timer=Timer(min(2,max(.01,deadline-time.monotonic())),master.interrupt);timer.daemon=True;timer.start()
                answer=master.solve_limited(expect_interrupt=True);timer.cancel();master.clear_interrupt()
                if answer is None:report['status']='SAT_master_timeout';break
                if not answer:
                    report.update(status='SAT_master_reported_UNSAT_fixed_inherited_chart_only',SAT_proof_NOT_independently_checked=master.get_proof());break
                true={v for v in master.get_model() if v>0}
                codes=np.asarray([sum(int(v in true)<<j for j,v in enumerate(ports)) for ports in code_vars],dtype=np.int8)
                phase=tuple(int(i+1 in true) for i in range(inputs+1))
                if np.any((A@np.asarray(phase)+carry)%2!=np.asarray([int(c).bit_count()&1 for c in codes])):raise ValueError('phase-code CNF failed arithmetic replay')
                report['field_LPs']+=1;point=oracle(env,X,codes,'field',min(1,max(.01,deadline-time.monotonic())),outputs)
                if point['status']=='field_feasible':
                    report['quadratic_LPs']+=1;point=oracle(env,X,codes,'quadratic',min(2,max(.01,deadline-time.monotonic())),outputs)
                if point['status']=='integer_quadratic_care_graph':
                    cell=dict(source=source,input_axes=tuple(range(inputs)),outputs=outputs,affine_phase=phase,
                        integer_cell=point['integer_cell'],parity_by_live_pattern=point['parity_by_live_pattern'])
                    built=compile_record(cell,exact_local_minimum=True)
                    if built['port_accounting']['increment']>6:raise ValueError('exact physical step budget violated')
                    report.update(status='verified_code_field_constructed_lift',cell=cell,compiled=built);break
                if point['status']!='exact_obstruction':
                    status='deadline_during_oracle' if point['status']=='oracle_timeout_or_unresolved' and time.monotonic()>=deadline else point['status']
                    report.update(status=status,unresolved_point=point);break
                replay_code_cut(X,point)
                clause=[-var if code>>j&1 else var for i,code in zip(point['rows'],point['codes']) for j,var in enumerate(code_vars[i])]
                point['learned_clause']=clause;cuts.append(point);master.add_clause(clause)
                if iteration%25==0:save()
            else:report['status']='iteration_limit'
    save();print({k:report.get(k) for k in ('status','field_LPs','quadratic_LPs','seconds')},flush=True);return report


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);sources=p.add_mutually_exclusive_group(required=True)
    sources.add_argument('--seed',type=Path);sources.add_argument('--source',type=Path)
    p.add_argument('--output',type=Path,required=True);p.add_argument('--seconds',type=float,default=60)
    p.add_argument('--iterations',type=int,default=3000);p.add_argument('--potential-filter',action='store_true')
    p.add_argument('--outputs',type=int,choices=(2,3,4),default=2);p.add_argument('--canonical-potential',action='store_true')
    p.add_argument('--parent',type=int)
    p.add_argument('--resume',type=Path);a=p.parse_args()
    if a.seed:
        d=json.loads(a.seed.read_text());source=compile_record(d['cell'],exact_local_minimum=True)['shared_leaf']
    else:
        source=read_parent_source(a.source,a.parent)
    run(source,a.output,seconds=a.seconds,iterations=a.iterations,potential_filter=a.potential_filter,
        outputs=a.outputs,canonical_potential=a.canonical_potential,resume=a.resume)
