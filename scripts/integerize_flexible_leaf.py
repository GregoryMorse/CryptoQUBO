"""Fit exact integer coefficients to verified alternate inverse representatives."""

import argparse
from itertools import combinations
import json
from pathlib import Path
import sys
import time

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from compiler.projective_qubo import lift_matrix
from sat_qubo.shared_inverse_leaf import (SHARED_CATALOG, complement_shared_leaf, compile_shared_inverse_leaf,
    inverse_leaf_fingerprint, metrics, shared_leaf_rank, verify_shared_leaf)
from scripts.compress_catalog_affine_ports import digest
from scripts.fit_flexible_projective_fibers import inverse_fibers
from scripts.gray_half_cube_oracle import GrayHalfCubeOracle
from scripts.optimize_projective_leaf import half_rows, solve_master
from scripts.polish_streaming_fixed_leaf import atomic_json
from scripts.probe_routed_leaf_separator import FIELDS, lattice_basis
from scripts.quantize_routed_inverse_leaf import nearest, repair, weighted_qr
from scripts.sweep_native_leaf_gauges import gauge_between, gauge_sweep


def routed_cap_ok(q, n, cap, axes):
    """Check the constructive coefficient budget for the automatic guards."""
    axes = set(axes)
    reserve = n//2+1
    return (int(q[-1])==0 and all(
        -2*cap<=h<=2*(cap-reserve) if i in axes else abs(h)<=cap for i,h in enumerate(q[:n]))
        and all(abs(v)<=cap*(1+bool(axes.intersection(edge)))
                for edge,v in zip(combinations(range(n),2),q[n:-1])))


def lazy_integer_fit(chart, root, L, Z, initial, target, cap, deadline, oracle, *, centered,
                     copy_budget=0, fixed_axes=None, kernel=None):
    """Keep branching state while adding exact semantic cuts at incumbents."""
    import gurobipy as gp

    n = chart['variables']
    if not 0<=copy_budget<=min(6,n) or (copy_budget and cap<2*(n//2+1)):
        raise ValueError('invalid bounded routing plan for the automatic guard')
    if fixed_axes is not None and (len(set(fixed_axes))!=copy_budget or not all(0<=i<n for i in fixed_axes)):
        raise ValueError('fixed copy axes did not match the copy budget')
    F, rhs = half_rows(chart,root,initial)
    edge = L[n:-1]
    stats = dict(method='gurobi_lazy_full_cube', centered=centered, initial_rows=len(F),
                 incumbents=0, cut_rows=0, repeated_rows=0, copy_budget=copy_budget)
    result, errors, learned = [], [], set()
    mask = (1<<n)-1
    if kernel is not None:
        B, offset, radius = kernel
        if not 1<=radius<=8 or B.shape[0]!=len(target) or offset.shape!=(len(target),):
            raise ValueError('bounded zero-kernel coordinates required')
        if np.any(Z@B) or np.any(Z@offset):
            raise ValueError('an integer kernel moved pinned zeros')
    else:
        B,offset,radius = None,None,None

    with gp.Env(empty=True) as env:
        env.setParam('OutputFlag',0)
        env.start()
        with gp.Model(env=env) as model:
            model.Params.Threads = 1
            model.Params.SoftMemLimit = 0.36
            model.Params.TimeLimit = max(0.01, deadline-time.monotonic())
            model.Params.LazyConstraints = 1
            model.Params.FeasibilityTol = 1e-8
            model.Params.IntFeasTol = 1e-8
            model.Params.MIPFocus = 1
            bound = cap*(n if copy_budget else n//2)
            if B is None:
                v = model.addMVar(len(target),vtype=gp.GRB.INTEGER,lb=-bound,ub=bound)
                affine = v
            else:
                v = model.addMVar(B.shape[1],vtype=gp.GRB.INTEGER,lb=-radius,ub=radius)
                affine = B@v+offset
            model.addConstr(F@affine>=rhs)
            if B is None:
                model.addConstr(Z@v==0)
            selector = []
            if copy_budget:
                if fixed_axes is None:
                    z = model.addMVar(n,vtype=gp.GRB.BINARY)
                    selector = z.tolist()
                    model.addConstr(z.sum()==copy_budget)
                else:
                    z = np.isin(np.arange(n),fixed_axes).astype(np.int64)
                touched = np.zeros((len(edge),n),dtype=np.int64)
                for j,(u,w) in enumerate(combinations(range(n),2)):
                    touched[j,u] = touched[j,w] = 1
                for direction in (-1,1):
                    model.addConstr((direction*edge)@affine<=2*cap)
                    model.addConstr((direction*edge)@affine<=cap+cap*(touched@z))
                model.addConstr((-L[:n])@affine<=cap+cap*z)
                model.addConstr(L[:n]@affine<=cap+(cap-2*(n//2+1))*z)
            else:
                model.addConstr(edge@affine<=cap)
                model.addConstr(edge@affine>=-cap)
            center = np.clip(np.rint(target),-bound,bound)
            variables = v.tolist()
            if B is None:
                for i in np.argsort(np.abs(target-center))[:24]:
                    variables[int(i)].VarHintVal = int(center[i])
            else:
                v.Start = np.zeros(B.shape[1])
                stats.update(kernel_dimension=B.shape[1],kernel_radius=radius)
            if centered:
                t = model.addMVar(len(target) if B is None else B.shape[1],lb=0)
                shift = v-center if B is None else v
                model.addConstr(shift<=t)
                model.addConstr(-shift<=t)
                model.setObjective(t.sum())

            def callback(m, where):
                if where!=gp.GRB.Callback.MIPSOL:
                    return
                try:
                    point = np.array(m.cbGetSolution(variables))
                    d = np.rint(point).astype(np.int64)
                    y = d if B is None else B@d+offset
                    q = L@y
                    if selector:
                        chosen = np.asarray(m.cbGetSolution(selector))
                        z_value = np.rint(chosen).astype(np.int64)
                        axes = np.flatnonzero(z_value).tolist()
                        fits = (np.max(np.abs(chosen-z_value))<=1e-6 and len(axes)==copy_budget
                                and routed_cap_ok(q,n,cap,axes))
                    elif fixed_axes is not None:
                        axes = list(fixed_axes)
                        fits = routed_cap_ok(q,n,cap,axes)
                    else:
                        axes = []
                        fits = np.max(np.abs(edge@y))<=cap
                    if np.max(np.abs(point-d))>1e-6 or np.any(F@y<rhs) or np.any(Z@y) or not fits:
                        raise ValueError('incumbent violated the exact static integer master')
                    stats['incumbents'] += 1
                    bad,audit = oracle.scan(q,exact=True,batch=300,deadline=deadline)
                    if bad is None:
                        m.terminate()
                        return
                    if not bad:
                        if audit['status']!='verified' or audit['assignments']!=1<<n:
                            raise ValueError('missing full-cube incumbent audit')
                        result.append(y)
                        stats['selected_axes'] = axes
                        m.terminate()
                        return
                    cut_words = {w^mask if w>>root&1 else w for w in bad}
                    R,b = half_rows(chart,root,cut_words)
                    for row,value in zip(R,b):
                        if row@y>=value:
                            raise ValueError('nonviolated word produced by exact counterexample oracle')
                        rr = row if B is None else row@B
                        bb = value if B is None else value-row@offset
                        ids = np.flatnonzero(rr)
                        m.cbLazy(gp.LinExpr(rr[ids].tolist(),[variables[int(i)] for i in ids])>=int(bb))
                    stats['cut_rows'] += len(cut_words-learned)
                    stats['repeated_rows'] += len(cut_words&learned)
                    learned.update(cut_words)
                except Exception as exc:
                    errors.append(exc)
                    m.terminate()

            model.optimize(callback)
            if errors:
                raise errors[0]
            stats.update(solver_status=int(model.Status), nodes=int(model.NodeCount), seconds=model.Runtime)
    return (result[0] if result else None), stats, learned


def run(path, output, cap, seconds, use_lattice, *, engine='scip', centered=False, prior=None,
        legacy_chart=None, center_legacy=False, kernel_radius=0, guide_blend=1.,live_parent=False):
    saved = json.loads(path.read_bytes())
    if legacy_chart is not None:
        from sat_qubo.modular_cache import DEFAULT_MODULAR_CACHE
        from scripts.search_adaptive_inverse_section import legacy
        if digest(DEFAULT_MODULAR_CACHE)!=saved['legacy_source_sha256']:
            raise ValueError('legacy source changed since rational verification')
        data = next(x for x in saved['charts'] if x['chart']==legacy_chart)
        source = legacy(data['modulus'])
    else:
        data = saved
        source = compile_shared_inverse_leaf(data['modulus'])
    stamp = digest(SHARED_CATALOG)
    if (data['status']!='verified_rational'
            or data.get('parent_fingerprint',data.get('source_parent_fingerprint'))!=inverse_leaf_fingerprint(source)):
        raise ValueError("verified current rational source required")
    if live_parent:
        source = compile_shared_inverse_leaf(data['modulus'])
    record = data["rational_certificate"]
    native = record["numerator_leaf"]
    n,m = native["variables"],native["modulus"]
    if not 3 <= n <= 20 or m not in (59,61,67,71,73,79) or native["auxiliary_bits"]:
        raise ValueError("bounded zero-auxiliary leaf required")
    verified = verify_shared_leaf(native)
    g = min(verified["all_zero_words"],key=lambda w:(metrics(complement_shared_leaf(native,w))["maxQ"],w))
    chart = complement_shared_leaf(native,g)
    native_gauge = gauge_between(source,chart)
    root,mask = n-1,(1<<n)-1
    canonical = lambda w:min(w,w^mask)
    raw_zeros = {canonical(w^g) for w in verified["all_zero_words"]}
    fib = inverse_fibers(chart)
    zeros = {min(raw_zeros&set(ws)) for ws in fib.values()}
    if len(zeros)!=(m-1)//2 or 0 not in zeros:
        raise ValueError("choose one trusted representative per complement fiber")
    L, subset = lift_matrix(n,root)
    Q = np.asarray(chart["coefficients"],dtype=np.int64)
    pair = L[n:-1]
    if np.any(L@Q[subset]!=Q):
        raise ValueError("rational seed failed the exact projective lift image")
    oracle = GrayHalfCubeOracle(dict(chart,width=n))
    bad,audit = oracle.scan(Q,exact=True,batch=256)
    D = record["gap_denominator"]
    if bad or audit["status"]!="verified" or int(audit["minimum_invalid_energy"])!=D:
        raise ValueError("rational source energy scale did not replay")
    Z,_ = half_rows(chart,root,zeros)
    target = Q[subset].astype(float)/D
    peak = float(np.max(np.abs(pair@target)))
    if peak>=cap:
        raise ValueError("pair cap leaves no integerization headroom")
    target *= (1+cap/peak)/2
    if center_legacy or guide_blend<1.:
        old = complement_shared_leaf(source,native_gauge)
        cp = np.asarray(old['coefficients'],dtype=np.int64)
        if np.any(L@cp[subset]!=cp) or np.any(Z@cp[subset]):
            raise ValueError('integer continuation center does not preserve the required chart and witnesses')
        if not zeros<=set(verify_shared_leaf(old)['all_zero_words']):
            raise ValueError('previous integer certificate failed witness containment')
        if center_legacy:
            target = cp[subset].astype(float)
        else:
            target = guide_blend*target+(1-guide_blend)*cp[subset]
    near,_ = oracle.scan(Q.astype(float)/(4*D),batch=1200)
    active = {canonical(w) for w in near} | {canonical(w^(1<<i)) for w in zeros for i in range(n)}
    active -= zeros
    if prior is not None:
        old = json.loads(prior.read_bytes())
        if old['seed_rational_sha256']!=digest(path) or old['pinned_complement_words']!=sorted(zeros):
            raise ValueError('counterexample pool must come from the same rational chart and witness gauge')
        words = old['active_words']
        if any(type(w) is not int or not 0<=w<=mask or w!=canonical(w) for w in words):
            raise ValueError('bad imported counterexample words')
        active.update(set(words)-zeros)
    deadline = time.monotonic()+seconds
    result = dict(status="running",modulus=m,copies=0,source_shared_sha256=stamp,
                  parent_fingerprint=inverse_leaf_fingerprint(source),requested_pair_cap=cap,
                  seed_rational=path.as_posix(),seed_rational_sha256=digest(path),seed_catalog_sha256=saved["source_shared_sha256"],
                  legacy_source_sha256=saved.get('legacy_source_sha256') if legacy_chart else None,
                  centered_on_verified_integer=center_legacy,
                  rebased_verified_guide=live_parent,
                  guide_blend=guide_blend,kernel_radius=kernel_radius,
                  profiles=[dict(axes=[],gauge=native_gauge)],pinned_complement_words=sorted(zeros),
                  candidate=None, trials=[], engine=engine, inherited_pool=prior.as_posix() if prior else None)

    def accept(v,step):
        q = L@v
        bad,full = oracle.scan(q,exact=True,deadline=deadline,batch=450)
        step["replay"] = full["status"]
        if bad:
            step["replaying_counterexamples"] = sorted({canonical(w) for w in bad})
            active.update(canonical(w) for w in bad)
            return False
        if full["status"]!="verified":
            return False
        if not zeros<=set(full["all_zero_words"]) or np.max(np.abs(q[n:-1]))>cap:
            raise AssertionError("integer candidate lost a required witness or the pair budget")
        leaf = {**{k:chart[k] for k in FIELDS},"coefficients":q.tolist()}
        leaf["verification"] = verify_shared_leaf(leaf)
        scan, child = gauge_sweep(leaf)
        child.update(construction_type="integer_refit_alternate_inverse_representatives",source_variables=n,
                     uniform_linear_recurrence_proved=False,global_minimality_proved=False)
        result.update(integer_pair_cap=scan["pair_invariant"],gauge_sweep=scan,cap=scan["minimum_raw_cap"],
                      candidate=child,profiles=[dict(axes=[],gauge=native_gauge^scan["winning_gauge"])])
        print("VERIFIED",m,n,result["cap"],result["integer_pair_cap"],flush=True)
        return True

    if use_lattice:
        basis = lattice_basis(Z)
        moves = np.stack((basis,-basis),axis=1).reshape(-1,basis.shape[1])
        rng = np.random.default_rng(m)
        stop = min(deadline,time.monotonic()+seconds*.33)
        for k in range(24):
            if time.monotonic()>=stop:
                break
            active0 = len(active)
            F,rhs = half_rows(chart,root,active)
            A = np.vstack((F,pair,-pair))
            b = np.r_[rhs,np.full(2*len(pair),-cap,dtype=np.int64)]
            guide = target if not k else target+rng.normal(0,.4+(k%4)*.35,len(target))
            q0 = nearest(weighted_qr(basis,A,guide,b),guide,basis)
            y,loss,joint = repair(q0,A,b,moves,A@moves.T,rng,stop,pair_lookahead=True)
            step = dict(method="lattice_repair",active=active0,loss=loss,joint_moves=joint)
            result["trials"].append(step)
            if not loss and accept(y,step):
                break
    if engine=='gurobi' and result['candidate'] is None and time.monotonic()+.2<deadline:
        kernel = None
        if kernel_radius:
            basis = lattice_basis(Z)
            F,b = half_rows(chart,root,active)
            bounds = np.vstack((F,pair,-pair)); floor = np.r_[b,np.full(2*len(pair),-cap)]
            origin = nearest(weighted_qr(basis,bounds,target,floor),target,basis)
            deficit = np.maximum(0,floor-bounds@origin)
            result['rounded_origin_deficit'] = dict(count=int(np.count_nonzero(deficit)),peak=int(deficit.max()),
                                                    sum=int(deficit.sum()),basis_rows=len(basis))
            kernel = basis.T,origin,kernel_radius
        # Leave bounded time to independently verify and gauge the accepted point.
        proposal, row, learned = lazy_integer_fit(chart,root,L,Z,active,target,cap,deadline-1.,oracle,
                                                       centered=centered,kernel=kernel)
        active.update(learned)
        result['trials'].append(row)
        if proposal is not None and not accept(proposal,row):
            raise ValueError('callback result did not independently replay')
        print('LAZY',m,cap,row,flush=True)
    for i in range(7 if engine=='scip' else 0):
        remain = deadline-time.monotonic()
        if result["candidate"] is not None or remain<1 or len(active)>9000:
            break
        F,rhs = half_rows(chart,root,active)
        stat,points,dual = solve_master(F,rhs,Z,L,np.zeros(len(target),dtype=np.int64),cap,min(14,remain),i,
                                        pair_only_width=n,warm_enabled=False,partial_hint=target)
        row = dict(method="integer_master",active=len(F),status=stat,points=len(points),numerical_bound=dual)
        result["trials"].append(row)
        for v in points:
            if accept(v,row):
                break
            if use_lattice and row["replay"]=="violated" and deadline-time.monotonic()>=.8:
                R,b = half_rows(chart,root,active)
                A = np.vstack((R,pair,-pair))
                req = np.r_[b,np.full(2*len(pair),-cap,dtype=np.int64)]
                fixed,loss,joint = repair(v,A,req,moves,A@moves.T,rng,min(deadline,time.monotonic()+3),
                                          steps=180,pair_lookahead=True)
                trial = dict(method="integer_incumbent_lattice_repair",loss=loss,joint_moves=joint)
                result["trials"].append(trial)
                if not loss and accept(fixed,trial):
                    break
        print("INTEGER",m,cap,stat,len(points),len(active),flush=True)
        result["active_words"] = sorted(active)
        atomic_json(output,result)
        if stat=="infeasible":
            break
    if digest(SHARED_CATALOG)!=stamp:
        raise ValueError("catalog changed while fitting")
    result["status"] = "verified" if result["candidate"] is not None else "bounded_no_verified_integer"
    result["active_words"] = sorted(active)
    if result["candidate"] is not None:
        result["strict_rank_improvement"] = shared_leaf_rank(result["candidate"])<shared_leaf_rank(source)
    atomic_json(output,result)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("seed",type=Path)
    p.add_argument("output",type=Path)
    p.add_argument("--cap",type=int,choices=range(32,801),required=True)
    p.add_argument("--seconds",type=int,choices=range(1,91),default=65)
    p.add_argument("--lattice",action="store_true")
    p.add_argument('--engine',choices=('scip','gurobi'),default='scip')
    p.add_argument('--centered',action='store_true',help='guide Gurobi toward the rounded rational seed')
    p.add_argument('--reuse-cuts',type=Path,help='receipt with active words in the same gauge')
    p.add_argument('--legacy-chart',choices=('legacy',),help='read a rational result on the verified legacy decoder')
    p.add_argument('--center-legacy',action='store_true',help='use the verified integer center, if it covers the same words')
    p.add_argument('--kernel-radius',type=int,choices=range(0,9),default=0)
    p.add_argument('--guide-blend',type=float,default=1.)
    p.add_argument('--live-parent',action='store_true',help='replay a legacy guide on the currently published affine decoder')
    a = p.parse_args()
    if a.output.exists():
        p.error("fresh output required")
    if a.centered and a.engine!='gurobi':
        p.error('--centered requires the Gurobi engine')
    if a.center_legacy and (not a.legacy_chart or not a.centered):
        p.error('--center-legacy requires an integer-centered legacy fit')
    if not 0.<a.guide_blend<=1. or (a.guide_blend<1. and (not a.legacy_chart or a.center_legacy)):
        p.error('guide blend requires an existing legacy certificate on the same witness set')
    if a.kernel_radius and (a.engine!='gurobi' or a.lattice):
        p.error('bounded kernel search requires Gurobi without the independent lattice heuristic')
    if a.live_parent and not a.legacy_chart:
        p.error('live-parent rebase is only needed when reusing a legacy guide')
    run(a.seed,a.output,a.cap,a.seconds,a.lattice,engine=a.engine,centered=a.centered,prior=a.reuse_cuts,
        legacy_chart=a.legacy_chart,center_legacy=a.center_legacy,kernel_radius=a.kernel_radius,guide_blend=a.guide_blend,
        live_parent=a.live_parent)


if __name__=="__main__":
    main()
