"""Small-gadget circuit rewrites,not free polynomial-coefficient synthesis.

Qnew=Qold+Gnew-sum(selected old nonnegative facet cells). Search only which
old cells to remove. Every counterexample gives an exact linear constraint
on those removals. Missing-fiber cuts use nonnegativity of the cell alphabet.
Accept only complete integer cube+all-unit coverage;no automatic publication.
"""
from itertools import combinations
from pathlib import Path
import argparse
import hashlib
import json
import sys
import time
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:sys.path.insert(0,str(ROOT))
from sat_qubo.shared_inverse_leaf import restrict_coefficients
from scripts.polish_streaming_fixed_leaf import features,atomic_json
from scripts.probe_promoted_orbit_parent_band import audited_active_core
from scripts.probe_positive_zero_face_pivot import fiber_aliases
from scripts.probe_collective_alias_chart import check_prefix_chart
from scripts.polish_promoted_carry_core import copy_objective_shift,assembled_score
from scripts.search_routed_copy_inverse_leaf import HalfCubeOracle,rows
from scripts.polish_projected_six_star_core import export_audited_core


def materialize_cell(cell,width):
    if 'coefficients' in cell:return tuple(cell['coefficients'])
    weights=cell['weights'];total=sum(weights)
    if weights!=[2,1,1,1,1,1] or total!=7:raise ValueError('known weighted-six primitive required')
    local=tuple((b*b-total*b)//2 for b in weights)+tuple(weights[i]*weights[j] for i,j in combinations(range(6),2))+(6,)
    aliases=tuple((i,int(flip),-1 if flip else 1) for i,flip in zip(cell['axes'],cell['flips']))
    return restrict_coefficients(local,aliases,width)


def has_zero_field(q,width):
    residual=[2*int(v) for v in q[:width]]
    for (i,j),v in zip(combinations(range(width),2),q[width:-1]):residual[i]+=int(v);residual[j]+=int(v)
    return not any(residual)


def candidate_witness_rows(energy,base,maximum_removed,maximum_multiplicity=1):
    E=np.asarray(energy,dtype=np.int64);b=np.asarray(base,dtype=np.int64)
    needed=min(E.shape[1],(maximum_removed+maximum_multiplicity-1)//maximum_multiplicity)
    highest=np.sort(np.partition(E,-needed,axis=1)[:,-needed:],axis=1)[:,::-1]
    capacity=sum(min(maximum_multiplicity,max(0,maximum_removed-i*maximum_multiplicity))*highest[:,i] for i in range(needed))
    answer=[];seen=set()
    for i in np.flatnonzero(capacity>=b):
        key=(int(b[i]),E[i].tobytes())
        if key not in seen:answer.append(int(i));seen.add(key)
    return answer


def run(source,face_proof,direction,cells,weighted_directory,output,*,new_cell=0,maximum_removed=4,target_maxQ=15,seconds=90,explicit_witnesses=False,maximum_multiplicity=1):
    import gurobipy as gp
    if (not 1<=maximum_removed<=32 or not 1<=maximum_multiplicity<=16 or not 2<=target_maxQ<=16
            or not 20<=seconds<=150 or maximum_multiplicity>1 and not explicit_witnesses):raise ValueError('finite small-cell rewrite budget required')
    started=time.monotonic();deadline=started+seconds;frozen=json.loads(source.read_text());face=json.loads(face_proof.read_text())
    d=json.loads(direction.read_text());library=json.loads(cells.read_text());face_hash=hashlib.sha256(face_proof.read_bytes()).hexdigest()
    if library['source_face_sha256']!=face_hash or face['source_sha256']!=hashlib.sha256(source.read_bytes()).hexdigest():raise ValueError('different frozen source')
    base=audited_active_core(frozen['shared_leaf'],deadline=deadline);n=base['width'];mask=(1<<n)-1;shift=copy_objective_shift(base)
    old_cells=[c for c in library['old_chart_zero_cells'] if c['kind']!='signed_MAJ3_output']
    for i in range(n):
        record=json.loads((weighted_directory/f'anchor{i}.json').read_text())
        if record['status']!='complete_anchor' or record['source_face_sha256']!=face_hash:raise ValueError('incomplete weighted-cell source')
        old_cells.extend(record['old_chart_zero_cells'])
    C=np.asarray([materialize_cell(c,n) for c in old_cells],dtype=np.int64)
    if len(C)>1024 or any(not has_zero_field(q,n) for q in C):raise ValueError('bounded complement-invariant cell alphabet required')
    G=np.asarray(materialize_cell(library['matching_release_cells'][new_cell],n),dtype=np.int64)
    qbase=np.asarray(base['seed'],dtype=np.int64)+G
    positive=sorted({w for a in d['released_antipodal_pair_words'] for w in (a,mask^a)});fixed=set(base['selected'])-set(positive)
    _,oldF=features(base['selected'],n)
    if np.any(oldF.astype(np.int64)@C.T):raise ValueError('an old cell is not zero on the old chart')
    domains=[];cell_energies=[];base_energies=[]
    for a in d['released_antipodal_pair_words']:
        aliases,_y=fiber_aliases(base,a);domain=tuple(int(w) for w in aliases if int(w)!=a)
        _,F=features(domain,n);F=F.astype(np.int64);E=F@C.T
        if np.any(E<0):raise ValueError('primitive cell is not nonnegative on a valid alias')
        domains.append(domain);cell_energies.append(E);base_energies.append(F@qbase)
    events=[];report=dict(format='cryptoqubo.collective-small-cell-rewrite.v1',status='searching',
        source_face_sha256=face_hash,new_cell=new_cell,new_cell_definition=library['matching_release_cells'][new_cell],
        old_cells=old_cells,old_cell_count=len(C),maximum_removed=maximum_removed,target_maxQ=target_maxQ,
        maximum_multiplicity=maximum_multiplicity,
        domain_sizes=list(map(len,domains)),events=events,public_catalog_mutated=False,
        explicit_witness_search_selectors=bool(explicit_witnesses),
        no_general_QUBO_infeasibility_or_uniform_compiler_claim=True)
    def save():report.update(seconds=time.monotonic()-started);atomic_json(output,report)
    save();checker=HalfCubeOracle(base);verified={};callback_error=[]
    with gp.Env(empty=True) as env:
        env.setParam('OutputFlag',0);env.setParam('ThreadLimit',1);env.start()
        with gp.Model('facet_cell_removal_rewrite',env=env) as model:
            model.Params.OutputFlag=0;model.Params.Threads=1;model.Params.SoftMemLimit=1.;model.Params.LazyConstraints=1
            model.Params.FeasibilityTol=1e-9;model.Params.IntFeasTol=1e-9;model.Params.SolutionLimit=1;model.Params.MIPFocus=1
            x=model.addMVar(len(C),lb=0,ub=maximum_multiplicity,vtype=gp.GRB.BINARY if maximum_multiplicity==1 else gp.GRB.INTEGER)
            flat=x.tolist();q=qbase.astype(float)-C.T.astype(float)@x
            model.addConstr(x.sum()<=maximum_removed);model.addConstr(q+shift<=target_maxQ);model.addConstr(q+shift>=-target_maxQ)
            for E,b in zip(cell_energies,base_energies):model.addConstr(E.astype(float)@x<=b.astype(float))
            if explicit_witnesses:
                witness_sizes=[]
                for E,b in zip(cell_energies,base_energies):
                    options=candidate_witness_rows(E,b,maximum_removed,maximum_multiplicity);witness_sizes.append(len(options))
                    if not options:
                        report.update(status='no_capacity_possible_witness_ONLY_this_removal_budget',explicit_witness_sizes=witness_sizes);save();return report
                    witnesses=model.addMVar(len(options),vtype=gp.GRB.BINARY)
                    model.addConstr(witnesses.sum()>=1)
                    for j,i in enumerate(options):model.addConstr(E[i].astype(float)@x>=int(b[i])*witnesses[j])
                report['explicit_witness_sizes']=witness_sizes;save()
            model.setObjective(x.sum())
            def callback(active,where):
                if where!=gp.GRB.Callback.MIPSOL:return
                try:
                    removed=np.rint(active.cbGetSolution(flat)).astype(np.int64);indices=np.flatnonzero(removed);candidate=tuple(map(int,qbase-removed@C))
                    event=dict(removed=list(map(int,indices)),removed_multiplicities=[(int(i),int(removed[i])) for i in indices],
                        status='checking_valid_fibers');events.append(event);save()
                    chosen=[]
                    for group,(domain,E,b) in enumerate(zip(domains,cell_energies,base_energies)):
                        energies=b-E@removed
                        if np.any(energies<0):
                            i=int(np.argmin(energies));coeff=E[i];active.cbLazy(gp.LinExpr(coeff.astype(float).tolist(),flat)<=int(b[i]))
                            event.update(status='exact_valid_word_nonnegativity_cut',group=group,word=domain[i]);save();return
                        zero=np.flatnonzero(energies==0)
                        if not len(zero):
                            if maximum_multiplicity>1:
                                event['status']='explicit_integer_witness_numeric_inconsistency';active.terminate();save();return
                            outside=np.flatnonzero(1-removed)
                            active.cbLazy(gp.quicksum(flat[int(i)] for i in outside)>=1)
                            event.update(status='exact_monotone_missing_fiber_cut',group=group);save();return
                        chosen.append(domain[int(zero[0])])
                    chart=tuple(sorted(fixed|{w for a in chosen for w in (a,mask^a)}));check_prefix_chart(base,chart)
                    _,Z=features(chart,n)
                    if np.any(Z.astype(np.int64)@np.asarray(candidate,dtype=np.int64)):raise ValueError('cell rewrite lost a semantic witness')
                    bad,audit=checker.scan(candidate,exact=True,deadline=min(deadline-2,time.monotonic()+8),diverse_prefixes=True)
                    event.update(cube_audit=audit)
                    if bad is None:event['status']='audit_deadline';active.terminate();save();return
                    if bad:
                        _,F,h=rows(base,bad);energies=F.astype(np.int64)@C.T;rhs=F.astype(np.int64)@qbase-h
                        for row,bound in zip(energies,rhs):
                            if np.any(row<0):raise ValueError('a nonnegative primitive cell evaluated negatively')
                            active.cbLazy(gp.LinExpr(row.astype(float).tolist(),flat)<=int(bound))
                        event.update(status='exact_global_semantic_cell_cuts',bad_words=bad);save();return
                    event['status']='verified_complete_integer_rewrite';verified.update(coefficients=candidate,chart=chart,audit=audit,
                        removed=list(map(int,indices)),removed_multiplicities=[(int(i),int(removed[i])) for i in indices])
                    save()
                except Exception as exc:callback_error.append(repr(exc));active.terminate();save()
            model.Params.TimeLimit=max(.1,deadline-time.monotonic()-1);model.optimize(callback)
            report.update(numeric_status=int(model.Status),solutions=int(model.SolCount),nodes=float(model.NodeCount),callback_error=callback_error)
    if verified:
        candidate=verified['coefficients'];leaf,physical=export_audited_core(dict(base,selected=verified['chart']),candidate,verified['audit'])
        report.update(status='verified_finite_cell_rewrite_QUBO',best_core_coefficients=candidate,shared_leaf=leaf,disjoint_leaf=physical,
            removed_cells=verified['removed'],selected_zero_words=verified['chart'],assembled_score=assembled_score(candidate,shift),
            removed_cell_multiplicities=verified['removed_multiplicities'],
            publication_independent_replay_STILL_REQUIRED=True)
    else:report['status']='bounded_cell_rewrite_search_unresolved_or_no_candidate'
    save();print(dict(status=report['status'],new_cell=new_cell,events=len(events),seconds=report['seconds']),flush=True);return report


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for name in ('source','face-proof','direction','cells','weighted-directory','output'):p.add_argument('--'+name,type=Path,required=True)
    p.add_argument('--new-cell',type=int,default=0);p.add_argument('--maximum-removed',type=int,default=4)
    p.add_argument('--target-maxQ',type=int,default=15);p.add_argument('--seconds',type=float,default=90)
    p.add_argument('--explicit-witnesses',action='store_true');p.add_argument('--maximum-multiplicity',type=int,default=1);a=p.parse_args()
    run(a.source,a.face_proof,a.direction,a.cells,a.weighted_directory,a.output,new_cell=a.new_cell,
        maximum_removed=a.maximum_removed,target_maxQ=a.target_maxQ,seconds=a.seconds,explicit_witnesses=a.explicit_witnesses,
        maximum_multiplicity=a.maximum_multiplicity)
