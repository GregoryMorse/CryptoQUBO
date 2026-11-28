"""Replay all-phase history strip theory and its complete exported CNF."""
from pathlib import Path
import argparse,hashlib,json,sys,time
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT)not in sys.path:sys.path.insert(0,str(ROOT))
from scripts.search_all_phase_history_retirement import prepare_case,dependency_cut,strip_to_cut,export_CNF
from scripts.search_native_xor_radical_master import NativeParityMaster
from scripts.search_retained_geometry_height import add_height_cut,timed_solve
from scripts.weighted_interval_cnf import WeightedCNF
from scripts.audit_joint_retained_problems import source_case,audit
from scripts.audit_retained_geometry_height import replay_proof
from scripts.polish_streaming_fixed_leaf import atomic_json


def run(base,source,parent,report,output):
    started=time.monotonic();saved=json.loads(report.read_text());model=None
    if(saved['source_problem_sha256']!=hashlib.sha256(source.read_bytes()).hexdigest()
            or saved['parent_sha256']!=hashlib.sha256(parent.read_bytes()).hexdigest()):raise ValueError('history sources changed')
    if not saved['source_metadata']['control']:model=audit(source,source_case(base))
    case=prepare_case(source,parent,saved['parent_axis'],saved['removed_teacher_indices']);R=case['R'];P=case['P'];u=case['u'];H=case['H']
    if(R.shape[1]!=saved['count_columns']or P.shape[1]!=saved['phase_columns']or not saved['no_constant_phase_anchor']):raise ValueError('history model dimension or phase scope changed')
    cuts=[];seen=set()
    class Recorder:
        def __init__(self):self.xors=[]
        def add_clause(self,c):pass
        def add_xor_clause(self,v,rhs):self.xors.append((v,rhs))
    recorder=Recorder();phases=NativeParityMaster(recorder,P.shape[1]);labels=[]
    for row,target in zip(P,H):
        v=phases.parity(sum(int(x)<<j for j,x in enumerate(row)));labels.append(-v if target else v)
    arithmetic=WeightedCNF(phases.top,maximum_variables=250000)
    if saved['fixed_control']:
        if not case['metadata']['control']:raise ValueError('real search cannot fix the phase')
        for j in range(P.shape[1]):arithmetic.clauses.append([-(j+1)])
    if saved['provisional_phase_blocks']:raise ValueError('provisional history needs chronological replay before any exact closure')
    for record in saved['cuts']:
        cut=record['dependency'];verified=dependency_cut(R,u,cut['rows'],cut['weights'])
        if verified!=cut:raise ValueError('history theory bound is not the exact parent-offset null bound')
        key=tuple(zip(cut['rows'],cut['weights']))
        if key in seen:raise ValueError('duplicate theory cut');
        seen.add(key);cuts.append(cut)
        add_height_cut(arithmetic,[labels[i]for i in cut['rows']],dict(weights=cut['weights'],bound=cut['upper_bound']))
    witnesses=0;points=0
    for q in saved['queries']:
        if q['SAT_status']!='SAT':continue
        phi=np.asarray(q['phase'],dtype=np.int64)
        if len(phi)!=P.shape[1]or np.any((phi!=0)&(phi!=1)):raise ValueError('phase point malformed')
        truth=H^(P@phi%2);points+=1
        if q.get('strip_certificate'):
            cut=strip_to_cut(R,u,truth,q['strip_certificate'])
            if tuple(zip(cut['rows'],cut['weights']))not in seen:raise ValueError('exact LP rejection was not learned')
            witnesses+=1
    if saved['status']=='exact_all_phase_history_counter_REQUIRES_native_compilation':
        S=R@np.asarray(saved['count_form'],dtype=np.int64);phi=np.asarray(saved['high_phase'],dtype=np.int64);truth=H^(P@phi%2)
        if np.any((S<2*u+4*truth)|(S>2*u+4*truth+1)):raise ValueError('positive integer counter differs from exact selected outputs')
    target=output.with_suffix('.rebuild.json');digest,variables,clauses=export_CNF(target,phases.truth,recorder.xors,arithmetic)
    if(digest!=saved['CNF_sha256']or hashlib.sha256(report.with_suffix('.cnf').read_bytes()).hexdigest()!=digest
            or variables!=saved['proof_CNF_variables']or clauses!=saved['proof_CNF_clauses']):raise ValueError('all-phase proof premise CNF changed')
    proof=None
    if saved['status']=='solver_reported_all_phase_history_UNSAT_NOT_independent_proof':
        from pysat.solvers import Solver
        from pysat.formula import CNF
        premise=CNF(from_file=str(target.with_suffix('.cnf')))
        with Solver(name='g4',bootstrap_with=premise.clauses,with_proof=True)as solver:
            state=timed_solve(solver,5)
            if state is True:raise ValueError('native solver claimed UNSAT but independent backend finds a point')
            if state is False:
                lines=solver.get_proof();output.with_suffix('.drup').write_text('\n'.join(lines)+'\n')
                proof=replay_proof(premise.clauses,lines,variables)
    result=dict(format='cryptoqubo.independent-all-phase-history-audit.v1',
        status='all_history_null_bounds_and_full_phase_CNF_replayed'if proof is None else'exact_UNSAT_specific_all_phase_history_count_family',
        model=model,constant_phase_NOT_anchored=not saved['fixed_control'],exact_theory_cuts=len(cuts),
        exact_LP_rejection_witnesses=witnesses,SAT_phase_points=points,complete_equivalent_CNF_reconstructed=True,RUP=proof,
        parent_output_reuse_NOT_automatically_physical_parent_state_retirement=True,
        full_native_COPY_decoder_and_unitcoverage_still_required=True,
        report_sha256=hashlib.sha256(report.read_bytes()).hexdigest(),public_modular_catalog_mutated=False,
        uniform_linear_compiler_proved=False,seconds=time.monotonic()-started)
    atomic_json(output,result);print({k:result[k]for k in('status','exact_theory_cuts','exact_LP_rejection_witnesses','seconds')},flush=True);return result


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for name in('base','source','parent','report','output'):p.add_argument('--'+name,type=Path,required=True)
    a=p.parse_args();run(a.base,a.source,a.parent,a.report,a.output)
