"""Exact fixed-cell coordinate embedding via counterexample-guided SAT.

Choose distinct Boolean-affine features for the five free cell positions;
the mandatory output feature is fixed. Technology coefficients are NEVER
solver variables. Every SAT proposal is evaluated on ALL good rows;only
then can integer-safe substitution create a globally nonnegative partial
native cell. UNSAT scope is the fixed template/anchor/dictionary only.
"""
from pathlib import Path
from itertools import combinations
import argparse,hashlib,json,sys,time
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT)not in sys.path:sys.path.insert(0,str(ROOT))
from scripts.polish_streaming_fixed_leaf import atomic_json,features
from scripts.search_retained_geometry_height import timed_solve
from scripts.audit_retained_geometry_height import replay_proof
from scripts.search_projected_native_relation_cells import dump_cnf
from compiler.integer_safe_boolean_cells import extend_on_affine_forms,verify_integer_safe_substitution
from scripts.proof_streaming import export_solver_proof


def merge_care_rows(previous,proposed,row_count,maximum_rows):
    previous=list(dict.fromkeys(previous or []));proposed=list(dict.fromkeys(proposed))
    if(any(type(i)is not int or not 0<=i<row_count for i in[*previous,*proposed])or len(previous)>maximum_rows):
        raise ValueError('saved care constraints must fit and cannot be truncated')
    result=previous.copy()
    for row in proposed:
        if row not in result and len(result)<maximum_rows:result.append(row)
    return result


def solve(G,anchor,q,slot,output,*,seconds=60,initial=None,maximum_rows=256,resume_rows=None,metadata=None):
    from pysat.card import CardEnc,EncType
    from pysat.formula import CNF
    from pysat.solvers import Solver
    started=time.monotonic();deadline=started+seconds;G=np.asarray(G,dtype=np.int64);count=G.shape[1]
    if(len(G)>4096 or count>1024 or count<6 or np.any((G!=0)&(G!=1))or q[-1]<1
            or q[slot]+q[-1]!=0):raise ValueError('bounded anchored nonnegative cell required')
    cube=features(np.arange(64,dtype=np.uint64),6)[1].astype(np.int64);Ecell=cube@np.asarray(q,dtype=np.int64)
    if np.min(Ecell)<0:raise ValueError('primitive cell must be globally Boolean nonnegative')
    positions=[i for i in range(6)if i!=slot];domain=[i for i in range(count)if i!=anchor];cnf=CNF();next_variable=0;selector={}
    for position in positions:
        selector[position]={}
        for feature in domain:next_variable+=1;selector[position][feature]=next_variable
    cnf.nv=next_variable
    for position in positions:
        cardinality=CardEnc.equals(list(selector[position].values()),bound=1,top_id=cnf.nv,encoding=EncType.seqcounter);cnf.extend(cardinality.clauses)
    for feature in domain:
        for i,j in combinations(positions,2):cnf.append([-selector[i][feature],-selector[j][feature]])
    result=dict(status='fixed_cell_embedding_SAT_unresolved_NOT_infeasibility',template_coefficients=list(map(int,q)),anchor_slot=slot,
                mandatory_feature=anchor,feature_count=count,good_rows=len(G),distinct_features_required=True,
                enforced_care_rows=[],iterations=[],fixed_template_and_dictionary_only=True,resumed_care_rows=len(resume_rows or []))
    if metadata:result.update(metadata)
    active=set()
    def add_row(row,solver):
        if row in active:return
        active.add(row);clauses=[];bits=[]
        for position in positions:
            cnf.nv+=1;bit=cnf.nv;bits.append(bit)
            for feature,choice in selector[position].items():clauses.append([-choice,bit if G[row,feature]else-bit])
        for word in range(32):
            full=int(G[row,anchor])<<slot
            for i,position in enumerate(positions):full|=(word>>i&1)<<position
            if Ecell[full]>0:clauses.append([-bits[i]if word>>i&1 else bits[i]for i in range(5)])
        cnf.extend(clauses);solver.append_formula(clauses);result['enforced_care_rows'].append(row)
    def save():result.update(seconds=time.monotonic()-started,CNF_variables=cnf.nv,CNF_clauses=len(cnf.clauses));atomic_json(output,result)
    with Solver(name='g4',bootstrap_with=cnf.clauses,with_proof=True)as solver:
        if initial:
            solver.set_phases(literals=[selector[position][initial[position]]for position in positions])
            words=G[:,initial]@np.asarray([1<<i for i in range(6)],dtype=np.int64);energy=Ecell[words]
            initial_rows=list(map(int,np.argsort(-energy)[:16]))
        else:initial_rows=list(range(min(8,len(G))))
        for row in merge_care_rows(resume_rows,initial_rows,len(G),maximum_rows):add_row(row,solver)
        save()
        for iteration in range(1000):
            remaining=deadline-time.monotonic()
            if remaining<.05:break
            state=timed_solve(solver,min(2,remaining));step=dict(iteration=iteration,status='UNKNOWN_NOT_infeasible');result['iterations'].append(step)
            if state is False:
                result['status']='fixed_cell_UNSAT_observed_REQUIRES_proof_export_and_RUP';step['status']='UNSAT_observed_NOT_yet_verified';save()
                path=output.with_suffix('.cnf');digest=dump_cnf(cnf,path);proof=output.with_suffix('.drup')
                exported=export_solver_proof(solver,proof,terminal_empty=True)
                result.update(CNF_sha256=digest,proof_sha256=exported['sha256'],proof_export=exported);save();break
            if state is None:save();continue
            model={abs(v):v>0 for v in solver.get_model()};selected=[None]*6;selected[slot]=anchor
            for position in positions:
                choices=[feature for feature,literal in selector[position].items()if model.get(literal,False)]
                if len(choices)!=1:raise ValueError('SAT embedding violates one-hot feature choice')
                selected[position]=choices[0]
            if len(set(selected))!=6:raise ValueError('SAT embedding violates distinct-coordinate condition')
            words=G[:,selected]@np.asarray([1<<i for i in range(6)],dtype=np.int64);energy=Ecell[words];violations=np.flatnonzero(energy>0)
            if any(energy[row]for row in active):raise ValueError('SAT proposal violates an already enforced good row')
            step.update(status='SAT_exact_candidate',selected_features=selected,violating_good_rows=len(violations),aggregate_good_energy=int(energy.sum()))
            if not len(violations):result.update(status='exact_fixed_cell_embedding_HIT_REQUIRES_native_compile',selected_features=selected);save();break
            remaining_rows=maximum_rows-len(active)
            if remaining_rows<=0:save();break
            for row in violations[np.argsort(-energy[violations])[:min(16,remaining_rows)]]:add_row(int(row),solver)
            save()
        if result['status']=='fixed_cell_embedding_SAT_unresolved_NOT_infeasibility':
            # Preserve the complete semantic CNF and an explicitly UNVERIFIED
            # prefix of learned RUP lines for a future proof-checked resume.
            # No such line is trusted or imported by this implementation.
            result['CNF_sha256']=dump_cnf(cnf,output.with_suffix('.cnf'))
            path=output.with_suffix('.lemmas.drup');exported=export_solver_proof(solver,path,maximum_lines=100000,maximum_bytes=64<<20)
            result.update(unverified_learned_RUP_sha256=exported['sha256'],unverified_learned_RUP_lines=exported['lines'],unverified_learned_RUP_export=exported,
                          unverified_learned_lines_NOT_imported_or_used_as_a_certificate=True)
    if result['status']=='fixed_cell_UNSAT_observed_REQUIRES_proof_export_and_RUP':
        # The search solver is now released. Replay one proof line at a
        # time,without another full-file list/string allocation.
        with output.with_suffix('.drup').open('r')as lines:checked=replay_proof(cnf.clauses,lines,cnf.nv)
        result.update(status='fixed_cell_distinct_feature_embedding_UNSAT_RUP_verified',RUP=checked)
    save();return result


def run(moments,checkpoint,output,seconds=60,orbits=None,orbit_index=None,resume=None,maximum_rows=256):
    before=json.loads(moments.read_text());source=json.loads(checkpoint.read_text())
    if output.exists()or before['source_checkpoint_sha256']!=hashlib.sha256(checkpoint.read_bytes()).hexdigest():raise ValueError('fresh source-bound embedding required')
    n=source['core_variables'];native=((np.asarray(source['complete_good_zero_words'],dtype=np.uint64)[:,None]>>np.arange(n,dtype=np.uint64))&1).astype(np.int64)
    wrong=native.copy();wrong[:,-1]^=1;D=np.column_stack([np.ones(len(native),dtype=np.int64),native]);W=np.column_stack([np.ones(len(wrong),dtype=np.int64),wrong])
    F=np.asarray(before['feature_forms'],dtype=np.int64);polarity=np.asarray(before['feature_polarities'],dtype=np.int64);G=(D@F.T)^polarity
    q=tuple(before['best']['template']['coefficients']);slot=before['best']['template']['anchor_slot'];anchor=before['mandatory_feature'];initial=before['best']['selected_features']
    if orbits is not None:
        catalog=json.loads(orbits.read_text())
        if type(orbit_index)is not int or not 0<=orbit_index<len(catalog['entries']):raise ValueError('valid anchored orbit index required')
        entry=catalog['entries'][orbit_index];q=tuple(entry['coefficients']);slot=entry['anchor_slot']
        initial=[anchor,*[i for i in initial if i!=anchor]]
    if np.any(((W@F.T)[before['target_row']]^polarity)!=0):raise ValueError('target pattern is not the normalized all-zero cell word')
    previous=None
    if resume:
        previous=json.loads(resume.read_text())
        if(previous['source_checkpoint_sha256']!=hashlib.sha256(checkpoint.read_bytes()).hexdigest()
                or previous['moment_report_sha256']!=hashlib.sha256(moments.read_bytes()).hexdigest()
                or previous['template_coefficients']!=list(q)or previous['anchor_slot']!=slot or previous['mandatory_feature']!=anchor
                or previous['status']!='fixed_cell_embedding_SAT_unresolved_NOT_infeasibility'):
            raise ValueError('resume must be the same genuinely unresolved fixed-cell problem')
        proposals=[v for v in previous['iterations']if v.get('selected_features')]
        if proposals:initial=min(proposals,key=lambda v:v['aggregate_good_energy'])['selected_features']
    bound=dict(format='cryptoqubo.counterexample-guided-fixed-technology-cell-embedding.v1',source_checkpoint_sha256=hashlib.sha256(checkpoint.read_bytes()).hexdigest(),
               moment_report_sha256=hashlib.sha256(moments.read_bytes()).hexdigest(),public_modular_catalog_mutated=False,uniform_linear_compiler_proved=False)
    if orbits is not None:bound.update(orbit_catalog_sha256=hashlib.sha256(orbits.read_bytes()).hexdigest(),orbit_index=orbit_index)
    if resume:bound['resumed_from_sha256']=hashlib.sha256(resume.read_bytes()).hexdigest()
    result=solve(G,anchor,q,slot,output,seconds=seconds,initial=initial,maximum_rows=maximum_rows,
                 resume_rows=previous['enforced_care_rows']if previous else None,metadata=bound)
    result.update(format='cryptoqubo.counterexample-guided-fixed-technology-cell-embedding.v1',source_checkpoint_sha256=hashlib.sha256(checkpoint.read_bytes()).hexdigest(),
                  moment_report_sha256=hashlib.sha256(moments.read_bytes()).hexdigest(),public_modular_catalog_mutated=False,uniform_linear_compiler_proved=False)
    if orbits is not None:result.update(orbit_catalog_sha256=hashlib.sha256(orbits.read_bytes()).hexdigest(),orbit_index=orbit_index)
    if resume:
        if not set(previous['enforced_care_rows']).issubset(result['enforced_care_rows']):raise ValueError('a previous semantic counterexample was lost')
        result['resumed_from_sha256']=hashlib.sha256(resume.read_bytes()).hexdigest()
    if result.get('selected_features'):
        actual=[]
        for i in result['selected_features']:
            c,*row=map(int,F[i]);actual.append((1-c,tuple(-v for v in row))if polarity[i]else(c,tuple(row)))
        compiled,weights=extend_on_affine_forms(q,actual);audit=verify_integer_safe_substitution(q,actual,compiled,weights)
        Z=features(np.asarray(source['complete_good_zero_words'],dtype=np.uint64),n)[1].astype(np.int64)
        E=Z@np.asarray(compiled,dtype=np.int64)
        wrong_words=np.asarray(source['complete_conditional_wrong_words'],dtype=np.uint64);bad=features(wrong_words,n)[1].astype(np.int64)@np.asarray(compiled,dtype=np.int64)
        if np.any(E)or np.any(bad<0)or bad[before['target_row']]<1:raise ValueError('native fixed-cell composition lost complete good graph or target positivity')
        result.update(status='globally_nonnegative_fixed_nonroot_cell_HIT_NOT_full_leaf',native_coefficients=list(compiled),domain_weights=list(weights),
                      scalar_identity_audit=audit,native_maxQ=max(map(abs,compiled)),covered_wrong_rows=list(map(int,np.flatnonzero(bad))),new_physical_variables=0)
    atomic_json(output,result);print(result['status'],'care rows',len(result['enforced_care_rows']),'queries',len(result['iterations']),'maxQ',result.get('native_maxQ'),flush=True)


def control(technology,output):
    from scripts.match_nonroot_relation_moments import complement
    data=json.loads(technology.read_text());q=tuple(next(e['coefficients']for e in data['entries']if e['family']==6));cube=features(np.arange(64,dtype=np.uint64),6)[1].astype(np.int64)
    old=cube@np.asarray(q,dtype=np.int64);q=complement(q,int(np.flatnonzero(old>0)[0]));E=cube@np.asarray(q,dtype=np.int64)
    G=features(np.flatnonzero(E==0).astype(np.uint64),6)[0].astype(np.int64);slot=next(i for i in range(6)if q[i]+q[-1]==0)
    positive=solve(G,slot,q,slot,output.with_suffix('.positive.json'),seconds=8,initial=list(range(6)))
    base=np.asarray([[w>>i&1 for i in range(3)]for w in(0,3,5,6)],dtype=np.int64);bad=np.asarray([0,0,1],dtype=np.int64)
    G=np.column_stack([base,1-base]);target=np.r_[bad,1-bad];G^=target
    negative=solve(G,2,q,slot,output.with_suffix('.negative.json'),seconds=8)
    if not positive.get('selected_features')or negative['status']!='fixed_cell_distinct_feature_embedding_UNSAT_RUP_verified':raise ValueError('fixed-cell SAT positive/negative controls failed')
    atomic_json(output,dict(status='fixed_cell_embedding_positive_and_exact_UNSAT_controls_passed',positive=positive['status'],negative=negative['status']))


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--moments',type=Path);p.add_argument('--checkpoint',type=Path);p.add_argument('--output',type=Path,required=True)
    p.add_argument('--seconds',type=float,default=60);p.add_argument('--technology',type=Path,default=Path('compiler/data/six_coordinate_relation_cells.json'));p.add_argument('--control',action='store_true')
    p.add_argument('--orbits',type=Path);p.add_argument('--orbit-index',type=int);p.add_argument('--resume',type=Path);p.add_argument('--maximum-rows',type=int,default=256);a=p.parse_args()
    if a.control:control(a.technology,a.output)
    elif a.moments and a.checkpoint:run(a.moments,a.checkpoint,a.output,a.seconds,a.orbits,a.orbit_index,a.resume,a.maximum_rows)
    else:p.error('moment source and checkpoint or controls required')
