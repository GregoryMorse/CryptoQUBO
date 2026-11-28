"""Select informative coordinates by SAT,then synthesize a nonnegative cell.

Projection feasibility is only a necessary test. The second stage requires
a quadratic nonnegative on the ENTIRE projected Boolean cube. Integer-safe
affine substitution certifies the resulting native partial cell globally.
No inference of a full modular leaf or a uniform compiler is made.
"""
from pathlib import Path
from itertools import combinations
import argparse,hashlib,json,sys,time
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT)not in sys.path:sys.path.insert(0,str(ROOT))
from scripts.polish_streaming_fixed_leaf import atomic_json,features
from scripts.probe_partial_relation_windows import solve_primitive
from scripts.search_retained_geometry_height import timed_solve
from scripts.audit_retained_geometry_height import replay_proof
from compiler.integer_safe_boolean_cells import extend_on_affine_forms,verify_integer_safe_substitution
from compiler.finite_relation_cells import FiniteRelationCellCatalog
from scripts.proof_streaming import file_sha256


def distinguishing_clauses(good,target):
    good=np.asarray(good,dtype=np.int64);target=np.asarray(target,dtype=np.int64)
    if good.ndim!=2 or target.shape!=(good.shape[1],)or np.any((good!=0)&(good!=1))or np.any((target!=0)&(target!=1)):
        raise ValueError('complete Boolean good patterns and one target required')
    raw={tuple(map(int,np.flatnonzero(row!=target)+1))for row in good}
    if()in raw:return [[]]
    # Positive hitting clauses permit exact subsumption without searching.
    kept=[];sets=[]
    for row in sorted(raw,key=lambda v:(len(v),v)):
        here=set(row)
        if any(old<=here for old in sets):continue
        kept.append(list(row));sets.append(here)
    return kept


def dump_cnf(cnf,path):
    # PySAT CardEnc exposes nv,whereas WeightedCNF exposes top.
    with path.open('w')as stream:
        stream.write(f'p cnf {cnf.nv} {len(cnf.clauses)}\n')
        for clause in cnf.clauses:stream.write(' '.join(map(str,clause))+' 0\n')
    return file_sha256(path)


def support_lower_bound(clauses,count,maximum,output,deadline):
    from pysat.card import CardEnc,EncType
    from pysat.solvers import Solver
    queries=[];upper=None
    for bound in range(1,maximum+1):
        remaining=deadline-time.monotonic()
        if remaining<.05:break
        cnf=CardEnc.atmost(lits=list(range(1,count+1)),bound=bound,top_id=count,encoding=EncType.seqcounter)
        cnf.extend(clauses)
        with Solver(name='g4',bootstrap_with=cnf.clauses,with_proof=True)as solver:
            state=timed_solve(solver,min(1,remaining));query=dict(bound=bound,status='UNKNOWN_NOT_infeasible')
            if state is True:
                model={abs(v):v>0 for v in solver.get_model()};selected=[i for i in range(count)if model.get(i+1,False)]
                if len(selected)>bound or any(not any(i-1 in selected for i in row)for row in clauses):raise ValueError('SAT projection support fails exact clauses')
                query.update(status='SAT_exact_support',selected=selected);upper=selected
            elif state is False:
                path=output.with_name(output.stem+f'.support{bound}.cnf');digest=dump_cnf(cnf,path)
                lines=list(solver.get_proof())
                # Some backends emit no terminal line for a conflict found
                # during initial unit propagation. Explicitly propose it;
                # the INDEPENDENT RUP checker must still prove the conflict.
                if not any(line.strip()=='0'for line in lines):lines.append('0')
                proof=path.with_suffix('.drup');proof.write_text('\n'.join(lines)+'\n')
                query.update(status='UNSAT_RUP_verified',CNF_file=path.name,CNF_sha256=digest,
                             proof_file=proof.name,proof_sha256=hashlib.sha256(proof.read_bytes()).hexdigest(),
                             RUP=replay_proof(cnf.clauses,lines,cnf.nv))
            queries.append(query)
            if upper is not None:break
    return queries,upper


def select_and_synthesize(forms,native,wrong,target_row,output,*,seconds=60,maximum_support=8,maximum_windows=64,start_support=5):
    import gurobipy as gp
    from pysat.card import CardEnc,EncType
    from pysat.solvers import Solver
    started=time.monotonic();deadline=started+seconds;n=native.shape[1]
    design=np.column_stack([np.ones(len(native),dtype=np.int64),native]);bad_design=np.column_stack([np.ones(len(wrong),dtype=np.int64),wrong])
    F=np.asarray(forms,dtype=np.int64);good=design@F.T;bad=bad_design@F.T
    if np.any((good!=0)&(good!=1))or np.any((bad[target_row]!=0)&(bad[target_row]!=1)):raise ValueError('chosen coordinate is not Boolean on care/target')
    clauses=distinguishing_clauses(good,bad[target_row]);count=len(F)
    result=dict(format='cryptoqubo.SAT-projected-native-partial-cell.v1',status='projection_search_unfinished_NOT_infeasibility',
                native_variables=n,feature_forms=F.tolist(),target_row=target_row,feature_count=count,distinguishing_clauses=clauses,
                support_queries=[],window_queries=[],maximum_support=maximum_support,maximum_windows_per_arity=maximum_windows,
                density_pruned=0,public_modular_catalog_mutated=False,uniform_linear_compiler_proved=False)
    lower,upper=support_lower_bound(clauses,count,maximum_support,output,deadline);result['support_queries']=lower
    verified_lower=max([q['bound']for q in lower if q['status']=='UNSAT_RUP_verified'],default=0)+1
    result['support_arity_lower_bound']=verified_lower
    if upper is None:
        result.update(status='projection_no_support_within_exact_bound'if verified_lower>maximum_support else result['status'],seconds=time.monotonic()-started)
        atomic_json(output,result);return result
    result['known_informative_support']=upper;cache={};exhausted=[];catalog=FiniteRelationCellCatalog()
    with gp.Env(empty=True)as env:
        env.setParam('OutputFlag',0);env.setParam('ThreadLimit',1);env.start()
        for arity in range(max(start_support,len(upper)),maximum_support+1):
            cnf=CardEnc.equals(lits=list(range(1,count+1)),bound=arity,top_id=count,encoding=EncType.seqcounter);cnf.extend(clauses)
            with Solver(name='g4',bootstrap_with=cnf.clauses)as solver:
                for iteration in range(maximum_windows):
                    remaining=deadline-time.monotonic()
                    if remaining<.05:break
                    state=timed_solve(solver,min(1,remaining))
                    if state is not True:
                        exhausted.append(dict(arity=arity,status='enumeration_exhausted_solver_UNSAT_NO_archived_RUP'if state is False else'UNKNOWN_NOT_infeasible'));break
                    model={abs(v):v>0 for v in solver.get_model()};axes=[i for i in range(count)if model.get(i+1,False)]
                    if len(axes)!=arity:raise ValueError('exact-cardinality window differs')
                    solver.add_clause([-(i+1)for i in axes]);polarity=bad[target_row,axes]
                    patterns=(good[:,axes]^polarity)@np.asarray([1<<j for j in range(arity)],dtype=np.int64);observed=tuple(map(int,np.unique(patterns)))
                    if 0 in observed:raise ValueError('SAT-selected window contains its forbidden target pattern')
                    if len(observed)>(1<<arity)-(1<<(arity-2)):result['density_pruned']+=1;continue
                    key=(arity,observed)
                    if key not in cache:
                        if arity<=6:
                            finite=catalog.synthesize_partial(sum(1<<w for w in observed),1,arity)
                            cache[key]=dict(finite,backend='verified_finite_partial_cell_catalog')
                        else:cache[key]=dict(solve_primitive(env,arity,observed,0,min(1,max(.01,deadline-time.monotonic()))),backend='LP_integer_recovery')
                    query=dict(axes=axes,polarity=list(map(int,polarity)),observed_good_patterns=list(observed),**cache[key]);result['window_queries'].append(query)
                    if query.get('coefficients'):
                        actual=[]
                        for index,p in zip(axes,polarity):
                            c,*row=map(int,F[index]);actual.append((1-c,tuple(-v for v in row))if p else(c,tuple(row)))
                        q=tuple(query['coefficients']);compiled,weights=extend_on_affine_forms(q,actual)
                        audit=verify_integer_safe_substitution(q,actual,compiled,weights)
                        native_words=np.asarray([sum(int(b)<<i for i,b in enumerate(row))for row in native],dtype=np.uint64)
                        wrong_words=np.asarray([sum(int(b)<<i for i,b in enumerate(row))for row in wrong],dtype=np.uint64)
                        Z=features(native_words,n)[1].astype(np.int64);W=features(wrong_words,n)[1].astype(np.int64)
                        zero_energy=Z@np.asarray(compiled,dtype=np.int64);wrong_energy=W@np.asarray(compiled,dtype=np.int64)
                        if np.any(zero_energy)or np.any(wrong_energy<0)or wrong_energy[target_row]<1:raise ValueError('partial native substitution lost exact graph or target exclusion')
                        result.update(status='globally_nonnegative_partial_native_cell_HIT_NOT_full_leaf',selected_cell=query,
                                      native_coefficients=list(compiled),domain_weights=list(weights),scalar_identity_audit=audit,
                                      native_maxQ=max(map(abs,compiled)),native_NNZ=sum(v!=0 for v in compiled),
                                      covered_wrong_rows=list(map(int,np.flatnonzero(wrong_energy))),new_physical_variables=0)
                        break
                    if len(result['window_queries'])%16==0:result['seconds']=time.monotonic()-started;atomic_json(output,result)
                if result.get('selected_cell')or time.monotonic()>=deadline:break
    result.update(seconds=time.monotonic()-started,distinct_primitive_queries=len(cache),
                  distinct_primitive_LPs=sum(q.get('backend')=='LP_integer_recovery'for q in cache.values()),enumeration_results=exhausted)
    atomic_json(output,result);return result


def build_bank(source,roots,checkpoint,mode):
    saved=json.loads(checkpoint.read_text());n=saved['core_variables'];words=saved['complete_good_zero_words']
    native=((np.asarray(words,dtype=np.uint64)[:,None]>>np.arange(n,dtype=np.uint64))&1).astype(np.int64);wrong=native.copy();wrong[:,-1]^=1
    if mode=='native':return native,wrong,np.column_stack([np.zeros(n,dtype=np.int64),np.eye(n,dtype=np.int64)]).tolist()
    bank=json.loads(roots.read_text())
    with np.load(source,allow_pickle=False)as f:A=f['A'];old=f['old'];meta=json.loads(str(f['metadata']))
    if bank['source_problem_sha256']!=meta['problem_sha256']or saved['source_problem_sha256']!=hashlib.sha256(source.read_bytes()).hexdigest():raise ValueError('affine dictionary source binding differs')
    query=saved['source_query'];phase=np.asarray([query['phase_mask']>>i&1 for i in range(A.shape[1])],dtype=np.int64)
    expected=np.column_stack([A[:,1:],old[:,query['retained_input_axes']],(old[:,query['pair'][0]]^old[:,query['pair'][1]])^(A@phase%2)])
    if not np.array_equal(expected,native):raise ValueError('dictionary and native truth ordering differs')
    design=np.column_stack([np.ones(len(native),dtype=np.int64),native]);bad_design=np.column_stack([np.ones(len(wrong),dtype=np.int64),wrong]);buckets={}
    forms=[[*row,*([0]*(n+1-len(row)))]for row in bank['root_coefficients']]
    for i in range(A.shape[1]-1,n):
        row=[0]*(n+1);row[i+1]=1;forms.append(row)
    for form in forms:
        values=design@np.asarray(form,dtype=np.int64);bad_values=bad_design@np.asarray(form,dtype=np.int64)
        if np.any((values!=0)&(values!=1)):raise ValueError('non-Boolean affine dictionary feature')
        if np.all(values==values[0]):continue
        if values[0]:form=[1-form[0],*(-v for v in form[1:])];values=1-values;bad_values=1-bad_values
        signature=(tuple(map(int,values)),tuple(map(int,bad_values)));score=(sum(map(abs,form)),sum(v!=0 for v in form),tuple(form))
        if signature not in buckets or score<buckets[signature][0]:buckets[signature]=(score,form)
    # Equivalent care coordinates are collapsed for information selection,
    # not declared identical globally or coefficient-optimal. Every chosen
    # affine representative receives its own integer-safe domain extension.
    return native,wrong,[v[1]for v in sorted(buckets.values(),key=lambda v:v[0])]


def run(source,roots,checkpoint,output,mode,seconds=60,maximum_support=8,maximum_windows=64):
    if output.exists()or not 1<=seconds<=100:raise ValueError('fresh bounded projection experiment required')
    native,wrong,forms=build_bank(source,roots,checkpoint,mode)
    result=select_and_synthesize(forms,native,wrong,18,output,seconds=seconds,maximum_support=maximum_support,maximum_windows=maximum_windows)
    result.update(mode=mode,source_checkpoint_sha256=hashlib.sha256(checkpoint.read_bytes()).hexdigest(),
                  source_problem_sha256=hashlib.sha256(source.read_bytes()).hexdigest(),root_dictionary_sha256=hashlib.sha256(roots.read_bytes()).hexdigest())
    atomic_json(output,result);print(result['status'],'mode',mode,'features',len(forms),'support lower',result['support_arity_lower_bound'],'queries',len(result['window_queries']),'maxQ',result.get('native_maxQ'),flush=True)


def control(output):
    forms=np.column_stack([np.zeros(3,dtype=np.int64),np.eye(3,dtype=np.int64)]).tolist()
    good=np.asarray([[w>>i&1 for i in range(3)]for w in[0,1,2,7]],dtype=np.int64);bad=good.copy();bad[:,-1]^=1
    positive=select_and_synthesize(forms,good,bad,3,output.with_suffix('.AND.json'),seconds=10,maximum_support=3,maximum_windows=4,start_support=3)
    good=np.asarray([[w>>i&1 for i in range(3)]for w in[0,3,5,6]],dtype=np.int64);bad=good.copy();bad[:,-1]^=1
    negative=select_and_synthesize(forms,good,bad,0,output.with_suffix('.XOR.json'),seconds=10,maximum_support=3,maximum_windows=4,start_support=3)
    import gurobipy as gp
    with gp.Env(empty=True)as env:
        env.setParam('OutputFlag',0);env.setParam('ThreadLimit',1);env.start()
        dual=solve_primitive(env,3,(0,3,5,6),4,5)
    if not positive.get('selected_cell')or negative.get('selected_cell')or not dual.get('farkas'):
        raise ValueError('SAT projection and quadratic feasibility controls failed')
    atomic_json(output,dict(status='projection_controls_separate_information_from_quadratic_feasibility',positive=positive['status'],negative=negative['status'],independent_XOR_LP_dual=dual))


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for name in('source','roots','checkpoint'):p.add_argument('--'+name,type=Path)
    p.add_argument('--output',type=Path,required=True);p.add_argument('--mode',choices=('native','affine'),default='native');p.add_argument('--seconds',type=float,default=60)
    p.add_argument('--maximum-support',type=int,default=8);p.add_argument('--maximum-windows',type=int,default=64);p.add_argument('--control',action='store_true');a=p.parse_args()
    if a.control:control(a.output)
    elif a.source and a.roots and a.checkpoint:run(a.source,a.roots,a.checkpoint,a.output,a.mode,a.seconds,a.maximum_support,a.maximum_windows)
    else:p.error('source,roots and checkpoint or controls required')
