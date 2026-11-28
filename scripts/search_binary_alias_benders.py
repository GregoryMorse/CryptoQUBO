"""ALL-alias SAT/LP with logarithmic selector encoding and exact cuts only.

By default no inherited zero is mandatory. Binary selectors choose one alias in each
complementary inverse-prefix pair; they are search bits, NOT QUBO auxiliaries.
Only exact native Farkas proofs learn clauses. Feasibility uses the bounded
Phase-I/exact-kernel engine without a coefficient cap. A timeout learns no cut.
An explicit wire-slice option freezes ONLY the wire-consistent inherited
prefix groups, and is labelled a conditional grammar, never global ALL-alias.
"""
from pathlib import Path
import argparse,hashlib,json,sys,time
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:sys.path.insert(0,str(ROOT))
from scripts.polish_streaming_fixed_leaf import atomic_json
from scripts.search_recharted_all_fiber_energy import all_pair_domains
from scripts.verify_collective_release_rechart import verify_alias_census
from scripts.search_counted_half_state_merges import replay_farkas
from scripts.search_dyadic_sat_lp_any import verify_rup_proof
from scripts.probe_reduced_phase_one_rechart import run as probe
from scripts.build_wire_retirement_slices import wire_words,evaluate


def binary_selector_cnf(sizes):
    groups=[];clauses=[];next_var=1
    for size in sizes:
        if type(size) is not int or not 1<=size<=32768:raise ValueError('finite nonempty alias domain required')
        width=(size-1).bit_length();bits=tuple(range(next_var,next_var+width));next_var+=width;groups.append(bits)
        for var in bits:clauses.append([var,-var])  # register otherwise unconstrained selector bits
        for value in range(size,1<<width):clauses.append([(-v if value>>j&1 else v) for j,v in enumerate(bits)])
    if next_var-1>4096:raise ValueError('independent RUP selector budget exceeded')
    return tuple(groups),clauses


def forbid_tuple(groups,indices,affected):
    return sorted({(-v if indices[g]>>j&1 else v) for g in affected for j,v in enumerate(groups[g])})


def proof_clause(case,proof,lookup,groups,indices):
    replay_farkas(case,proof);affected=set()
    for word,weight in proof['zero_word_weights']:
        if not weight:continue
        if word not in lookup:raise ValueError('Farkas zero is outside the independently checked complete alias pool')
        group,index=lookup[word]
        if indices[group]!=index:raise ValueError('Farkas zero is not the selected alias')
        affected.add(group)
    return forbid_tuple(groups,indices,affected)


def restrict_alias_domains(domains,mask,mandatory,*,coefficients=None,width=None):
    """Singleton required prefix pairs; retain EVERY alias in the other pairs."""
    mandatory=set(mandatory);seen=set();restricted=[]
    if coefficients is not None and (width is None or len(coefficients)!=width*(width+1)//2+1):
        raise ValueError('aligned partial QUBO required for heuristic ordering')
    for domain in domains:
        matches=[w for w in domain if w in mandatory or mask^w in mandatory]
        if len(matches)>1:raise ValueError('two different mandatory aliases in the same prefix pair')
        seen.update(w for a in matches for w in (a,mask^a) if w in mandatory)
        if matches:restricted.append(tuple(matches))
        elif coefficients is None:restricted.append(tuple(domain))
        else:restricted.append(tuple(sorted(domain,key=lambda w:(evaluate(coefficients,w,width)+evaluate(coefficients,mask^w,width),w))))
    if seen!=mandatory:raise ValueError('mandatory zero is outside the complete alias pool')
    return tuple(restricted)


def run(source,output,*,case_index=0,seconds=120,iterations=40,seed=0,seed_proof=None,counted_export=True,
        wire_slices=None,wire_index=0):
    from pysat.solvers import Solver
    if not 20<=seconds<=180 or not 1<=iterations<=128:raise ValueError('finite binary-alias campaign required')
    started=time.monotonic();deadline=started+seconds;data=json.loads(source.read_text());record=data['cases'][case_index]
    base=record['case'];n=base['width'];mask=(1<<n)-1;domains,reps,census=all_pair_domains(base)
    complete=verify_alias_census(base,domains,census);wire=None;mandatory=()
    if wire_slices is not None:
        sliced=json.loads(wire_slices.read_text())
        if sliced['source_sha256']!=hashlib.sha256(source.read_bytes()).hexdigest():raise ValueError('wire slices refer to another root geometry source')
        wire=sliced['slices'][wire_index]
        if wire['case_index']!=case_index:raise ValueError('wire slice belongs to a different geometry')
        mandatory=wire_words(data['source_case'],record,wire['axis'],wire['phase'])
        if list(mandatory)!=wire['matched_zero_words']:raise ValueError('wire-consistent inherited witness set changed')
        domains=restrict_alias_domains(domains,mask,mandatory,coefficients=wire['partial_coefficients'],width=n)
    groups,clauses=binary_selector_cnf(tuple(map(len,domains)))
    lookup={};preferred=[];old=set(base['selected']);rng=np.random.default_rng(seed)
    for g,domain in enumerate(domains):
        matches=[]
        for i,w in enumerate(domain):
            for z in (w,mask^w):
                if z in lookup:raise ValueError('overlapping inverse-prefix pair domains')
                lookup[z]=(g,i)
            if w in old or mask^w in old:matches.append(i)
        preferred.append((0 if wire is not None else matches[0] if matches else 0) if seed==0 else int(rng.integers(len(domain))))
    trace=[];cuts=[];known=set();work=output.parent/(output.stem+'_trials');work.mkdir(parents=True,exist_ok=True)
    report=dict(format='cryptoqubo.binary-all-alias-benders.v1',status='searching',source_sha256=hashlib.sha256(source.read_bytes()).hexdigest(),
        source_face_sha256=data.get('source_face_sha256'),geometry_id=record['id'],case=base,
        target_counted_variables=record['target_counted_variables'],alias_census=census,independent_pool_replay=complete,
        selector_bits=sum(map(len,groups)),selector_groups=groups,initial_clauses=clauses,
        mandatory_inherited_zeros=len(mandatory),mandatory_zero_words=mandatory,
        all_native_aliases_allowed=wire is None,physical_auxiliary_bits=0,
        coefficient_cap_NOT_imposed=True,seed=seed,trace=trace,exact_cuts=cuts,public_catalog_mutated=False,
        no_uniform_compiler_or_general_radix_lower_bound_claim=True)
    if wire is not None:
        report.update(format='cryptoqubo.binary-wire-conditional-alias-benders.v1',
            wire_slice_sha256=hashlib.sha256(wire_slices.read_bytes()).hexdigest(),wire_slice=wire,
            source_case=data['source_case'],geometry_record=record,
            domain_sizes=list(map(len,domains)),heuristic_ordering='partial_energy_sum_of_antipodal_aliases_then_word',
            seed_proof_scope='only_this_conditional_wire_grammar')
    def save():report['seconds']=time.monotonic()-started;atomic_json(output,report)
    if seed_proof is not None:
        prior=json.loads(seed_proof.read_text())
        if prior['case']!=base or prior['status']!='exact_fixed_teacher_infeasible':raise ValueError('matching exact fixed-teacher seed required')
        seed_indices=[None]*len(groups)
        for w in base['selected']:
            g,i=lookup[w]
            if seed_indices[g] is not None and seed_indices[g]!=i:raise ValueError('seed teacher contains multiple aliases in a prefix pair')
            seed_indices[g]=i
        if any(i is None for i in seed_indices):raise ValueError('seed teacher omits a prefix pair')
        clause=proof_clause(base,prior['exact_proof'],lookup,groups,seed_indices)
        cuts.append(dict(clause=clause,proof=prior['exact_proof'],selected_words=base['selected'],indices=seed_indices,kind='replayed_fixed_teacher_seed'))
    save()
    with Solver(name='g4',bootstrap_with=clauses,with_proof=True) as master:
        for cut in cuts:master.add_clause(cut['clause'])
        master.set_phases([v if preferred[g]>>j&1 else -v for g,bits in enumerate(groups) for j,v in enumerate(bits)])
        for iteration in range(iterations):
            if deadline-time.monotonic()<12:report['status']='finite_deadline_NOT_infeasibility';break
            master.conf_budget(20000);sat=master.solve_limited()
            if sat is None:continue  # same live solver, no inference and no restart
            if sat is False:
                proof=list(master.get_proof() or [])+['0'];check=verify_rup_proof(clauses+[c['clause'] for c in cuts],proof)
                report.update(status=('exact_ALL_alias_UNSAT_for_THIS_fixed_geometry' if wire is None else 'exact_conditional_wire_alias_UNSAT_NOT_global_geometry_UNSAT'),terminal_RUP=proof,independent_RUP_replay=check);save();break
            positives={v for v in master.get_model() if v>0}
            indices=tuple(sum((1<<j) for j,v in enumerate(bits) if v in positives) for bits in groups)
            if any(i>=len(domain) for i,domain in zip(indices,domains)):raise ValueError('binary selector chose an invalid code')
            chosen=tuple(domain[i] for domain,i in zip(domains,indices));selected=tuple(sorted(w for a in chosen for w in (a,mask^a)))
            case=dict(base,selected=selected);identifier=hashlib.sha256(json.dumps(case,sort_keys=True).encode()).hexdigest()
            trial_source=work/f'trial{iteration}_source.json';trial_output=work/f'trial{iteration}.json'
            atomic_json(trial_source,dict(source_face_sha256=data.get('source_face_sha256'),cases=[dict(id=identifier,case=case,target_counted_variables=record['target_counted_variables'],exact_proof=None)]))
            report['active_trial']=dict(iteration=iteration,indices=indices,selected_zero_words=selected,
                source=trial_source.as_posix(),output=trial_output.as_posix())
            save()  # Preserve the exact selected chart BEFORE any kernel/LP work.
            remaining=deadline-time.monotonic();budget=min(20,max(10,remaining-2))
            try:
                result=probe(trial_source,trial_output,seconds=budget,lp_method=1,full_cube=True,
                    initial_constraint_words=tuple(sorted(known)[:30000]),counted_export=counted_export)
            except Exception as error:
                report.update(status='selected_alias_trial_exception_NOT_infeasibility',
                    trial_error=dict(kind=type(error).__name__,message=str(error)))
                save();raise
            known.update(result['known_constraint_words'])
            step=dict(iteration=iteration,status=result['status'],trial=trial_output.as_posix(),indices=indices,
                selected_zero_words=selected,zero_kernel=result['exact_zero_parameterization'],seconds=result['seconds'])
            trace.append(step);save()
            report.pop('active_trial',None)
            if result['status']=='exact_fixed_teacher_infeasible':
                clause=proof_clause(case,result['exact_proof'],lookup,groups,indices)
                if any(c['clause']==clause for c in cuts):raise ValueError('exact learned clause failed to remove the current assignment')
                cuts.append(dict(clause=clause,proof=result['exact_proof'],selected_words=selected,indices=indices,kind='exact_native_Farkas'))
                master.add_clause(clause);save();continue
            if result['status'] in ('verified_finite_reduced_phase_I_QUBO','verified_integer_native_chart_NOT_counted_export'):
                report.update(status=(('verified_integer_ALL_alias_leaf_REQUIRES_independent_replay' if wire is None else 'verified_integer_wire_conditional_leaf_REQUIRES_independent_replay') if counted_export else 'verified_integer_native_control_NOT_counted_export'),
                    positive_trial=trial_output.as_posix(),certificate=result);save();break
            # No numeric status/timeout is learned as a clause. Preserve this
            # very assignment as a real follow-up, rather than blocking it.
            report.update(status='unresolved_selected_alias_chart_NOT_infeasibility',pending_trial=trial_output.as_posix());save();break
        else:report['status']='finite_iteration_limit_NOT_infeasibility'
    save();print(dict(status=report['status'],selectors=report['selector_bits'],cuts=len(cuts),trials=len(trace),seconds=report['seconds']),flush=True);return report


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for name in ('source','output'):p.add_argument('--'+name,type=Path,required=True)
    p.add_argument('--case-index',type=int,default=0);p.add_argument('--seconds',type=float,default=120);p.add_argument('--iterations',type=int,default=40)
    p.add_argument('--seed',type=int,default=0);p.add_argument('--seed-proof',type=Path)
    p.add_argument('--wire-slices',type=Path);p.add_argument('--wire-index',type=int,default=0);a=p.parse_args()
    run(a.source,a.output,case_index=a.case_index,seconds=a.seconds,iterations=a.iterations,seed=a.seed,
        seed_proof=a.seed_proof,wire_slices=a.wire_slices,wire_index=a.wire_index)
