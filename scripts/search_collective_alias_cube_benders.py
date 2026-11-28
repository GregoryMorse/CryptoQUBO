"""Exact cube-clause search over the evidenced10-state collective alias window.

Only eight antipodal pairs change. Their aliases vary the three lower state
axes observed in the first-crossing witnesses plus all seven quarter axes.
SAT selectors are search variables, never QUBO auxiliaries. A cube survivor
still needs real/integer full-cube QUBO feasibility; scoped SAT-UNSAT needs
independent arithmetic clause replay AND a RUP proof.
"""
from itertools import combinations
from pathlib import Path
import argparse
import hashlib
import json
import sys
import time

ROOT=Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:sys.path.insert(0,str(ROOT))
from scripts.probe_positive_zero_face_pivot import fiber_aliases
from scripts.probe_collective_alias_chart import check_prefix_chart
from scripts.search_counted_half_state_merges import find_parity_cube_obstruction,replay_farkas
from scripts.polish_streaming_fixed_leaf import atomic_json


def exactly_one_groups(groups):
    clauses=[]
    for group in groups:
        if not group or len(set(group))!=len(group):raise ValueError('nonempty distinct selector domains required')
        clauses.append(list(group));clauses.extend([-a,-b] for a,b in combinations(group,2))
    return clauses


def cube_clause(case,proof,fixed,variables):
    replay_farkas(case,proof);clause=set()
    for word,_weight in proof['zero_word_weights']:
        if not _weight:continue
        if word in fixed:continue
        if word not in variables:raise ValueError('cube zero does not belong to the collective selector grammar')
        clause.add(-variables[word])
    if not clause:raise ValueError('cube contradicts the already verified fixed old zeros')
    return sorted(clause)


def restore_exact_cuts(report,base,fixed,variables,*,resume=None,seed_obstructions=()):
    """Replay every inherited arithmetic cut before it enters the SAT master.

    Numeric LP outcomes never enter here. A saved seed must contain an exact
    native-word contradiction on the same face and on a chart in this grammar.
    """
    cuts=[];seen=set();case=dict(base,selected=tuple(sorted(fixed|set(variables))))
    if resume is not None:
        saved=json.loads(resume.read_text())
        invariant=('format','source_face_sha256','window_axes','observed_lower_axes',
            'quarter_axes','representatives','domains','selector_groups','initial_clauses','selectors')
        for key in invariant:
            if json.dumps(saved[key])!=json.dumps(report[key]):raise ValueError('resume changed immutable grammar: '+key)
        for cut in saved['cuts']:
            clause=cube_clause(case,cut['proof'],fixed,variables)
            if clause!=cut['clause']:raise ValueError('resume changed an exact conditional clause')
            key=tuple(clause)
            if key not in seen:cuts.append(dict(cut));seen.add(key)
    for path in seed_obstructions:
        seed=json.loads(path.read_text())
        if (seed.get('status')!='exact_fixed_alias_chart_obstruction'
                or seed.get('source_face_sha256')!=report['source_face_sha256']
                or not seed.get('exact_alias_chart_obstruction')):
            raise ValueError('only exact hash-matched word obstructions may seed a master')
        selected=tuple(seed['selected_zero_words']);chosen=set(selected)-fixed
        if len(selected)!=len(set(selected)) or not fixed<=set(selected) or not chosen<=set(variables):
            raise ValueError('seed chart is outside the declared fixed-window grammar')
        mask=(1<<base['width'])-1
        if any(mask^w not in selected for w in selected):raise ValueError('seed chart lost complement consistency')
        if any(len(set(group)&{variables[w] for w in chosen})!=1 for group in report['selector_groups']):
            raise ValueError('seed chart does not select exactly one option per semantic pair')
        check_prefix_chart(base,selected)
        proof=seed['exact_alias_chart_obstruction'];replay_farkas(dict(base,selected=selected),proof)
        clause=cube_clause(case,proof,fixed,variables);key=tuple(clause)
        if key not in seen:
            cuts.append(dict(proof=proof,clause=clause,kind='seed_exact_alias_objective_dual',
                source=path.as_posix(),source_sha256=hashlib.sha256(path.read_bytes()).hexdigest()))
            seen.add(key)
    return cuts


def run(face_proof,direction,crossings,output,*,seconds=90,iterations=200,resume=None,seed_obstructions=()):
    from pysat.solvers import Solver
    from scripts.search_dyadic_sat_lp_any import verify_rup_proof
    if not 1<=seconds<=120 or not 1<=iterations<=500:raise ValueError('finite collective selector search required')
    started=time.monotonic();deadline=started+seconds;face=json.loads(face_proof.read_text());d=json.loads(direction.read_text())
    trace=json.loads(crossings.read_text());base=dict(face['core_decoder']);n=base['width'];mask=(1<<n)-1
    old=set(face['zero_face']['selected_zero_words']);representatives=tuple(d['released_antipodal_pair_words'])
    affected={w for a in representatives for w in (a,mask^a)};fixed=old-affected
    quarter=tuple(i for i,(l,r) in enumerate(zip(base['left_weights'],base['right_weights'])) if l and not r and l%(base['modulus']//4)==0)
    changed=0
    for row in trace['records']:changed|=row['original_word']^row['new_word']
    lower=tuple(i for i in range(n) if changed>>i&1 and i not in quarter)
    axes=tuple(sorted((*quarter,*lower)))
    if len(axes)>12 or any(base['right_weights'][i] for i in axes):raise ValueError('bounded observed left-only state window required')
    domains=[];variables={};selector_groups=[];next_var=1
    for a in representatives:
        aliases,_y=fiber_aliases(base,a,variable_axes=axes);domain=tuple(int(w) for w in aliases if int(w)!=a)
        if not domain or len(domain)>255:raise ValueError('small complete nonidentity alias domains required')
        selectors=[]
        for w in domain:
            if w in variables or mask^w in variables or w in fixed or mask^w in fixed:raise ValueError('overlapping semantic pair domains')
            variables[w]=variables[mask^w]=next_var;selectors.append(next_var);next_var+=1
        domains.append(domain);selector_groups.append(tuple(selectors))
    initial=exactly_one_groups(selector_groups);cuts=[]
    report=dict(format='cryptoqubo.collective-alias-cube-benders.v1',source_face_proof=face_proof.as_posix(),
        source_face_sha256=hashlib.sha256(face_proof.read_bytes()).hexdigest(),status='searching',
        window_axes=axes,observed_lower_axes=lower,quarter_axes=quarter,representatives=representatives,
        domains=domains,selector_groups=selector_groups,initial_clauses=initial,cuts=cuts,
        selectors=next_var-1,domain_sizes=list(map(len,domains)),public_catalog_mutated=False,
        no_general_leaf_infeasibility_or_new_QUBO_claim=True)
    cuts.extend(restore_exact_cuts(report,base,fixed,variables,resume=resume,seed_obstructions=seed_obstructions))
    report.update(resume_source=resume.as_posix() if resume else None,inherited_exact_cuts=len(cuts))
    all_clauses=initial+[cut['clause'] for cut in cuts]
    def save():report.update(seconds=time.monotonic()-started,iterations=len(cuts));atomic_json(output,report)
    save()
    with Solver(name='g4',bootstrap_with=all_clauses,with_proof=True) as solver:
        for iteration in range(iterations):
            if time.monotonic()>=deadline:report['status']='deadline';break
            if not solver.solve():
                rup=list(solver.get_proof() or [])+['0']
                report.update(status='exact_UNSAT_ONLY_this_fixed_window_and_nonidentity_grammar',
                    RUP=rup,RUP_verification=verify_rup_proof(all_clauses,rup));save();return report
            model=set(solver.get_model());chosen=[]
            for domain,group in zip(domains,selector_groups):
                options=[w for w,v in zip(domain,group) if v in model]
                if len(options)!=1:raise ValueError('SAT master violated exact-one domains')
                chosen.append(options[0])
            chart=tuple(sorted(fixed|{w for a in chosen for w in (a,mask^a)}))
            check_prefix_chart(base,chart);case=dict(base,selected=chart)
            new=tuple(w for w in chart if w not in old)
            proof=find_parity_cube_obstruction(case,maximum_triples=2100000,maximum_width=25,origins=new,require_all_invalid=False)
            if proof is None:
                report.update(status='native_cube_survivor_NOT_QUBO_feasibility',selected_zero_words=chart,
                    chosen_words=chosen,changed_old_words=sorted(affected));save();return report
            clause=cube_clause(case,proof,fixed,variables)
            if clause in all_clauses:raise ValueError('cube clause did not eliminate the current selector assignment')
            cuts.append(dict(proof=proof,clause=clause));all_clauses.append(clause);solver.add_clause(clause);save()
        else:report['status']='finite_iteration_limit'
    save();print(dict(status=report['status'],cuts=len(cuts),domains=report['domain_sizes']),flush=True);return report


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--face-proof',type=Path,required=True)
    p.add_argument('--direction',type=Path,required=True);p.add_argument('--crossings',type=Path,required=True)
    p.add_argument('--output',type=Path,required=True);p.add_argument('--seconds',type=float,default=90)
    p.add_argument('--iterations',type=int,default=200);p.add_argument('--resume',type=Path)
    p.add_argument('--seed-obstruction',type=Path,action='append',default=[]);a=p.parse_args()
    run(a.face_proof,a.direction,a.crossings,a.output,seconds=a.seconds,iterations=a.iterations,
        resume=a.resume,seed_obstructions=a.seed_obstruction)
