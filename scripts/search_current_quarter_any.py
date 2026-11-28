"""Collective current-leaf retirement with ANY local output representatives.

No fixed residue table or guessed Boolean context. SAT chooses one zero in
each retained-input fiber; exact native-cube or field-Farkas dependencies
learn small clauses. Numerical infeasibility never learns a logical cut.
Every positive needs an unrestricted semantic LP, integer recovery, and the
complete counted cube/orbit audit. This is a fixed-window, not global search.
"""
from pathlib import Path
import argparse
import json
import sys
import time
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:sys.path.insert(0,str(ROOT))
from scripts.probe_current_quarter_retirement import quarter_geometry,quarter_case,uniform_codes,field_filter,full_case
from scripts.probe_promoted_orbit_parent_band import audited_active_core
from scripts.search_counted_half_state_merges import find_parity_cube_obstruction
from scripts.search_quarter_fiber_cube_benders import verify_cut
from scripts.search_dyadic_sat_lp_any import selection_cnf,verify_rup_proof
from scripts.search_routed_copy_inverse_leaf import rows
from scripts.polish_streaming_fixed_leaf import atomic_json


def code_fibers(base,digits,phase=0):
    digits=tuple(digits)
    if len(digits) not in (3,4):raise ValueError('three or four physical quarter outputs required')
    case=quarter_case(base,digits,phase,next(uniform_codes(digits,phase)))
    axes,kept,weights,unit=quarter_geometry(base);groups=[]
    for word in base['selected']:
        residue=sum(v*(word>>i&1) for i,v in zip(axes,weights))%4
        prefix=sum((word>>i&1)<<j for j,i in enumerate(kept))
        group=tuple(prefix|(out<<len(kept)) for out in range(1<<len(digits))
            if (phase+sum(v*(out>>j&1) for j,v in enumerate(digits)))%4==residue)
        if not group:raise ValueError('an arithmetic fiber is uncovered')
        groups.append(group)
    pool=tuple(w for group in groups for w in group)
    if len(set(pool))!=len(pool) or len(pool)>4096 or np.any(rows(case,pool)[2]):
        raise ValueError('bounded distinct arithmetic-valid local fibers required')
    case.pop('quarter_code');case['representative_rule']='ANY_per_retained_source_prefix'
    return case,tuple(groups)


def seeded_cuts(case,groups,variables,paths,digits,phase):
    result=[];seen=set()
    for path in paths:
        old=json.loads(Path(path).read_text())
        if old['format']=='cryptoqubo.current-quarter-retirement.v1':
            proofs=[r['exact_cube_obstruction'] for r in old['records']
                if tuple(r['digits'])==tuple(digits) and r['phase']==phase and 'exact_cube_obstruction' in r]
        elif old['format']=='cryptoqubo.current-quarter-ANY.v1':
            if tuple(old['digits'])!=tuple(digits) or old['phase']!=phase:continue
            proofs=[r['proof'] for r in old['exact_cuts']]
        else:raise ValueError('unrecognized current-window seed report')
        for proof in proofs:
            try:clause=sorted({-variables[w] for w,_ in proof['zero_word_weights']})
            except KeyError:raise ValueError('old cut is outside the current arithmetic code pool') from None
            if tuple(clause) in seen:continue
            verify_cut(case,groups,variables,proof,clause);seen.add(tuple(clause))
            result.append(dict(kind='replayed_seed',clause=clause,proof=proof))
    return result


def run(source,output,*,digits=(1,1,2),phase=0,seconds=60,seeds=()):
    import gurobipy as gp
    from pysat.solvers import Solver
    if not 5<=seconds<=120 or phase not in range(4):raise ValueError('short bounded ANY probe required')
    start=time.monotonic();deadline=start+seconds;base=audited_active_core(source,deadline=deadline)
    case,groups=code_fibers(base,digits,phase);variables,clauses=selection_cnf(groups)
    cuts=seeded_cuts(case,groups,variables,seeds,digits,phase)
    report=dict(format='cryptoqubo.current-quarter-ANY.v1',source=source,digits=digits,phase=phase,
        target_core_variables=case['width'],fiber_count=len(groups),pool_size=len(variables),status='unresolved',
        exact_cuts=cuts,seed_cuts=len(cuts),iterations=0,field_LPs=0,full_LPs=0,terminal_RUP=[],
        stop_reason='deadline',public_catalog_mutated=False,uniform_linear_compiler_proved=False,
        all_radix_or_other_parent_infeasibility_NOT_claimed=True)
    def save():report['seconds']=time.monotonic()-start;atomic_json(output,report)
    save()
    with gp.Env(empty=True) as env:
        env.setParam('OutputFlag',0);env.setParam('ThreadLimit',1);env.start()
        with Solver(name='g4',bootstrap_with=clauses,with_proof=True) as master:
            for cut in cuts:master.add_clause(cut['clause'])
            for iteration in range(10000):
                if time.monotonic()+.5>=deadline:break
                master.conf_budget(20000);sat=master.solve_limited()
                if sat is None:continue
                if sat is False:
                    proof=(master.get_proof() or [])+['0'];verify_rup_proof(clauses+[c['clause'] for c in cuts],proof)
                    report.update(status='exact_fixed_window_ANY_infeasible',terminal_RUP=proof,stop_reason='independent_RUP_verified');break
                positives={v for v in master.get_model() if v>0};chosen=[]
                for group in groups:
                    selected=[w for w in group if variables[w] in positives]
                    if len(selected)!=1:raise AssertionError('one selected representative per arithmetic fiber required')
                    chosen.append(selected[0])
                trial_case=dict(case,selected=tuple(sorted(chosen)));report['iterations']+=1
                proof=find_parity_cube_obstruction(trial_case);kind='native_cube'
                if proof is None:
                    report['field_LPs']+=1
                    field=field_filter(env,trial_case,seconds=min(1,max(.01,deadline-time.monotonic())),exact=True)
                    report['last_field']=field
                    if field['status']=='exact_field_obstruction':proof=field['proof'];kind='field_Farkas'
                    elif field['status']=='field_feasible':
                        report['full_LPs']+=1
                        def checkpoint(result):report['last_full_trial']=result;report['selected_words']=trial_case['selected'];save()
                        result=full_case(env,trial_case,min(deadline,time.monotonic()+8),checkpoint=checkpoint)
                        report['last_full_trial']=result
                        if result['status']=='verified_integer_quarter_retirement':
                            report.update(status='verified_smaller_quarter_leaf',certificate=result,case=trial_case,stop_reason='exact_positive');save();return report
                        report['stop_reason']='full_semantic_search_unresolved_without_exact_cut';break
                    if proof is None:
                        report['stop_reason']='field_unresolved_without_exact_cut';break
                clause=sorted({-variables[w] for w,_ in proof['zero_word_weights']})
                verify_cut(case,groups,variables,proof,clause);master.add_clause(clause)
                cuts.append(dict(kind=kind,clause=clause,proof=proof))
                if len(cuts)%32==0:save()
    save();print({k:report[k] for k in ('status','stop_reason','iterations','field_LPs','full_LPs','seconds')},flush=True)
    return report


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--source',type=Path,required=True)
    p.add_argument('--output',type=Path,required=True);p.add_argument('--digits',default='1,1,2')
    p.add_argument('--phase',type=int,default=0);p.add_argument('--seconds',type=float,default=60)
    p.add_argument('--seed',type=Path,action='append',default=[]);a=p.parse_args()
    data=json.loads(a.source.read_text());source=data.get('shared_leaf',data.get('source',data))
    run(source,a.output,digits=tuple(map(int,a.digits.split(','))),phase=a.phase,seconds=a.seconds,seeds=a.seed)
