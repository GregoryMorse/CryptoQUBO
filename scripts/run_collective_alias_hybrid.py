"""Finite exact-cut/LP-first search of the evidenced8192 collective window.

This is a discovery experiment, not a uniform compiler. SAT selects semantic
witnesses, real LP tests feasibility, exact word certificates alone exclude
choices. No coefficient box, timeout, or numerical dual learns a rejection.
Every produced formula still needs an independent full-cube publication audit.
"""
from pathlib import Path
import argparse
import json
import sys
import time
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:sys.path.insert(0,str(ROOT))
from scripts.search_collective_alias_cube_benders import run as search
from scripts.verify_collective_alias_benders import run as verify
from scripts.probe_collective_alias_chart import run as oracle
from scripts.polish_streaming_fixed_leaf import atomic_json


def run(source,face_proof,direction,crossings,resume,seeds,output,*,seconds=160,rounds=5,oracle_seconds=20,recover_seed=None):
    if not 30<=seconds<=300 or not 1<=rounds<=8 or not 10<=oracle_seconds<=45:
        raise ValueError('finite hybrid discovery budget required')
    started=time.monotonic();deadline=started+seconds;output.parent.mkdir(parents=True,exist_ok=True)
    records=[];report=dict(format='cryptoqubo.collective-alias-exact-hybrid.v1',status='searching',records=records,
        source=source.as_posix(),face_proof=face_proof.as_posix(),public_catalog_mutated=False,
        uniform_linear_compiler_NOT_claimed=True,all_negatives_scoped_to_fixed_alias_window=True)
    def save():report.update(seconds=time.monotonic()-started);atomic_json(output,report)
    save()
    if recover_seed is not None:
        from scripts.exactify_alias_objective_dual import run as recover
        seed_path=output.parent/'seed.exact.json';recovered=recover(recover_seed,face_proof,seed_path)
        report.update(recovered_seed=seed_path.as_posix(),recovered_seed_status=recovered['status']);save()
        if recovered['status']!='exact_fixed_alias_chart_obstruction':
            report['status']='unresolved_exact_seed_recovery';save();return report
        seeds=[*seeds,seed_path]
    for index in range(rounds):
        remaining=deadline-time.monotonic()
        if remaining<15:report['status']='deadline';break
        prefix=output.parent/f'candidate{index:02}'
        master=prefix.with_suffix('.master.json');checked=prefix.with_suffix('.proof.json');phase=prefix.with_suffix('.phase.json')
        row=dict(index=index,master=master.as_posix(),independent_master_proof=checked.as_posix(),phase=phase.as_posix());records.append(row);save()
        result=search(face_proof,direction,crossings,master,seconds=min(20,remaining-10),iterations=100,
            resume=resume,seed_obstructions=seeds)
        row.update(master_status=result['status'],cuts=len(result['cuts']),inherited_cuts=result['inherited_exact_cuts']);save()
        verify(master,face_proof,direction,crossings,checked)
        if result['status']!='native_cube_survivor_NOT_QUBO_feasibility':
            report['status']=result['status'];break
        remaining=deadline-time.monotonic()
        if remaining<11:report['status']='deadline_before_real_oracle';break
        tested=oracle(source,face_proof,direction,crossings,phase,seconds=min(oracle_seconds,remaining-1),
            chart_report=master,alias_energy=True)
        row.update(phase_status=tested['status'],phase_seconds=tested['seconds']);save()
        if tested['status']=='exact_fixed_alias_chart_obstruction':
            row['exact_obstruction_rhs']=tested['exact_alias_chart_obstruction']['positive_rhs']
            resume=master;seeds=[phase];save();continue
        report['status']=tested['status'];report['last_phase']=phase.as_posix();break
    else:report['status']='finite_round_limit'
    save();print(dict(status=report['status'],candidates=len(records),seconds=report['seconds']),flush=True);return report


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for name in ('source','face-proof','direction','crossings','resume','output'):p.add_argument('--'+name,type=Path,required=True)
    p.add_argument('--seed-obstruction',type=Path,action='append',default=[])
    p.add_argument('--recover-seed',type=Path)
    p.add_argument('--seconds',type=float,default=160);p.add_argument('--rounds',type=int,default=5)
    p.add_argument('--oracle-seconds',type=float,default=20);a=p.parse_args()
    run(a.source,a.face_proof,a.direction,a.crossings,a.resume,a.seed_obstruction,a.output,
        seconds=a.seconds,rounds=a.rounds,oracle_seconds=a.oracle_seconds,recover_seed=a.recover_seed)
