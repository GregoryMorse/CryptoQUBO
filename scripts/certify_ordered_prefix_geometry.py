"""Independent CNF/RUP audit of selected initial ordered geometry negatives."""
from pathlib import Path
from threading import Timer
import argparse
import json
import sys
import time
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:sys.path.insert(0,str(ROOT))
from scripts.probe_streamed_paired_span import load_source
from scripts.refreshed_count_source import EXPECTED,CURRENT_FP
from scripts.polish_streaming_fixed_leaf import atomic_json
from scripts.publish_signed_trit_circuit_gain import sha
from scripts.certify_affine_root_enumeration import replay_rup,explicit_empty_step
from compiler.symbolic_count_range_oracle import compact_rup_lines
from compiler.streamed_prefix_context import prepare
from compiler.one_new_count_geometry import _geometry
from sat_qubo.shared_inverse_leaf import SHARED_CATALOG


def run(output):
    from pysat.solvers import Solver
    if output.exists() or sha(SHARED_CATALOG)!=EXPECTED:raise ValueError('fresh source-bound independent proof required')
    started=time.monotonic();state,c,g,directions,baseline=load_source()
    path=ROOT/'research_results/compact_campaign_20261001/round2400/ordered_prefix.json'
    saved=json.loads(path.read_bytes())
    if saved['source_catalog_sha256']!=EXPECTED or saved['source_fingerprint']!=CURRENT_FP:
        raise ValueError('ordered geometry baseline lost actual parent binding')
    bank={r['prefix_index']:r for r in saved['cases'] if r['new_count_outputs']==1}
    if set(bank)!=set(range(34)):raise ValueError('complete34prefix initial baseline required')
    report=dict(status='ordered_initial_geometry_independent_audit_running',source_catalog_sha256=EXPECTED,
        source_fingerprint=CURRENT_FP,baseline_sha256=sha(path),cases=[],catalog_mutated=False,
        scope='THREEselectedknownprefixes+ONEunknown0..3count+<=6THISbankcounts,ANYphysicalaffinephase. '
              'InitialCNFonly,noheuristicrangecuts. ExactnegativeONLYifthesavedRUPreplays. '
              'NOTallprefixes,allorderedcellsorallQUBOs.')
    atomic_json(output,report)
    for index in (0,6,9):
        row=bank[index]
        if row['result']['status']!='initial_geometry_native_UNSAT_NEEDS_independent_proof' or row['result']['attempts']:
            raise ValueError('only unmodified initial native geometry may be audited')
        augmented=prepare(c,row['prefix_form'])
        record=dict(prefix_index=index,prefix_form=row['prefix_form'],status='independent_geometry_budget_NOT_exclusion')
        report['cases'].append(record)
        try:
            geom=_geometry(augmented['B'],augmented['carry'],[[*bank[i]['prefix_form'],0] for i in range(34)],
                6,new_outputs=1,native_equations=False,at_most=True,maximum_rows=16384,maximum_inputs=48)
        except ValueError as error:
            if 'RAM guard' not in str(error):raise
            record.update(status='independent_geometry_encoding_size_guard_NOT_exclusion',error=str(error))
            atomic_json(output,report);continue
        cnf=geom['cnf'];record.update(CNF_variables=cnf.top,CNF_clauses=len(cnf.clauses))
        with Solver(name='g4',bootstrap_with=cnf.clauses,with_proof=True) as engine:
            timer=Timer(12,engine.interrupt);timer.start()
            try:answer=engine.solve_limited(expect_interrupt=True)
            finally:timer.cancel()
            if answer is False:
                lines,compression=compact_rup_lines(cnf.clauses,explicit_empty_step(engine.get_proof()))
                record.update(proof_additions=len(lines),compression=compression)
                if len(lines)<=12000:
                    proof=replay_rup(cnf.clauses,lines,cnf.top)
                    proofpath=output.parent/f'prefix{index}.drup'
                    proofpath.write_text('\n'.join(lines)+'\n',encoding='utf-8')
                    record.update(status='initial_ordered_geometry_independently_RUP_verified',
                        proof_sha256=sha(proofpath),independent_RUP=proof)
                else:record['status']='independent_geometry_RUP_size_guard_NOT_exclusion'
            elif answer is True:record['status']='CNF_SAT_native_negative_NOT_reproduced_NEEDS_diagnosis'
        print('ORDERED_RUP',index,record['status'],record['CNF_variables'],record['CNF_clauses'],flush=True)
        atomic_json(output,report)
    report.update(status='selected_initial_ordered_geometry_audit_complete',seconds=time.monotonic()-started,
        independently_certified_cases=sum(r['status']=='initial_ordered_geometry_independently_RUP_verified' for r in report['cases']),
        catalog_sha256_after=sha(SHARED_CATALOG))
    if report['catalog_sha256_after']!=EXPECTED:raise ValueError('independent proof audit changed catalog')
    atomic_json(output,report)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--output',type=Path,required=True)
    run(p.parse_args().output.resolve())
