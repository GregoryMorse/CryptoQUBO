"""Source-bound exact replay of the three fixed-window six-native exclusions."""
from pathlib import Path
import argparse,hashlib,json,sys,time
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT)not in sys.path:sys.path.insert(0,str(ROOT))
from compiler.arithmetic_graph_cells import problem,solve_sat
from compiler.finite_relation_cells import FiniteRelationCellCatalog
from compiler.semantic_cell_replacement import prepare_projection
from scripts.arithmetic_polish_refresh_source import EXPECTED,validate_current_catalog
from scripts.polish_streaming_fixed_leaf import atomic_json
from scripts.publish_signed_trit_circuit_gain import sha
from sat_qubo.shared_inverse_leaf import compile_shared_inverse_leaf


def run(output):
    import z3
    validate_current_catalog()
    if output.exists():raise ValueError('fresh fixed-scope replay destination required')
    base=ROOT/'research_results/compact_campaign_20261001';catalog=FiniteRelationCellCatalog();rules={};sources={}
    for number in(2568,2570,2572):
        path=base/f'round{number}/joint.json';saved=json.loads(path.read_bytes());sources[path.relative_to(ROOT).as_posix()]=sha(path)
        if saved['source_catalog_sha256']!=EXPECTED or saved['verified_candidates']:raise ValueError('unchanged no-gain source-bound solve records required')
        for row in saved['records']:
            for rule in row['solve'].get('implication_certificates',[]):
                key=(tuple(rule['required_zero_points']),rule['implied_zero_point']);rules[key]=rule
    for(S,bad),rule in rules.items():
        mask=sum(1<<w for w in S)
        if np.any(((catalog.Z&np.uint64(mask))==np.uint64(mask))&((catalog.Z&np.uint64(1<<bad))==0)):
            raise ValueError('cross-case zero implication does not hold in the complete published cone')
    source=base/'round2564/locality.json';old=json.loads(source.read_bytes());sources[source.relative_to(ROOT).as_posix()]=sha(source)
    report=dict(status='fixed_window_boundary_replay_running',source_catalog_sha256=EXPECTED,source_hashes=sources,
        independent_all_facet_implications_replayed=len(rules),facet_completeness_source=catalog.metadata['source'],records=[],
        scope='These87 fixed projected charts,any4 retained literal inputs,and2 deterministic outputs with a globally nonnegative six-native cell;NOT all QUBOs.',
        modular_catalog_mutated=False,uniform_linear_compiler_proved=False,formal_unsatisfiability_proof_NOT_claimed=True)
    started=time.monotonic()
    for row in old['records']:
        for scope in row['arithmetic_possible_scopes']:
            parent=compile_shared_inverse_leaf(row['modulus']);projection=prepare_projection(parent,row['axes'],joint=True)
            data=problem(projection,scope['inputs'],scope['nonlinear_monomial_coefficients'],scale=1)
            answer=solve_sat(data,catalog,seconds=45,rule_bank=list(rules.values()))
            if answer['status']!='exact_SAT_UNSAT_restricted_arithmetic_graph_scope':raise ValueError('fixed-window UNSAT failed fresh exact-arithmetic replay')
            name='m'+str(row['modulus'])+'_axes'+'_'.join(map(str,row['axes']))+'.smt2';path=output.parent/name
            path.parent.mkdir(parents=True,exist_ok=True);path.write_text(answer.pop('exact_master_SMT2'),encoding='utf-8')
            # Parse the portable formula into a SECOND fresh solver;this is
            # exact reproducibility,not a claim of an externally checked proof.
            second=z3.SolverFor('QF_BV');second.set(timeout=45000);second.from_string(path.read_text())
            if second.check()!=z3.unsat:raise ValueError('portable SMT2 did not independently reproduce the exact restricted UNSAT')
            answer.pop('all_applied_zero_implications');answer['implication_certificates']=[]
            report['records'].append(dict(modulus=row['modulus'],axes=row['axes'],inputs=scope['inputs'],
                full_ring_modulus=data['effective_modulus'],output_weight_scale=1,solve=answer,
                SMT2_path=path.relative_to(ROOT).as_posix(),SMT2_sha256=sha(path),
                fresh_master_UNSAT=True,separate_SMT2_parse_UNSAT=True))
            atomic_json(output,report);print('REPLAYED_FIXED_WINDOW_BOUNDARY',row['modulus'],row['axes'],answer['seconds'],flush=True)
    if len(report['records'])!=3:raise ValueError('all three exact locality exceptions required')
    report.update(status='three_full_ring_fixed_window_boundaries_replayed',seconds=time.monotonic()-started)
    validate_current_catalog();atomic_json(output,report)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--output',type=Path,required=True);a=p.parse_args();run(a.output.resolve())
