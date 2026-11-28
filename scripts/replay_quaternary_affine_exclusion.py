"""Reconstruct and independently replay a fixed-parent quaternary exclusion."""
from pathlib import Path
from itertools import combinations
import argparse,hashlib,json,sys,time
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT)not in sys.path:sys.path.insert(0,str(ROOT))
from scripts.derive_dyadic_quadratic_gate_lift import BinarySpan
from scripts.mine_conditioned_facet_carry_coordinates import bit_column
from scripts.probe_promoted_orbit_carry_cells import promoted_geometry
from scripts.profile_composed_next_carry import composed_base_identity
from scripts.probe_quaternary_affine_carry_cell import geometry_master
from scripts.certify_affine_root_enumeration import replay_rup
from scripts.polish_streaming_fixed_leaf import atomic_json


def run(source,carry,report_path,output):
    started=time.monotonic();data=json.loads(source.read_text());old=json.loads(carry.read_text());report=json.loads(report_path.read_text())
    if not report['status'].startswith('exact_')or 'geometry_excluded'not in report['status']or report['source_sha256']!=hashlib.sha256(source.read_bytes()).hexdigest():raise ValueError('source-bound exact geometry exclusion expected')
    if data['source_parent_carry_sha256']!=old['parent_carry_sha256']or composed_base_identity(data['parent_base'])!=composed_base_identity(old['parent_base']):raise ValueError('source/known carry parent mismatch')
    g=promoted_geometry(data['parent_base']);n=data['inputs'];words=data['input_words'];B=np.asarray([[(w>>i)&1 for i in range(n)]for w in words],dtype=np.int64)
    if tuple(g['words'])!=tuple(words)or g['carry']!=bit_column(data['carry_bits']):raise ValueError('actual full arithmetic carry changed')
    quadratic=[g['span'].reduce(g['columns'][i]&g['columns'][j])[0]for i,j in combinations(range(n),2)]
    outputs=[g['span'].reduce(bit_column(sum(c+B@np.asarray(row,dtype=np.int64)for c,row in cell['forms'])>=2))[0]for cell in old['cells']]
    if __import__('functools').reduce(int.__xor__,outputs,0)!=g['span'].reduce(g['carry'])[0]:raise ValueError('old cells do not implement actual complete carry')
    space=BinarySpan(quadratic);pivots=sorted(space.basis)
    def compact(v):return sum((v>>p&1)<<i for i,p in enumerate(pivots))
    if len(BinarySpan(compact(v[0])for v in space.basis.values()).basis)!=len(pivots):raise ValueError('quadratic projection not injective')
    clauses,variables=geometry_master([compact(v)for v in quadratic],[compact(v)for v in outputs],n,
        outputs=report.get('outputs',1),fix_all=report.get('fixed_all_old_outputs',False))
    if len(clauses)!=report['CNF_clauses']or variables!=report['CNF_variables']:raise ValueError('fresh master CNF geometry differs from saved proof')
    proof=report_path.with_suffix('.drup')
    if hashlib.sha256(proof.read_bytes()).hexdigest()!=report['proof_sha256']:raise ValueError('proof hash differs')
    checked=replay_rup(clauses,proof.read_text().splitlines(),variables)
    result=dict(format='cryptoqubo.fresh-quaternary-geometry-proof-replay.v1',status='fresh_actual_parent_carry_geometry_and_RUP_proof_verified',
        source_sha256=report['source_sha256'],known_carry_sha256=hashlib.sha256(carry.read_bytes()).hexdigest(),
        submitted_report_sha256=hashlib.sha256(report_path.read_bytes()).hexdigest(),proof_sha256=report['proof_sha256'],
        actual_carry_implemented_by_old_cells_freshly_verified=True,outputs=report.get('outputs',1),fixed_all_old_outputs=report.get('fixed_all_old_outputs',False),
        independent_replay=checked,scope='This fixed parent and independent affine0..3 adjacent-root cells only;not all multi-output QUBOs or other parents.',
        seconds=time.monotonic()-started,public_modular_catalog_mutated=False,uniform_linear_compiler_proved=False)
    atomic_json(output,result);print({k:result[k]for k in('status','outputs','seconds')},flush=True);return result


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for name in('source','carry','report','output'):p.add_argument('--'+name,type=Path,required=True)
    a=p.parse_args();run(a.source,a.carry,a.report,a.output)
