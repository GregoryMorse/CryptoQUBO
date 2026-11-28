"""Try all bounded physical points in a verified full integer zero lattice.

No coordinate-radius box; no old off-chart catalog polynomial is mixed into
the lattice. A near-feasible integer point only supplies an affine origin.
"""
from pathlib import Path
import argparse,hashlib,json,sys,time
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT)not in sys.path:sys.path.insert(0,str(ROOT))
from sat_qubo.modular_cache import load_modular_cache
from scripts.polish_streaming_fixed_leaf import atomic_json,features,side_residues,separate,score,physical_score
from scripts.solve_prime_chart_direct_ilp import validate_repair_hint
from scripts.recover_dyadic_zero_lattice import full_smooth_kernel,verify_cached_basis
from scripts.probe_streaming_lattice_recovery import integer_lattice_repair


def run(source,relaxation,catalog,output,seconds=65,small_moves=False):
    if output.exists()or not 15<=seconds<=100:raise ValueError('fresh bounded full-lattice repair required')
    began=time.monotonic();sha=lambda p:hashlib.sha256(p.read_bytes()).hexdigest()
    d=json.loads(source.read_bytes());lp=json.loads(relaxation.read_bytes())
    p=lp['modulus'];L=lp['left_basis'];R=lp['right_basis'];n=len(L)+len(R)
    old=load_modular_cache(catalog)[p,1,False]
    if n>20 or list(old[2])!=L or list(old[3])!=R:raise ValueError('unchanged reviewed ports required')
    _,Z=features(lp['selected_words'],n);Z=Z.astype(np.int64)
    q=validate_repair_hint(d,sha(catalog),sha(relaxation),p,L,R,Z)
    _,proof=full_smooth_kernel(Z)
    B,index=verify_cached_basis(d['native_basis'],Z,proof['native_free_columns'],proof['congruence']['triangular_lattice_index'])
    left=side_residues(L,p);right=side_residues(R,p)
    known=set(lp['known_constraint_words'])|set(lp['selected_words'])|set(d['known_constraint_words'])
    cap=physical_score(old[6])[0]-1
    report=dict(format='cryptoqubo.inequality-metric-prime-recovery.v1',status='full_saturated_lattice_integer_repair_in_progress',
        candidate_origin='verified-full-saturated-native-basis-with-no-coordinate-box',
        modulus=p,left_basis=L,right_basis=R,left_offset=0,right_offset=0,
        variables=n,auxiliary_bits=0,catalog_sha256=sha(catalog),LP_sha256=sha(relaxation),
        recovery_hint_sha256=sha(source),full_integer_kernel_proof=proof,cached_basis_exact_index=index,
        coordinate_radius=None,all_coefficients_including_constant_cap=cap,
        cut_policy=0,small_move_objective=small_moves,origin_is_NOT_a_feasible_incumbent=True,
        public_catalog_mutated=False,uniform_linear_compiler_proved=False,global_optimality_NOT_claimed=True)
    def save():
        report.update(seconds=time.monotonic()-began,known_constraint_words=sorted(known));atomic_json(output,report)
    def checkpoint(value,audit=None):
        report['raw_returned_integer_point']=list(value)
        if audit is not None:report['returned_point_audit']=audit
        save()
    save()
    candidate,status=integer_lattice_repair(dict(modulus=p,left_basis=L,right_basis=R,target=1),left,right,
        B,q,known,cap=cap,radius=None,timeout=max(2,seconds-(time.monotonic()-began)-3),
        threads=1,checkpoint=checkpoint,cuts=0,prefer_small_moves=small_moves)
    report['solver_status']=status
    if candidate is not None:
        bad,audit=separate(candidate,left,right,p,1,exact=True)
        if bad or audit['status']!='verified' or np.any(Z@np.asarray(candidate,dtype=np.int64)):
            raise ValueError('candidate failed original chart or full arithmetic audit')
        report.update(status='integer_prime_metric_HIT_REQUIRES_independent_replay',coefficients=candidate,
            actual_score=score(candidate),physical_actual_score=physical_score(candidate),integer_audit=audit)
    else:report['status']='bounded_full_lattice_search_unresolved_NOT_infeasibility'
    save();print(p,report['status'],report.get('actual_score'),report['seconds'],flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for name in('source','relaxation','catalog','output'):p.add_argument('--'+name,type=Path,required=True)
    p.add_argument('--small-moves',action='store_true');p.add_argument('--seconds',type=float,default=65)
    a=p.parse_args();run(a.source,a.relaxation,a.catalog,a.output,a.seconds,a.small_moves)
