"""Search the proved complete rational zero space;retain all finite witnesses.

The LP covers all native quadratic zero directions. Integer proposals use
the stored integral sublattice only;no saturation or integer optimum claim.
"""
from pathlib import Path
import argparse,hashlib,json,sys,time
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT)not in sys.path:sys.path.insert(0,str(ROOT))
from scripts.polish_streaming_fixed_leaf import atomic_json,features
from scripts.synthesize_native_zero_basis import solve


def run(kernel,output,seconds=110,cap=128,resume=None,integer_physical=False):
    import gurobipy as gp
    started=time.monotonic();saved=json.loads(kernel.read_text());B=np.asarray(saved['basis'],dtype=np.int64)
    if output.exists()or not saved['basis_proof'].get('full_rational_quadratic_zero_space_proved'):raise ValueError('fresh full rational zero-space solve required')
    n=saved['core_variables'];zeros=saved['complete_good_zero_words'];wrong=saved['complete_conditional_wrong_words'];words=saved['initial_invalid_words']
    if resume:
        previous=json.loads(resume.read_text())
        if previous['kernel_sha256']!=hashlib.sha256(kernel.read_bytes()).hexdigest():raise ValueError('resume belongs to another complete zero space')
        if not set(words).issubset(previous['invalid_words']):raise ValueError('resume lost inherited native witnesses')
        words=previous['invalid_words']
    _,X=features(np.asarray(words,dtype=np.uint64),n);energies=X.astype(np.int64)@B.T
    cuts=[dict(word=w,basis_energies=list(map(int,row)))for w,row in zip(words,energies)]
    with gp.Env(empty=True)as env:
        env.setParam('OutputFlag',0);env.setParam('ThreadLimit',1);env.start()
        result=solve(env,B,n,zeros,wrong,cap,output,seconds=seconds,initial_cuts=cuts,global_radius=3,maximum_new_cuts=512,integer_physical=integer_physical)
    # Retain even geometrically redundant words in the portable full-space
    # checkpoint;they need not remain redundant after a future chart change.
    result.update(format='cryptoqubo.complete-rational-zero-space-synthesis.v1',kernel_sha256=hashlib.sha256(kernel.read_bytes()).hexdigest(),
                  checkpoint_sha256=saved['checkpoint_sha256'],source_problem_sha256=saved['source_problem_sha256'],carry_sha256=saved['carry_sha256'],
                  source_query=saved['source_query'],basis_proof=saved['basis_proof'],
                  invalid_words=list(dict.fromkeys([*words,*[c['word']for c in result['near_invalid_cuts']]])),
                  LP_covers_all_native_quadratic_zero_directions=True,integer_proposals_only_stored_sublattice=not integer_physical,
                  integer_MIP_covers_all_native_integer_coefficients=bool(integer_physical),
                  integer_lattice_saturation_NOT_claimed=True,public_modular_catalog_mutated=False,uniform_linear_compiler_proved=False,
                  seconds=time.monotonic()-started)
    if resume:result['resumed_from_sha256']=hashlib.sha256(resume.read_bytes()).hexdigest()
    atomic_json(output,result);print(result['status'],'full rational dimension',len(B),'maxQ',result.get('maxQ'),'cut rows',len(result['near_invalid_cuts']),flush=True)


def control(output):
    import gurobipy as gp
    # Every integral-coordinate vector in B has even native coefficients.
    # AND needs maxQ>=3;the cap3solution therefore REQUIRES rational basis
    # coordinates,demonstrating the new physical-integrality branch.
    B=2*np.asarray([[0,0,1,-1,0,0,0],[0,0,1,0,-1,0,0],[0,0,1,0,0,-1,0]],dtype=np.int64)
    with gp.Env(empty=True)as env:
        env.setParam('OutputFlag',0);env.setParam('ThreadLimit',1);env.start()
        result=solve(env,B,3,[0,1,2,7],[4,5,6,3],3,output.with_suffix('.point.json'),seconds=10,integer_physical=True)
    if result.get('maxQ')!=3 or not result.get('integer_MIP_uses_native_coefficients_not_basis_coordinates'):
        raise ValueError('native integer/nonintegral basis-coordinate control failed')
    atomic_json(output,dict(status='native_integrality_strictly_beyond_unsaturated_integer_basis_control_passed',maxQ=3,
                           native_coefficients=result['coefficients'],no_integral_basis_coordinates_possible=True))


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--kernel',type=Path);p.add_argument('--output',type=Path,required=True)
    p.add_argument('--seconds',type=float,default=110);p.add_argument('--cap',type=int,default=128);p.add_argument('--resume',type=Path)
    p.add_argument('--integer-physical',action='store_true');p.add_argument('--control',action='store_true');a=p.parse_args()
    if a.control:control(a.output)
    elif a.kernel:run(a.kernel,a.output,a.seconds,a.cap,a.resume,a.integer_physical)
    else:p.error('verified kernel or control required')
