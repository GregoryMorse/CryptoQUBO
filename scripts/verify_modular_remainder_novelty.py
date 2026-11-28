"""Rebuild actual care,all quadratic duals,and residue CNF before RUP replay."""
from pathlib import Path
import argparse, hashlib, json, sys, time
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT)not in sys.path:sys.path.insert(0,str(ROOT))
from scripts.search_modular_boolean_cell_remainders import modular_remainder_cnf,add_output_novelty
from scripts.certify_affine_root_enumeration import replay_rup
from scripts.probe_promoted_orbit_carry_cells import promoted_geometry
from scripts.probe_carry_quadratic_rank import relation_coset
from scripts.polish_streaming_fixed_leaf import features,atomic_json
from scripts.mine_conditioned_facet_carry_coordinates import bit_column


def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()


def run(source,problem,roots,candidate,proof,output):
    started=time.monotonic();data=json.loads(source.read_text());pool=json.loads(roots.read_text());saved=json.loads(candidate.read_text())
    if (saved['status']!='complete_modular_remainder_census_independently_RUP_verified'
            or saved['new_patterns']or saved['divisor']!=3 or saved['novelty_requirement']is None
            or saved['problem_sha256']!=sha(problem)or saved['roots_sha256']!=sha(roots)
            or saved['proof_sha256']!=sha(proof)):
        raise ValueError('bound exact novelty exclusion required;not a timeout or general census')
    with np.load(problem,allow_pickle=False)as f:A=f['A'];N=f['inverse'];minor=f['minor_rows'];C=f['C'];meta=json.loads(str(f['metadata']))
    expected=np.asarray([[1,*(w>>j&1 for j in range(data['inputs']))]for w in data['input_words']],dtype=np.int64)
    g=promoted_geometry(data['parent_base'])
    if (meta['source_sha256']!=sha(source)or pool['source_problem_sha256']!=sha(problem)
            or not np.array_equal(A,expected)or not np.array_equal(N@A[minor],np.eye(A.shape[1],dtype=np.int64))
            or not np.array_equal(A@N,C)or tuple(g['words'])!=tuple(data['input_words'])
            or g['carry']!=bit_column(data['carry_bits'])):
        raise ValueError('fresh actual parent or integer inverse differs')
    excluded=[]
    for coeff in pool['root_coefficients']:
        if len(coeff)!=A.shape[1]or any(type(v)is not int for v in coeff):raise ValueError('literal aligned root required')
        truth=A@np.asarray(coeff,dtype=np.int64)
        if truth[0]or np.any((truth!=0)&(truth!=1)):raise ValueError('invalid real affine Boolean root')
        excluded.append(tuple(map(int,truth[minor])))
    bdd=modular_remainder_cnf(C,excluded,3)
    _,F=features(data['input_words'],data['inputs']);packed=np.packbits(F.astype(np.uint8),axis=1,bitorder='little')
    rows=[int.from_bytes(row.tobytes(),'little')for row in packed];_,_,duals,rank=relation_coset(rows,0)
    if rank+len(duals)!=len(A):raise ValueError('quadratic relation kernel is not complete')
    indices=[];offsets=[0]
    for word in duals:
        v=0
        for i,row in enumerate(rows):
            if word>>i&1:v^=row;indices.append(i)
        if v:raise ValueError('dual does not cancel all true quadratic moments')
        offsets.append(len(indices))
    add_output_novelty(bdd,C,3,np.asarray(indices,dtype=np.int64),np.asarray(offsets,dtype=np.int64))
    if len(bdd.clauses)!=saved['CNF_clauses']or bdd.next_id-1!=saved['CNF_variables']:
        raise ValueError('fresh residue CNF differs from submitted proof problem')
    checked=replay_rup(bdd.clauses,proof.read_text().splitlines(),bdd.next_id-1)
    result=dict(format='cryptoqubo.fresh-modular-remainder-novelty-proof.v1',
        status='fresh_actual_parent_divisor3_output_quadraticity_exclusion_RUP_verified',
        source_sha256=sha(source),problem_sha256=sha(problem),candidate_sha256=sha(candidate),proof_sha256=sha(proof),
        actual_care_rows=len(A),inputs=A.shape[1]-1,quadratic_rank=rank,complete_dual_checks=len(duals),
        CNF_variables=bdd.next_id-1,CNF_clauses=len(bdd.clauses),independent_replay=checked,
        implication='Every feasible independent integer-affine divisor3 adjacent-root cell has a GF2 output in this full quadratic care space.',
        scope='This fixed parentA care and divisor3 only. NOT all outputs single-clique,NOT no divisor3 carry improvement,NOT other parents or general/coupled QUBOs.',
        public_modular_catalog_mutated=False,uniform_linear_compiler_proved=False,seconds=time.monotonic()-started)
    atomic_json(output,result);print({k:result[k]for k in('status','seconds')},flush=True);return result


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for name in('source','problem','roots','candidate','proof','output'):p.add_argument('--'+name,type=Path,required=True)
    a=p.parse_args();run(a.source,a.problem,a.roots,a.candidate,a.proof,a.output)
