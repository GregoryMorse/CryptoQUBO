"""Generate exact quadratic parity-cube obstructions without an LP solver.

Four zero words u,v,w,t with u XORv XORw XORt=0 complete a cube. Put
o=Maj(u,v,w) bitwise and a=u XORo,b=v XORo,c=w XORo. The nonempty directions
a,b,c are pairwise disjoint. Each physical coordinate is constant or one
possibly complemented abstract cube coordinate. A degree<=2 polynomial
therefore has equal sums on the two four-point parity halves. Nonnegativity
and four selected zeros force the other four energies to zero as well.

We forbid this ONLY when a completion is decoded-invalid, preserving harmless
planes. Every exported row identity, reference phase and resulting clause is
checked with integer arithmetic. This is a necessary-condition grammar, NOT
a positive leaf compiler, global radix lower bound, or Sidon requirement.
"""
from __future__ import annotations
import argparse
import hashlib
import json
from pathlib import Path
import sys
import time
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:sys.path.insert(0,str(ROOT))
from scripts.polish_streaming_fixed_leaf import atomic_json,features
from scripts.search_dyadic_joint_phase_sat_lp import phase_selection_cnf,transferable_clauses
from scripts.search_dyadic_sat_lp_any import verify_farkas_conflict
from scripts.probe_dyadic_repeated_input_lift import make_case
from scripts.search_dyadic_controller_coupled_sat_lp import make_full_case,make_all_physical_case
from sat_qubo.shared_inverse_leaf import compile_shared_inverse_leaf


def cube_completion(zeros):
    if len(zeros)!=4 or len(set(zeros))!=4:return None
    u,v,w,t=map(int,zeros)
    if u^v^w^t:return None
    origin=(u&v)|(u&w)|(v&w)
    a,b,c=u^origin,v^origin,w^origin
    if not a or not b or not c:return None
    if a&b or a&c or b&c:raise AssertionError('majority differences must be disjoint')
    return (origin,origin^a^b,origin^a^c,origin^b^c)


def parent_digest(parent):
    return hashlib.sha256(json.dumps(parent,sort_keys=True,separators=(',',':')).encode()).hexdigest()


def architecture_name(case):
    return {'full_controller_energy':'full','all_physical_coordinate_energy':'all_physical'}.get(
        case.get('search_architecture'),'projected')


def cube_context(case):
    g=case['g'];width=g['phase_matrix'].shape[1]
    if width>13 or g['core']>14:raise ValueError('bounded finite cube grammar required')
    phases=np.arange(1<<width,dtype=np.uint64)
    bits=((phases[:,None] >> np.arange(width,dtype=np.uint64))&1).astype(np.int64)
    residual=(g['carry'][:,None]+g['phase_matrix'].astype(np.int64) @ bits.T)%2
    valid=((residual[g['parent_rows']] ^ case['transition'][:,None])==0)
    masks=[int.from_bytes(row.tobytes(),'little') for row in np.packbits(valid,axis=1,bitorder='little')]
    all_phases=(1<<(1<<width))-1;admissible=all_phases
    for rows in case['groups'].values():
        union=0
        for row in rows:union |= masks[int(row)]
        admissible &= union
    care=case['case']['reduced'].get('care_words',case['case']['full']['care_words'])
    _,care_matrix=features(care,g['core'])
    lookup={row.tobytes():int(word) for word,row in zip(care,care_matrix)}
    invalid=case['case']['reduced']['invalid_matrix']
    invalid_words=np.asarray([lookup[row.tobytes()] for row in invalid],dtype=np.uint64)
    words=np.concatenate((g['words'],invalid_words))
    if len(set(map(int,words)))!=len(words):raise ValueError('unique care coordinates required')
    location=np.full(1<<g['core'],-1,dtype=np.int32);location[words]=np.arange(len(words))
    group=np.full(len(g['words']),-1,dtype=np.int32)
    for index,rows in enumerate(case['groups'].values()):group[rows]=index
    if np.any(group<0):raise ValueError('every semantic row needs an actual unit group')
    matrix=np.vstack((g['matrix'],invalid)).astype(np.int64)
    return dict(case=case,master=phase_selection_cnf(case),matrix=matrix,words=words,location=location,
        semantic=g['matrix'],valid=valid,valid_masks=masks,all_phases=all_phases,
        admissible=admissible,groups=group,phase_width=width)


def checked_cube_proof(context,flat):
    if len(flat)!=9 or any(type(i) is not int for i in flat):raise ValueError('nine explicit integer indices required')
    zero=flat[:4];gap=flat[4:8];phase=flat[8];semantic=context['semantic']
    if len(set(zero))!=4 or any(not 0<=i<len(semantic) for i in zero):raise ValueError('distinct semantic zero rows required')
    if len(set(gap))!=4 or any(not 0<=i<len(context['matrix']) for i in gap):raise ValueError('distinct gap rows required')
    if not 0<=phase<(1<<context['phase_width']):raise ValueError('phase index out of range')
    completion=cube_completion([int(context['words'][i]) for i in zero])
    if completion is None or set(completion)!={int(context['words'][i]) for i in gap}:
        raise ValueError('record is not a disjoint-block parity cube')
    bounds=np.concatenate((1-context['valid'][:,phase].astype(np.int8),
        np.ones(len(context['matrix'])-len(semantic),dtype=np.int8)))
    proof=dict(zero_rows=zero,zero_weights=[-1]*4,gap_rows=gap,gap_weights=[1]*4,
        reference_phase=[(phase>>j)&1 for j in range(context['phase_width'])],
        recovery_method='solver_free_disjoint_block_parity_cube')
    proof['strict_integer_contradiction']=verify_farkas_conflict(context['matrix'],bounds,semantic,proof)
    master=context['master']
    proof['learned_clauses']=transferable_clauses(proof,master['selectors'],master['invalid_literals'],len(semantic))
    return proof


def verify_cube_record(parent,case,record,*,return_clauses=False):
    if record.get('format')!='cryptoqubo.exact-parity-cube-cuts.v1':raise ValueError('recognized cube format required')
    if record['parent_decoder_sha256']!=parent_digest(parent):raise ValueError('cube parent mismatch')
    architecture=architecture_name(case)
    if (record['architecture'],record['d'],record['control'])!=(architecture,case['d'],case['control']):
        raise ValueError('cube arithmetic architecture mismatch')
    context=cube_context(case);clauses=[];unconditional=0
    for flat in record['cuts']:
        proof=checked_cube_proof(context,flat)
        unconditional+=any(i>=len(context['semantic']) for i in proof['gap_rows'])
        if return_clauses:clauses.extend(proof['learned_clauses'])
    result=dict(exact_integer_cube_identities_replayed=len(record['cuts']),
        unconditional_cubes=unconditional,all_clauses_reconstructed=True)
    return (result,clauses) if return_clauses else result


def generate(parent,case,output,*,seconds=60,maximum_cuts=50000,maximum_candidates=5000000):
    if not 1<=seconds<=120 or not 1<=maximum_cuts<=100000 or not 1<=maximum_candidates<=5000000:
        raise ValueError('finite bounded cube census required')
    start=time.monotonic();deadline=start+seconds;context=cube_context(case);g=case['g']
    words=g['words'];n=len(words);group=context['groups'];valid=context['valid_masks'];all_phases=context['all_phases']
    first,second=np.triu_indices(n,k=1);differences=words[first]^words[second]
    order=np.argsort(differences,kind='stable');first=first[order];second=second[order];differences=differences[order]
    boundaries=np.r_[0,np.flatnonzero(differences[1:]!=differences[:-1])+1,len(differences)]
    counts=dict(canonical_quadruples=0,same_unit_rejections=0,degenerate_plane_rejections=0,
        unreachable_zero_supports=0,harmless_cube_completions=0,outside_retained_care=0)
    cuts=[];unconditional=0;stop='complete_pair_xor_census';finished=True
    for begin,end in zip(boundaries[:-1],boundaries[1:]):
        if end-begin<2:continue
        left,right=np.triu_indices(end-begin,k=1)
        a=first[begin+left];b=second[begin+left];c=first[begin+right];d=second[begin+right]
        # Only (a,b),(c,d) with a<b<c<d; each XOR-zero quartet appears once.
        keep=b<c;a,b,c,d=(arr[keep] for arr in (a,b,c,d))
        for quartet in zip(a,b,c,d):
            if len(cuts)>=maximum_cuts or counts['canonical_quadruples']>=maximum_candidates or time.monotonic()>=deadline:
                finished=False;stop='cut_budget' if len(cuts)>=maximum_cuts else 'candidate_budget' if counts['canonical_quadruples']>=maximum_candidates else 'deadline';break
            counts['canonical_quadruples']+=1;zero=list(map(int,quartet))
            if len({int(group[i]) for i in zero})<4:counts['same_unit_rejections']+=1;continue
            completion=cube_completion([int(words[i]) for i in zero])
            if completion is None:counts['degenerate_plane_rejections']+=1;continue
            gap=[int(context['location'][word]) for word in completion]
            if any(i<0 for i in gap):counts['outside_retained_care']+=1;continue
            allowed=context['admissible']
            for row in zero:allowed &= valid[row]
            if not allowed:counts['unreachable_zero_supports']+=1;continue
            invalid=0
            for row in gap:invalid |= all_phases if row>=len(words) else all_phases^valid[row]
            relevant=allowed&invalid
            if not relevant:counts['harmless_cube_completions']+=1;continue
            phase=(relevant&-relevant).bit_length()-1;flat=zero+gap+[phase]
            proof=checked_cube_proof(context,flat);cuts.append(flat)
            unconditional+=any(i>=len(words) for i in gap)
        if not finished:break
    architecture=architecture_name(case)
    report=dict(format='cryptoqubo.exact-parity-cube-cuts.v1',architecture=architecture,d=case['d'],control=case['control'],
        parent_decoder_sha256=parent_digest(parent),core_variables=g['core'],physical_variables=case['case']['physical_variables'],
        cuts=cuts,counts=counts,unconditional_cubes=unconditional,admissible_affine_phases=context['admissible'].bit_count(),
        complete_pair_xor_census=finished,stop_reason=stop,seconds=time.monotonic()-start,
        coefficient_solver_invoked=False,necessary_conditions_only=True,public_catalog_mutated=False,uniform_linear_recurrence_proved=False)
    report['independent_replay']=verify_cube_record(parent,case,report);atomic_json(output,report)
    print({k:report[k] for k in ['architecture','physical_variables','counts','unconditional_cubes','admissible_affine_phases','stop_reason','seconds']},flush=True)
    return report


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--portfolio',type=Path);parser.add_argument('--index',type=int)
    parser.add_argument('--architecture',choices=('projected','full','all_physical'),default='projected')
    parser.add_argument('--control',action='store_true');parser.add_argument('--d',type=int,choices=(0,1),default=1)
    parser.add_argument('--seconds',type=float,default=60);parser.add_argument('--maximum-cuts',type=int,default=50000)
    parser.add_argument('--maximum-candidates',type=int,default=5000000);parser.add_argument('--output',type=Path,required=True)
    args=parser.parse_args();parent=(json.loads(args.portfolio.read_text())['representatives'][args.index]['certificate']
        if args.portfolio else compile_shared_inverse_leaf(512))
    case={'projected':make_case,'full':make_full_case,'all_physical':make_all_physical_case}[args.architecture](parent,args.d,args.control)
    generate(parent,case,args.output,seconds=args.seconds,maximum_cuts=args.maximum_cuts,maximum_candidates=args.maximum_candidates)
