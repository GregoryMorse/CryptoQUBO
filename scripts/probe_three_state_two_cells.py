"""Three-state/two-cell analytic resynthesis with a 2-adic syndrome join.

No QUBO or coefficient optimizer. Input-NOT AND/MAJ variants are affine
span equivalents, so only canonical columns are used. A necessary mod-2
syndrome join filters pairs before exact two-column ring membership.
Search scope: both replacement-weight vectors divisible by the minimum
2-adic ideal of the target quotient. Lower-valuation cancellations are NOT
searched or ruled out. Both original affine operand labels are preserved.
"""
from pathlib import Path
import argparse
from collections import defaultdict
import json
import sys
import time
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT)not in sys.path:sys.path.insert(0,str(ROOT))
from compiler.semantic_cell_replacement import prepare_projection,palette,candidate_cells
from compiler.dyadic_coordinate_windows import batch_medium_dyadic_two_column_span
from scripts.arithmetic_polish_refresh_source import EXPECTED,validate_current_catalog
from scripts.admit_witness_orbit_gains import successful
from scripts.admit_real_coordinate_gains import audit
from scripts.polish_streaming_fixed_leaf import atomic_json
from scripts.publish_signed_trit_circuit_gain import sha
from sat_qubo.shared_inverse_leaf import compile_shared_inverse_leaf,inverse_leaf_fingerprint,metrics,shared_leaf_rank
from sat_qubo.modular_qubo import solve_power_of_two_modular_linear_system


def pair_join(residual,target,modulus,*,full_span=False):
    nonzero=target[target!=0]
    if not len(nonzero):raise ValueError('affine target needs no replacement cells')
    scale=min(int(v)&-int(v)for v in nonzero);reduced=modulus//scale;wanted=target//scale
    port=next(j for j in range(2)if np.any(wanted[:,j]&1))
    target_signature=int.from_bytes(np.packbits(wanted[:,port]&1,bitorder='little').tobytes(),'little')
    column_scales=[]
    for j in range(residual.shape[1]):
        values=residual[:,j];nonzero=values[values!=0]
        column_scales.append(min((int(v)&-int(v)for v in nonzero),default=modulus))
    normalized=residual//np.asarray(column_scales)[None,:]if full_span else residual
    signatures=[int.from_bytes(np.packbits(normalized[:,j]&1,bitorder='little').tobytes(),'little')
                for j in range(residual.shape[1])]
    buckets=defaultdict(list)
    for j,s in enumerate(signatures):buckets[s].append(j)
    pairs=set()
    for i,s in enumerate(signatures):
        # At least one low coefficient is odd at this target's lowest
        # valuation. Cases10/01 and11 are all included for the chosen port.
        if s==target_signature and(not full_span or column_scales[i]<=scale):
            pairs.update((min(i,j),max(i,j))for j in range(len(signatures))if i!=j)
        pairs.update((i,j)for j in buckets.get(s^target_signature,())if i<j and
            (not full_span or max(column_scales[i],column_scales[j])<=scale))
        if full_span and column_scales[i]<scale:
            # If both contributions begin below the target ideal they must
            # cancel there. Their normalized binary signatures must agree.
            pairs.update((i,j)for j in buckets[s]if i<j and column_scales[j]<scale)
    return sorted(pairs),scale,reduced,wanted


def run(output,full_span=False):
    validate_current_catalog()
    if output.exists():raise ValueError('fresh dyadic syndrome-join resynthesis required')
    base=ROOT/'research_results/compact_campaign_20261001';source=base/'round2526/cells.json'
    successful(source.parent,1381);saved=json.loads(source.read_bytes())
    if saved['source_catalog_sha256']!=EXPECTED or saved['verified_candidates']:
        raise ValueError('same-epoch three-state negative source required; positives need admission')
    started=time.monotonic();deadline=started+215;parents={}
    report=dict(status='three_state_two_cell_syndrome_join_running',source_catalog_sha256=EXPECTED,
        sources={source.relative_to(ROOT).as_posix():sha(source)},records=[],verified_candidates=[],
        QUBO_optimizer_used=False,coefficient_optimizer_used=False,catalog_mutated=False,
        affine_NPN_variants_pruned_with_verified_span_identity=True,
        unrestricted_replacement_coefficients=full_span,
        scope=('Three current states -> two canonical AND2/MAJ3 cells, preserving current arithmetic labels. '
              'All dyadic replacement coefficients including normalized-column lower-valuation cancellation.'if full_span else
              'Three current states -> two canonical AND2/MAJ3 cells, target-ideal coefficient profile only. '
              'Lower-valuation cancellation is not covered.'))
    todo=[r for r in saved['records']if r['status']=='no_single_AND2_MAJ3_readout_replacement_found_in_tested_cells']
    report['declared_state_subsets']=len(todo)
    for old in todo:
        if deadline-time.monotonic()<3:break
        m=old['modulus']
        if m not in parents:
            p=compile_shared_inverse_leaf(m);p['verification'],p['independent_scalar_audit']=audit(p);parents[m]=p
        parent=parents[m]
        order=next(r['axes']for r in old['elimination_orders']if r['status']=='exact_energy_and_affine_quotient_prepared')
        projection=prepare_projection(parent,order)
        if projection['status']!='exact_energy_and_affine_quotient_prepared':raise ValueError('source projection changed')
        prepared=projection['prepared'];truths=[];gates=[];residuals=[];seen=set()
        for gate,truth in palette(projection['bits'],affine_equivalence_pruned=True):
            R=(truth-prepared['K']@truth[prepared['pivots']])%m
            if not np.any(R):continue
            key=min(R.tobytes(),((-R)%m).tobytes())
            if key in seen:continue
            seen.add(key);truths.append(truth);gates.append(gate);residuals.append(R)
        F=np.column_stack(truths);R=np.column_stack(residuals)
        pairs,scale,reduced,wanted=pair_join(R,prepared['residual_targets'],m,full_span=full_span)
        if full_span:reduced=m;wanted=prepared['residual_targets']
        row=dict(modulus=m,axes=old['axes'],elimination_order=order,canonical_cell_columns=len(gates),
            raw_cell_pairs=len(gates)*(len(gates)-1)//2,syndrome_join_pairs=len(pairs),
            target_ideal_scale=scale,reduced_modulus=reduced,pairs_tested=0,readout_hits=0,
            all_join_pairs_tested=True,status=('no_two_cell_fit_with_unrestricted_dyadic_weights'if full_span else
                                             'no_two_cell_fit_in_tested_target_ideal_profile'))
        report['records'].append(row)
        for start in range(0,len(pairs),256):
            if deadline-time.monotonic()<1:
                row['all_join_pairs_tested']=False;break
            chunk=pairs[start:start+256];first=[p[0]for p in chunk];second=[p[1]for p in chunk]
            passed,_=batch_medium_dyadic_two_column_span(R[:,first].T,R[:,second].T,wanted,reduced)
            row['pairs_tested']+=len(chunk)
            for at in map(int,np.flatnonzero(passed)):
                i,j=chunk[at];local=np.column_stack((R[:,i],R[:,j]))%reduced
                solutions=[solve_power_of_two_modular_linear_system(local.tolist(),wanted[:,p].tolist(),reduced)for p in range(2)]
                if any(s is None for s in solutions):raise ValueError('batched ring membership and exact Howell solver disagree')
                extra=np.column_stack([np.asarray(s.particular,dtype=np.int64)*(1 if full_span else scale)%m for s in solutions])
                C=prepared['inverse']@(prepared['T'][prepared['pivots']]-
                    F[prepared['pivots'],i,None]*extra[0,None,:]-F[prepared['pivots'],j,None]*extra[1,None,:])%m
                if np.any((prepared['A']@C+F[:,i,None]*extra[0,None,:]+F[:,j,None]*extra[1,None,:]-prepared['T'])%m):
                    raise ValueError('two-cell readout fails the complete source unit section')
                point=candidate_cells(parent,projection,C.tolist(),extra.tolist(),[gates[i],gates[j]],[truths[i],truths[j]])
                point['source_parent_fingerprint']=inverse_leaf_fingerprint(parent)
                point['verification'],point['independent_scalar_audit']=audit(point);row['readout_hits']+=1
                if shared_leaf_rank(point)<shared_leaf_rank(parent):
                    path=output.parent/f'private_two_cells_{m}.json';atomic_json(path,point)
                    report['verified_candidates'].append(dict(path=path.relative_to(ROOT).as_posix(),modulus=m,
                        variables=point['variables'],metrics=metrics(point),fingerprint=inverse_leaf_fingerprint(point),
                        parent_fingerprint=inverse_leaf_fingerprint(parent),independent_admission_STILL_required=True))
                    row.update(status='integer_verified_solver_free_three_to_two_gain',metrics=metrics(point),replacement_cells=[gates[i],gates[j]])
                break
            if report['verified_candidates']:break
        atomic_json(output,report)
        print('THREE_TO_TWO',m,old['axes'],len(gates),len(pairs),row['pairs_tested'],row['status'],flush=True)
        if report['verified_candidates']:break
    report.update(status='three_state_two_cell_syndrome_join_finished',seconds=time.monotonic()-started,
        all_declared_state_subsets_tested=len(report['records'])==len(todo)and all(r['all_join_pairs_tested']for r in report['records']))
    validate_current_catalog();atomic_json(output,report)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--output',type=Path,required=True)
    p.add_argument('--full-span',action='store_true');a=p.parse_args();run(a.output.resolve(),a.full_span)
