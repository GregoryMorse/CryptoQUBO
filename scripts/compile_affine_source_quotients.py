"""Construct exact integer-affine leaf quotients, then polish small charts.

Every compiled point exists before coefficient solving. The finite basis
portfolio is bounded and deduplicated by the canonical arithmetic chart.
"""
from pathlib import Path
from itertools import combinations
import argparse,copy,hashlib,json,sys,time
import numpy as np
import sympy as sp
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT)not in sys.path:sys.path.insert(0,str(ROOT))
from compiler.affine_qubo_elimination import eliminate_integer_affine_coordinates
from sat_qubo.shared_inverse_leaf import verify_shared_leaf,metrics,inverse_leaf_fingerprint
from scripts.probe_small_NAE_merge_charts import canonical_chart,chart_key,solve_chart
from scripts.polish_streaming_fixed_leaf import atomic_json
from scripts.audit_partial_alias_candidate import gray_audit


def compile_quotient(parent,retained):
    audit=verify_shared_leaf(parent);n=parent['variables'];r=len(retained);m=parent['modulus']
    bits=((np.asarray(audit['all_zero_words'],dtype=np.int64)[:,None]>>np.arange(n))&1)
    Z=sp.Matrix(np.column_stack((np.ones(len(bits),dtype=np.int64),bits[:,retained])))
    rows=list(Z.T.rref()[1])
    if len(rows)!=r+1:return None
    U=Z[rows,:].inv()*sp.Matrix(bits[rows,:])
    if Z*U!=sp.Matrix(bits)or any(v.q!=1 for v in U):return None
    reconstruction=np.asarray(U.T,dtype=np.int64).tolist()
    compiled=eliminate_integer_affine_coordinates(parent['coefficients'],n,reconstruction,exact_multiplier=True)
    proposal=dict(modulus=m,source_variables=n,proposed_variables=r,
        source_fingerprint=inverse_leaf_fingerprint(parent),retained_source_coordinates=retained,
        construction_type='integer_affine_coordinate_elimination_with_nonnegative_root_penalty',
        mapped_source_zero_words=sorted({sum(int(b)<<i for i,b in enumerate(row))for row in bits[:,retained]}),
        semantic_pairs_preserved=audit['unit_pairs'],separator_constructed=True,
        old_source_zeros_preserved_bijectively=True)
    for side in('left','right'):
        weights=parent[side+'_weights']
        proposal[side+'_offset']=int(parent[side+'_offset']+sum(w*row[0]for w,row in zip(weights,reconstruction)))%m
        proposal[side+'_weights']=[int(sum(w*row[j+1]for w,row in zip(weights,reconstruction)))%m for j in range(r)]
    if any(not a and not b for a,b in zip(proposal['left_weights'],proposal['right_weights'])):return None
    leaf=dict(proposal,variables=r,target=1,auxiliary_bits=0,coefficients=compiled['coefficients'],
        source_variables=sum(bool(w)for s in('left','right')for w in proposal[s+'_weights']),
        interface='two_overlapping_linear_residue_decoders',legacy_disjoint_radix_entry=False,
        source_coordinate_proposal=copy.deepcopy(proposal),source_polynomial_restriction_claimed=False,
        global_minimality_proved=False,uniform_linear_recurrence_proved=False,
        affine_elimination_proof=compiled)
    leaf['verification']=verify_shared_leaf(leaf);leaf['metrics']=metrics(leaf)
    if leaf['verification']['all_zero_words']!=proposal['mapped_source_zero_words']:
        raise AssertionError('source zero-set bijection was not preserved by the constructive compiler')
    return proposal,leaf


def run(source,output,seconds=80):
    import gurobipy as gp
    if output.exists():raise ValueError('fresh immutable affine quotient campaign required')
    data=json.loads(source.read_bytes());started=time.monotonic();deadline=started+seconds;records=[];seen=set()
    with gp.Env(params={'OutputFlag':0,'ThreadLimit':1})as env:
        for row in data['records']:
            if row['status']!='integer_affine_elimination_ready':continue
            parent=row['source_parent'];n=parent['variables'];r=n-row['removable_coordinates']
            default=row['retained_source_coordinates']
            choices=[default]
            if n<=14:choices.extend(list(c)for c in combinations(range(n),r)if list(c)!=default)
            for retained in choices[:128]:
                if deadline-time.monotonic()<1:break
                point=compile_quotient(parent,retained)
                if point is None:continue
                proposal,raw=point
                if r>14:
                    raw['independent_scalar_audit']=gray_audit(raw)
                    records.append(dict(modulus=parent['modulus'],variables=r,status='solver_free_verified_large_affine_quotient',
                        candidate=raw,raw_constructor=raw,proposal=proposal,records=[]));break
                chart=canonical_chart(proposal);key=chart_key(chart)
                if key in seen:continue
                seen.add(key);polish=solve_chart(chart,env,deadline)
                if polish['candidate']is None:
                    if any(stage.get('exact_farkas')for stage in polish['records']):
                        raise AssertionError('exact negative contradicts an independently constructed feasible chart')
                    raw['independent_scalar_audit']=gray_audit(raw)
                    polish.update(candidate=raw,status='solver_free_certificate_retained_after_numeric_polish_failure')
                polish['raw_constructor']=raw;records.append(polish)
                atomic_json(output,dict(status='in_progress',records=records))
                print(parent['modulus'],n,r,'constructed maxQ',raw['metrics']['maxQ'],
                    'polished',polish['candidate']['metrics'],flush=True)
    atomic_json(output,dict(status='finite_integer_affine_source_quotient_campaign_complete',records=records,
        source_sha256=hashlib.sha256(source.read_bytes()).hexdigest(),seconds=time.monotonic()-started,
        all_integer_quotients_constructed_before_coefficient_solving=True,public_catalog_mutated=False,
        finite_time_bounded_basis_portfolio_NOT_exhaustive=True,uniform_linear_recurrence_proved=False))


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--source',type=Path,required=True);p.add_argument('--output',type=Path,required=True)
    p.add_argument('--seconds',type=float,default=80)
    a=p.parse_args();run(a.source,a.output,a.seconds)
