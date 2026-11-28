"""Source-pinned odd-half integer geometry, then exact low-fixed height fit."""
from pathlib import Path
import argparse
import copy
import json
import sys
import time
import xml.etree.ElementTree as ET
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT)not in sys.path:sys.path.insert(0,str(ROOT))
from compiler.bridge_odd_half_geometry import solve as geometry_solve,check,subset_cnf as geometry_cnf
from compiler.bridge_minor_range import solve as height_solve,subset_cnf as height_cnf
from compiler.bridge_count_band import verify_centered_form
from compiler.integer_count_range import prepare
from compiler.gapped_count_geometry import subset_cnf as q2_cnf
from compiler.zero_chart_dyadic_lift import chart
from scripts.scan_non_dyadic_count_packets import propose
from scripts.certify_affine_root_enumeration import replay_rup
from scripts.derive_dyadic_quadratic_gate_lift import BinarySpan
from scripts.mine_conditioned_facet_carry_coordinates import bit_column
from scripts.polish_streaming_fixed_leaf import atomic_json
from scripts.publish_signed_trit_circuit_gain import sha
from sat_qubo.shared_inverse_leaf import (SHARED_CATALOG,compile_shared_inverse_leaf,
    verify_shared_leaf_certificate,inverse_leaf_fingerprint)


def run(output,modulus):
    if(output.exists()or modulus not in(16384,32768)
       or sha(SHARED_CATALOG)!='d9d876093f39b856e520ebd5c5416789ce2351b942a23b83a45e12defbfcd796'):
        raise ValueError('fresh source-pinned odd-half frontier query required')
    suites=list(ET.parse(output.parent/'controls.xml').getroot().iter('testsuite'))
    if(sum(int(s.get('tests',0))for s in suites)<22
       or any(int(s.get(k,0))for s in suites for k in('errors','failures','skipped'))):
        raise ValueError('all22 exact controls must pass before the frontier search')
    started=time.monotonic();leaf=compile_shared_inverse_leaf(modulus);payload=leaf['affine_port_lift']
    parent=copy.deepcopy(payload['parent']);parent['verification']=verify_shared_leaf_certificate(parent)
    zeros,columns,_=chart(parent);words=np.asarray(zeros,dtype=np.uint64);n=parent['variables']
    B=((words[:,None]>>np.arange(n,dtype=np.uint64))&1).astype(np.int64)
    A=np.column_stack((np.ones(len(B),dtype=np.int64),B))
    values=[A@np.asarray(f,dtype=np.int64)for f in payload['forms']]
    if any(np.any((v<0)|(v>3))for v in values):raise ValueError('source old count range changed')
    old=np.column_stack([v//2 for v in values])
    rank=BinarySpan(((1<<len(B))-1,*columns,*(bit_column(old[:,j])for j in range(old.shape[1]))))
    if len(rank.basis)!=A.shape[1]+old.shape[1]:raise ValueError('old-state XORs must all be nonaffine')
    problem=prepare(B)
    if problem['denominator']!=1:raise ValueError('constant-low exclusion requires a unimodular care chart')
    source=ROOT/'research_results/compact_campaign_20261001'/('round2096/geometry.json'if modulus==32768 else'round2102/geometry16384.json')
    saved=json.loads(source.read_bytes())
    if(saved['source_catalog_sha256']!=sha(SHARED_CATALOG)
       or saved['source_fingerprint']!=inverse_leaf_fingerprint(leaf)
       or saved['parent_fingerprint']!=inverse_leaf_fingerprint(parent)):
        raise ValueError('constant-even pruning requires this exact parent q2 exclusion')
    case=next(c for c in saved['cases']if c['gap']==2)
    if len(case['attempts'])!=1:raise ValueError('direct q2 proof without hidden exclusions required')
    q2=case['attempts'][0]['geometry']
    if q2['status']!='exact_THIS_gap_ANY2plus_one_root_geometry_excluded':raise ValueError('exact q2 geometry proof required')
    clauses,variables=q2_cnf(problem,old,2,q2['encoded_row_indices_in_order'])
    if len(clauses)!=q2['CNF_clauses']or variables!=q2['CNF_variables']:raise ValueError('q2 proof source CNF changed')
    checked_q2=replay_rup(clauses,q2['proof_lines'],variables)
    index={int(w):i for i,w in enumerate(words)}
    comp=np.asarray([index[int(w)^((1<<n)-1)]for w in words],dtype=np.int64)
    seed=list(dict.fromkeys([*problem['minor_rows'],*(int(comp[i])for i in problem['minor_rows'])]))
    report=dict(status='odd_half_frontier_running',modulus=modulus,source_catalog_sha256=sha(SHARED_CATALOG),
        source_fingerprint=inverse_leaf_fingerprint(leaf),parent_fingerprint=inverse_leaf_fingerprint(parent),
        complete_parent_rows=len(B),old_states=old.shape[1],all_affine_and_old_columns_independent=True,
        unimodular_minor_denominator=1,constant_low_pruning_q2_source=str(source.relative_to(ROOT)),
        constant_low_pruning_source_sha256=sha(source),fresh_constant_even_q2_RUP=checked_q2,
        constant_odd_reason='S=2T+1 with integer-affineT;bridge output is Tmod2,which is affine;contradicts old-state independence.',
        constant_even_reason='S=2T with integer-affine0..3T;bridge output is upperbit(T) up to affine parity;excluded by this exact q2 geometry proof.',
        physical_low_nonconstant_restriction_is_source_justified=True,attempts=[],height_nogoods=[],proposal=None,
        coefficient_cap_imposed=False,catalog_mutated=False,uniform_linear_compiler_proved=False)
    atomic_json(output,report)
    search_started=time.monotonic();deadline=search_started+120
    excluded=[]
    for attempt in range(8):
        left=deadline-time.monotonic()
        if left<.3:report['status']='odd_half_frontier_wall_budget_NOT_infeasibility';break
        geometry=geometry_solve(B,old,seconds=min(60,left),initial_rows=seed,
                                require_nonconstant=True,excluded_low_subsets=excluded)
        record=dict(geometry=geometry,height=None)
        report['attempts'].append(record)
        atomic_json(output,report)
        if geometry.get('independent_RUP'):
            clauses,variables=geometry_cnf(B,old,geometry['encoded_row_indices_in_order'],
                require_nonconstant=True,excluded_low_subsets=excluded)
            if len(clauses)!=geometry['CNF_clauses']or variables!=geometry['CNF_variables']:
                raise ValueError('odd-half proof CNF did not independently reconstruct')
            record['fresh_geometry_RUP']=replay_rup(clauses,geometry['proof_lines'],variables)
            report['status']='exact_THIS_parent_centered_bridge_integer_family_excluded'
            report['scope']='ANY3+ supplied old states,ANYphysicalaffinephase,ANYinteger-affine centered0..6 bridge count on THIS fixed parent only. Constant-low cases independently excluded;every explicit height nogood has a fresh all-phase proof. Not arbitrarytwo-output QUBOs,otherparents,noncenteredroots,orallwidths.'
            break
        if geometry['low_parity']is None:
            report['status']=geometry['status'];break
        low,selected=geometry['low_parity'],geometry['selected']
        if not check(B,old,low,geometry['phase'],selected)[0]:raise ValueError('odd-half witness failed full-care replay')
        left=deadline-time.monotonic()
        if left<.3:report['status']='geometry_verified_height_not_run_budget_NOT_a_leaf';break
        height_options=dict(old=old,encoding='binary',fixed_parity=low,fixed_selected=selected)
        fit=height_solve(problem,seconds=min(20,left),initial_rows=geometry['encoded_row_indices_in_order'][:96],**height_options)
        record['height']=fit
        if fit['form']is not None:
            target=(old[:,selected].sum(axis=1)+A@np.asarray(fit['phase'],dtype=np.int64))%2
            if not verify_centered_form(B,target,fit['form']):raise ValueError('height failed full-care integer check')
            report['proposal']=propose(parent,payload,selected,fit['form'],(2,3),fit['phase'],words)
            report['status']='verified_odd_half_bridge_prototype_NEEDS_NEW_ambiguous_certificate'
            break
        if fit.get('independent_RUP'):
            clauses,variables=height_cnf(problem,fit['encoded_row_indices_in_order'],**height_options)
            if len(clauses)!=fit['CNF_clauses']or variables!=fit['CNF_variables']:
                raise ValueError('fixed-low height proof CNF did not independently reconstruct')
            replay=replay_rup(clauses,fit['proof_lines'],variables)
            report['height_nogoods'].append(dict(low_parity=low,selected=selected,fresh_all_phase_height_RUP=replay,
                source_attempt=attempt,meaning='No centeredbridgecount atTHISlow/selected,regardlessactualoutputphase;geometryfwasNOTfixed.'))
            excluded.append(dict(low_parity=low,selected=selected))
            # All previously encoded geometry rows are still true constraints;
            # reuse them when adding the independently proved height nogood.
            seed=list(geometry['encoded_row_indices_in_order'])
            atomic_json(output,report)
            continue
        report['status']='odd_half_geometry_verified_height_unresolved_NOT_leaf_or_infeasibility'
        break
    else:report['status']='odd_half_attempt_guard_NOT_infeasibility'
    report.update(seconds=time.monotonic()-started,search_seconds=time.monotonic()-search_started)
    atomic_json(output,report)
    print('ODD_HALF_FRONTIER',modulus,report['status'],'attempts',len(report['attempts']),
          'height_nogoods',len(report['height_nogoods']),'seconds',report['seconds'],flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--modulus',type=int,required=True)
    p.add_argument('--output',type=Path,required=True);a=p.parse_args();run(a.output.resolve(),a.modulus)
