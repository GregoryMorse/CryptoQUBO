"""Solver-free joint-root pullbacks, ranked before bounded exact domain audits.

All accepted states remain exposed radix coordinates. Search all four output
complement gauges algebraically; one finite integer-domain ratio per chart
suffices for every gauge. No coefficient solver, native-state projection or
uniform width claim. Only fully audited useful points receive physical export.
"""
from pathlib import Path
import argparse,hashlib,json,sys,time
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:sys.path.insert(0,str(ROOT))
from sat_qubo.integer_qubo_rechart import unimodular_pair_pullback_parts,permute_qubo_coordinates,boolean_coordinate_gauge,optimal_integer_domain_weight
from scripts.polish_promoted_carry_core import copy_objective_shift
from scripts.compile_conditional_promoted_carry import exact_parent_ratio
from scripts.polish_streaming_fixed_leaf import atomic_json
from scripts.search_routed_copy_inverse_leaf import HalfCubeOracle
from scripts.polish_projected_six_star_core import export_audited_core
from scripts.verify_collective_release_rechart import verify_record
from scripts.audit_joint_collective_incumbent import prefix_coverage


def gauge_case(case,mask):
    m=case['modulus'];word=sum(v<<i for i,v in enumerate(mask));answer=dict(case)
    for side in ('left','right'):
        w=case[side+'_weights'];answer[side+'_offset']=(case[side+'_offset']+sum(v*b for v,b in zip(w,mask)))%m
        answer[side+'_weights']=tuple(v*(1-2*b)%m for v,b in zip(w,mask))
    answer['selected']=tuple(sorted(w^word for w in case['selected']));return answer


def gauged_derivation(record,mask):
    d=dict(record['derivations'][0]);axes=d['kept_old_axes'];forms=[]
    for axis,(c,row) in zip(d['pivots'],d['forms']):
        forms.append((1-c,tuple(-v for v in row)) if mask[axes.index(axis)] else (c,tuple(row)))
    d['forms']=tuple(forms);return d


def parts(source_q,record):
    d=record['derivations'][0]
    if d['retired_axes']:raise ValueError('no native state projection permitted')
    bare,domains,proof=unimodular_pair_pullback_parts(source_q,d['pivots'],d['forms'])
    order=d['kept_old_axes'];bare=permute_qubo_coordinates(bare,order)
    domain=permute_qubo_coordinates(tuple(sum(v) for v in zip(*domains)),order)
    axes=tuple(order.index(i) for i in d['pivots']);options=[]
    for bits in range(4):
        mask=tuple(int(i in axes and bits>>axes.index(i)&1) for i in range(len(order)))
        b=boolean_coordinate_gauge(bare,mask);D=boolean_coordinate_gauge(domain,mask)
        case=gauge_case(record['case'],mask);shift=tuple(map(int,copy_objective_shift(case)))
        moving=tuple(a+s for a,s in zip(b,shift))
        _,_,optimistic=optimal_integer_domain_weight(moving,D,0)
        feasible,weight,line=optimal_integer_domain_weight(moving,D,proof['analytic_common_domain_weight'])
        options.append(dict(mask=mask,bare=b,domain=D,case=case,shift=shift,
            optimistic_line_norm=optimistic['exact_optimal_norm'],safe_line_norm=max(2,max(map(abs,feasible))),safe_weight=weight))
    return bare,domain,proof,options


def rank(source,reference,output,*,maximum_cases=16):
    started=time.monotonic();data=json.loads(source.read_text());frozen=json.loads(reference.read_text())
    q=tuple(frozen['core_coefficients']);base=data['source_case']
    leaf=frozen['shared_leaf'];n=base['width']
    audit=frozen['native_audit'] if 'native_audit' in frozen else frozen['core_audit']
    if (tuple(base['selected'])!=tuple(audit['all_zero_words']) or
            any(tuple(base[s+'_weights'])!=tuple(leaf[s+'_weights'][:n]) or base[s+'_offset']!=leaf[s+'_offset'] for s in ('left','right'))):
        raise ValueError('decoder census differs from the frozen positive source')
    if len(data['cases'])!=data['permutation_distinct_compact_charts']:raise ValueError('materialize the entire finite decoder census before ranking')
    rows=[];hist={}
    for index,record in enumerate(data['cases']):
        bare,D,proof,options=parts(q,record)
        lower=min(max(2,r['optimistic_line_norm']) for r in options);safe=min(r['safe_line_norm'] for r in options)
        hist[lower]=hist.get(lower,0)+1
        rows.append((record['target_counted_variables'],lower,safe,index))
    rows.sort();chosen=rows[:maximum_cases]
    report=dict(format='cryptoqubo.joint-root-port-rank.v1',status='all_materialized_charts_algebraically_ranked',
        source=source.as_posix(),source_sha256=hashlib.sha256(source.read_bytes()).hexdigest(),
        reference=reference.as_posix(),reference_sha256=hashlib.sha256(reference.read_bytes()).hexdigest(),
        source_face_sha256=data['source_face_sha256'],ranked_charts=len(rows),four_gauges_per_chart=True,
        optimistic_coefficient_line_norm_histogram=hist,ranking=rows,chosen_source_indices=[r[-1] for r in chosen],
        coefficient_solver_used=False,public_catalog_mutated=False,uniform_compiler_proved=False,seconds=time.monotonic()-started)
    atomic_json(output,report);print(dict(charts=len(rows),histogram=hist,chosen=chosen,seconds=report['seconds']),flush=True);return report


def audit(source,reference,ranking,output,*,rank_index=0,maximum_export_maxQ=27):
    started=time.monotonic();data=json.loads(source.read_text());frozen=json.loads(reference.read_text());ranked=json.loads(ranking.read_text())
    if (ranked['source_sha256']!=hashlib.sha256(source.read_bytes()).hexdigest() or
            ranked['reference_sha256']!=hashlib.sha256(reference.read_bytes()).hexdigest()):raise ValueError('different ranked source')
    index=ranked['chosen_source_indices'][rank_index];record=data['cases'][index];base=data['source_case']
    q=tuple(frozen['core_coefficients']);bare,D,proof,options=parts(q,record)
    check=verify_record(base,record['derivations'][0]['forms'],record)
    ratio=exact_parent_ratio(D,bare,record['case']['width']);minimum=ratio['smallest_positive_integer_parent_multiplier']
    candidates=[]
    for option in options:
        moving=tuple(a+s for a,s in zip(option['bare'],option['shift']))
        answer,weight,line=optimal_integer_domain_weight(moving,option['domain'],minimum)
        core=tuple(a-s for a,s in zip(answer,option['shift']))
        score=(max(2,max(map(abs,answer))),sum(map(bool,answer)),sum(map(abs,answer)))
        candidates.append((score,weight,line,core,option))
    score,weight,line,core,option=min(candidates,key=lambda r:(r[0],r[1],r[4]['mask']))
    case=option['case'];child=dict(record,case=case,derivations=[gauged_derivation(record,option['mask'])])
    check=verify_record(base,child['derivations'][0]['forms'],child)
    report=dict(format='cryptoqubo.joint-root-port-audit.v1',status='exact_domain_line_repair_NOT_catalog_quality',
        source_sha256=ranked['source_sha256'],reference_sha256=ranked['reference_sha256'],source_face_sha256=data['source_face_sha256'],
        source_case=base,record=child,source_index=index,rank_index=rank_index,algebraic_transfer=proof,
        exact_domain_ratio=ratio,exact_domain_weight=minimum,chosen_domain_weight=weight,gauge_mask=option['mask'],
        COPY_moving_score=score,coefficient_line_polish=line,core_coefficients=core,decoder_identity_replay=check,
        source_core_coefficients=q,coefficient_solver_used=False,public_catalog_mutated=False,uniform_compiler_proved=False)
    if not 2<=maximum_export_maxQ<=10000:raise ValueError('finite constructive export envelope required')
    if score[0]<=maximum_export_maxQ:
        bad,audit=HalfCubeOracle(case).scan(core,exact=True)
        if bad or audit['status']!='verified' or set(audit['all_zero_words'])!=set(case['selected']):raise ValueError('full native integer cube or exact zero set failed')
        coverage=prefix_coverage(case,audit['all_zero_words'])
        if coverage['missing']:raise ValueError('complete inverse-prefix coverage failed')
        leaf,physical=export_audited_core(case,core,audit)
        report.update(status='complete_integer_joint_root_leaf_REQUIRES_independent_replay',integer_audit=audit,
            prefix_coverage=coverage,shared_leaf=leaf,disjoint_leaf=physical,
            actual_score=(physical['max_abs_coefficient'],sum(map(bool,physical['coefficients'])),sum(map(abs,physical['coefficients']))))
    report['seconds']=time.monotonic()-started;atomic_json(output,report)
    print(dict(index=index,status=report['status'],moving_score=score,actual=report.get('actual_score'),seconds=report['seconds']),flush=True);return report


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for name in ('source','reference','output'):p.add_argument('--'+name,type=Path,required=True)
    p.add_argument('--ranking',type=Path);p.add_argument('--rank-index',type=int,default=0);p.add_argument('--maximum-cases',type=int,default=16)
    p.add_argument('--maximum-export-maxq',type=int,default=27)
    a=p.parse_args()
    if a.ranking is None:rank(a.source,a.reference,a.output,maximum_cases=a.maximum_cases)
    else:audit(a.source,a.reference,a.ranking,a.output,rank_index=a.rank_index,maximum_export_maxQ=a.maximum_export_maxq)
