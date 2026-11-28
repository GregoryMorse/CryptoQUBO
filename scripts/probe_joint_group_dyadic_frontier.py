"""Recode small high-order subgroups of BOTH dyadic decoder ports.

Arithmetic compression is not QUBO compression. Every final chart must pass
unbounded LP, exact integer recovery and full native/scalar audits. A small
ANY follow-up permits alternative codewords, without an inherited zero face.
"""
from pathlib import Path
import argparse
import copy
from itertools import product
import json
import sys
import time
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT)not in sys.path:sys.path.insert(0,str(ROOT))
from compiler.joint_decoder_group_coordinates import bases,order,local_radices,project
from compiler.lazy_fixed_chart_lp import solve_chart
from compiler.lazy_any_chart import solve_chart as any_chart
from compiler.lazy_coefficient_polish import polish
from compiler.inverse_witness_groups import census
from scripts.arithmetic_polish_refresh_source import EXPECTED,validate_current_catalog
from scripts.admit_real_coordinate_gains import audit
from scripts.audit_mandatory_ANY_exclusions import scalar_groups
from scripts.audit_real_coordinate_conflicts import replay as scalar_conflict
from scripts.probe_small_NAE_merge_charts import canonical_medium_chart,chart_key
from scripts.polish_streaming_fixed_leaf import atomic_json
from sat_qubo.shared_inverse_leaf import compile_shared_inverse_leaf,inverse_leaf_fingerprint,metrics,shared_leaf_rank


def run(output):
    import gurobipy as gp
    validate_current_catalog()
    if output.exists():raise ValueError('fresh small joint-group dyadic experiment required')
    report=dict(status='joint_group_arithmetic_frontier_running',source_catalog_sha256=EXPECTED,
        parents=[],groups=[],proposals=[],records=[],ANY_records=[],verified_candidates=[],catalog_mutated=False,
        scope='Existingpure-cyclicrecodinggeneralizedtoBOTHports,current512/1024/2048parents. '
              'Localgrouporder<=256,exponent<=16,basisportfolio4,dyadicsplitdigits. '
              'FinalQUBOisNEWseparator,notsubstitutedsourceenergy. FiniteportfolioNOTglobalminimality.')
    started=time.monotonic();deadline=started+220;pool={};best={}
    for m in(512,1024,2048):
        parent=compile_shared_inverse_leaf(m);parent['verification'],parent['independent_scalar_audit']=audit(parent)
        best[m]=parent;seed={k:copy.deepcopy(parent[k])for k in('modulus','target','variables','auxiliary_bits',
            'left_offset','right_offset','left_weights','right_weights')}
        seed.update(arithmetic_only_NOT_a_QUBO=True,mapped_source_zero_words=parent['verification']['all_zero_words'])
        report['parents'].append(dict(modulus=m,parent=parent,fingerprint=inverse_leaf_fingerprint(parent)))
        for quantum in(4,8,16):
            divisor=m//quantum
            axes=[i for i,(L,R)in enumerate(zip(seed['left_weights'],seed['right_weights']))if L%divisor==R%divisor==0 and(L or R)]
            if not 2<=len(axes)<=14:continue
            H,found=bases([(seed['left_weights'][i],seed['right_weights'][i])for i in axes],m,maximum=4)
            report['groups'].append(dict(modulus=m,quantum=quantum,source_axes=axes,group_order=len(H),
                minimum_group_bits=(len(H)-1).bit_length(),source_group_ports=len(axes)))
            for bi,generators in enumerate(found):
                codes=[local_radices(order(g,m))for g in generators]
                for choices in product(*codes):
                    for base in((0,0),generators[0]):
                        proposal=project(seed,axes,generators,[list(c)for c in choices],base)
                        if proposal is None or proposal['proposed_variables']>17:continue
                        chart=canonical_medium_chart(proposal);key=chart_key(chart)
                        if key not in pool:pool[key]=dict(proposal=proposal,chart_id=key,chart=chart,
                            quantum=quantum,basis_index=bi,parent_fingerprint=inverse_leaf_fingerprint(parent))
    report['proposals']=list(pool.values())
    queues={}
    for item in pool.values():queues.setdefault((item['chart']['modulus'],item['chart']['variables']),[]).append(item)
    selected=[]
    for q in queues.values():
        q.sort(key=lambda i:(i['basis_index'],i['quantum'],i['chart_id']))
        selected.extend(q[:6])
    selected.sort(key=lambda i:(i['chart']['variables'],i['chart']['modulus'],i['chart_id']))
    report['selected_charts']=[i['chart_id']for i in selected];atomic_json(output,report)
    print('JOINT_GROUP_CHARTS',len(pool),len(selected),[(key,len(q))for key,q in sorted(queues.items())],flush=True)
    def retain(point,kind):
        point['verification'],point['independent_scalar_audit']=audit(point);m=point['modulus']
        if shared_leaf_rank(point)<shared_leaf_rank(best[m]):
            path=output.parent/f'private{m}_{len(report["verified_candidates"])}.json';atomic_json(path,point)
            report['verified_candidates'].append(dict(path=path.relative_to(ROOT).as_posix(),modulus=m,
                variables=point['variables'],metrics=metrics(point),fingerprint=inverse_leaf_fingerprint(point),
                kind=kind,independent_admission_STILL_required=True));best[m]=point
    with gp.Env(params={'OutputFlag':0,'ThreadLimit':1})as env:
        for item in selected:
            if deadline-time.monotonic()<80:break
            chart=copy.deepcopy(item['chart']);chart['group_coordinate_native_parent_fingerprint']=item['parent_fingerprint']
            result=solve_chart(chart,env,seconds=2,exact_vertex=True,active_row_limit=16384)
            row=dict(chart_id=item['chart_id'],modulus=chart['modulus'],variables=chart['variables'],result=result)
            report['records'].append(row)
            if result['candidate']is not None:
                refined=polish(result['candidate'],env,seconds=7);row['polish']=refined;retain(refined['candidate'],'fixed_section')
            if len(report['records'])%6==0 or result['candidate']is not None:atomic_json(output,report)
        # Follow one minimum-width and one wider chart per modulus; prefer
        # genuinely different source group quantums over repeated sections.
        follow=[]
        for m in(512,1024,2048):
            options=[r for r in report['records']if r['modulus']==m and r['result']['candidate']is None]
            if not options:continue
            options.sort(key=lambda r:(r['variables'],r['chart_id']))
            follow.append(options[0])
            if options[-1]['chart_id']!=options[0]['chart_id']:follow.append(options[-1])
        for prior in follow:
            remaining=deadline-time.monotonic()
            if remaining<1:break
            chart=prior['result']['chart'];groups=census(chart);scalar=scalar_groups(chart)
            if scalar['groups']!=groups['groups']:raise ValueError('joint-group native census oracles disagree')
            if groups['valid_native_words']>4096:continue
            proof=prior['result']['exact_farkas'];proofs=[proof]if proof is not None else []
            result=any_chart(chart,env,seconds=min(10,remaining),seed_proofs=proofs,exact_vertex=True,
                active_row_limit=16384,max_iterations=256)
            row=dict(chart_id=prior['chart_id'],modulus=prior['modulus'],variables=prior['variables'],result=result,
                independent_scalar_assignments=scalar['assignments'],scalar_conflict_audits=[
                    scalar_conflict(dict(chart=chart,care_words=c['proof']['zero_rows'],exact_farkas=c['proof']))
                    for c in result['learned_conflicts']])
            report['ANY_records'].append(row)
            if result['candidate']is not None:retain(result['candidate'],'ANY_section')
            atomic_json(output,report)
            print('JOINT_GROUP_ANY',prior['modulus'],prior['variables'],result['status'],flush=True)
    report.update(status='joint_group_private_gains_NEED_admission'if report['verified_candidates']else
        'joint_group_finite_portfolio_no_verified_gain',seconds=time.monotonic()-started,
        tested_charts=len(report['records']),declared_charts=len(selected),all_selected_charts_tested=len(report['records'])==len(selected))
    validate_current_catalog();atomic_json(output,report)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--output',type=Path,required=True)
    run(p.parse_args().output.resolve())
