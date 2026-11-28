"""LP-first checks of coherent full-native representative sections.

For the new512 charts all ambiguous pairs flip the same three output bits.
Minimum/maximum word and Hamming weight realize their four context-free
local sections. These are candidate sections, not all ANY choices.
"""
from pathlib import Path
import argparse,hashlib,json,sys,time
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT)not in sys.path:sys.path.insert(0,str(ROOT))
from scripts.probe_native_energy_ANY import native_chart
from scripts.probe_window_ANY_frontier import select
from scripts.solve_active_native_chart import solve as feasibility,replay as replay_feasibility
from scripts.probe_small_NAE_merge_charts import solve_chart,chart_key
from scripts.polish_selected_coordinate_frontier import teacher_words_in_current_frame
from scripts.polish_streaming_fixed_leaf import atomic_json
from scripts.audit_partial_alias_candidate import gray_audit
from sat_qubo.shared_inverse_leaf import verify_shared_leaf,complement_shared_leaf,metrics


def sections(groups,variables=None,contextual_literals=False):
    policies=(('minimum_word',lambda w:(w,)),('maximum_word',lambda w:(-w,)),
        ('minimum_Hamming',lambda w:(w.bit_count(),w)),
        ('maximum_Hamming',lambda w:(-w.bit_count(),-w)))
    seen=set();result=[]
    for name,key in policies:
        care=sorted(min(map(int,g),key=key)for g in groups);identity=tuple(care)
        if identity in seen:continue
        seen.add(identity);result.append(dict(policy=name,care=care))
    ambiguous=[g for g in groups if len(g)>1]
    if contextual_literals and ambiguous and all(len(g)==2 for g in ambiguous):
        differences={int(g[0])^int(g[1])for g in ambiguous}
        if len(differences)==1:
            mask=next(iter(differences))
            if mask.bit_count()==3:
                axes=[i for i in range(variables)if mask>>i&1]
                for axis in axes:
                    for context in range(variables):
                        if context in axes:continue
                        for phase in(0,1):
                            care=[]
                            for g in groups:
                                available=[int(w)for w in g if len(g)==1 or((int(w)>>axis)&1)==(((int(w)>>context)&1)^phase)]
                                if len(available)!=1:raise AssertionError('context is not fixed within an ambiguity fiber')
                                care.append(available[0])
                            care=sorted(care);identity=tuple(care)
                            if identity in seen:continue
                            seen.add(identity);result.append(dict(policy=f'axis{axis}_equals_context{context}_xor{phase}',care=care))
    return result


def replay(report,source_loader=None):
    ref=report['source'];raw=source_loader(ref['path'])if source_loader else(ROOT/ref['path']).read_bytes()
    if hashlib.sha256(raw).hexdigest()!=ref['sha256']:raise ValueError('canonical section source changed')
    source=json.loads(raw);selected,inventory=select(source,len(report['selected_chart_records']))
    if selected!=report['selected_chart_records']or inventory!=report['source_chart_inventory']:raise ValueError('canonical source selection changed')
    chosen={r['source_record_index']for r in selected};seen=set();positive=negative=0;expected=set()
    for index in chosen:
        _,_,_,groups,_=native_chart(source['records'][index]['chart'])
        expected.update((index,s['policy'])for s in sections(groups,source['records'][index]['chart']['variables'],report.get('contextual_literals',False)))
    for row in report['records']:
        index=row['source_record_index'];name=row['policy'];identity=(index,name)
        if index not in chosen or identity in seen:raise ValueError('unknown or repeated canonical section')
        seen.add(identity);chart,_,_,groups,_=native_chart(source['records'][index]['chart'])
        care=next((s['care']for s in sections(groups,chart['variables'],report.get('contextual_literals',False))if s['policy']==name),None)
        if care is None:raise ValueError('canonical policy changed')
        chart['mapped_source_zero_words']=care
        if chart_key(chart)!=chart_key(row['chart'])or chart_key(chart)!=chart_key(row['feasibility']['chart']):raise ValueError('canonical face changed')
        proof=replay_feasibility(row['feasibility']);negative+=int(proof['exact_fixed_code_negative'])
        point=row.get('candidate')
        if point is not None:
            if row['feasibility']['candidate']is None:raise ValueError('canonical polish preceded feasibility')
            audit=verify_shared_leaf(point)
            if audit['all_zero_words']!=gray_audit(point)['all_zero_words']:raise ValueError('canonical integer oracles disagree')
            actual_care,_=teacher_words_in_current_frame(point,audit['all_zero_words'])
            mask=point.get('selected_complement_gauge_word',0)if point.get('cell_chart_is_before_complement')else 0
            if actual_care!=sorted(w^mask for w in care):raise ValueError('canonical zero face changed')
            actual=complement_shared_leaf(point,mask)if mask else point
            for field in('left_offset','right_offset','left_weights','right_weights'):
                a,b=actual[field],chart[field]
                if isinstance(b,(list,tuple)):a,b=list(a),list(b)
                if a!=b:raise ValueError('canonical decoder changed')
            positive+=1
    if seen!=expected:raise ValueError('terminal canonical scan omitted a coherent section')
    return dict(coherent_fixed_sections_replayed=len(seen),integer_positive_sections_replayed=positive,
        exact_fixed_section_negatives_replayed=negative,negative_scope_NOT_all_ANY=True)


def run(source,output,*,maximum=3,seconds=4,contextual_literals=False):
    import gurobipy as gp
    if output.exists()or not 1<=maximum<=4 or not .2<=seconds<=10:raise ValueError('fresh bounded canonical section scan required')
    raw=source.read_bytes();data=json.loads(raw);selected,inventory=select(data,maximum);records=[]
    with gp.Env(params={'OutputFlag':0,'ThreadLimit':1})as env:
        for item in selected:
            index=item['source_record_index'];base,_,_,groups,_=native_chart(data['records'][index]['chart'])
            for proposal in sections(groups,base['variables'],contextual_literals):
                chart=dict(base,mapped_source_zero_words=proposal['care'],
                    ancestral_source_zero_words_NOT_required=base['mapped_source_zero_words'],
                    representative_section_policy=proposal['policy'],
                    separator_required_zero_words_before_final_complement=proposal['care'])
                # This is a NEW face in the current literal decoder frame.
                for field in('selected_complement_gauge_word','cell_chart_is_before_complement'):
                    chart.pop(field,None)
                f=feasibility(chart,env,seconds=seconds)
                row=dict(source_record_index=index,policy=proposal['policy'],chart=chart,feasibility=f,candidate=None)
                if f['candidate']is not None:
                    row['polish']=solve_chart(chart,env,time.monotonic()+5,seed=f['candidate'],maxQ_seconds=3)
                    row['candidate']=row['polish']['candidate']
                records.append(row);atomic_json(output,dict(status='running',records=records))
                print(chart['modulus'],chart['variables'],index,proposal['policy'],f['status'],
                    None if row['candidate']is None else metrics(row['candidate']),flush=True)
    result=dict(format='cryptoqubo.canonical-native-sections.v1',status='finite_canonical_native_section_scan_complete',
        source=dict(path=source.resolve().relative_to(ROOT).as_posix(),sha256=hashlib.sha256(raw).hexdigest()),
        source_chart_inventory=inventory,selected_chart_records=selected,records=records,
        contextual_literals=bool(contextual_literals),
        verified_candidate_parent_portfolio=data.get('verified_candidate_parent_portfolio',[]),
        public_catalog_mutated=False,uniform_linear_recurrence_proved=False)
    result['independent_replay']=replay(result);atomic_json(output,result);return result


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--source',type=Path,required=True)
    p.add_argument('--output',type=Path,required=True);p.add_argument('--maximum',type=int,default=3)
    p.add_argument('--seconds',type=float,default=4);p.add_argument('--contextual-literals',action='store_true')
    a=p.parse_args();run(a.source,a.output,maximum=a.maximum,seconds=a.seconds,contextual_literals=a.contextual_literals)
