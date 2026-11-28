"""Bounded full-native ANY continuation after fixed-teacher window failures."""
from pathlib import Path
import argparse,hashlib,json,sys,time
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT)not in sys.path:sys.path.insert(0,str(ROOT))
from compiler.affine_decoder_equivalence import decoder_geometry_key
from scripts.probe_small_chart_cube_sat_lp import run as run_ANY,replay as replay_ANY
from scripts.probe_small_NAE_merge_charts import solve_chart
from scripts.polish_selected_coordinate_frontier import teacher_words_in_current_frame
from scripts.polish_streaming_fixed_leaf import atomic_json
from scripts.audit_partial_alias_candidate import gray_audit
from sat_qubo.shared_inverse_leaf import verify_shared_leaf,complement_shared_leaf


def select(source,maximum):
    rows=source['records'];seen=set();inventory=[];bits_cache={}
    for index,row in enumerate(rows):
        if row.get('question_status')=='previous_exact_negative_equivalent_question':continue
        if (row.get('mandatory_audit')or{}).get('proof')is not None:continue
        chart=row['chart'];key=decoder_geometry_key(chart)
        if key in seen:continue
        seen.add(key);n=chart['variables'];p=chart['modulus']
        if n not in bits_cache:bits_cache[n]=(np.arange(1<<n,dtype=np.int64)[:,None]>>np.arange(n))&1
        B=bits_cache[n];X=(chart['left_offset']+B@np.asarray(chart['left_weights']))%p
        Y=(chart['right_offset']+B@np.asarray(chart['right_weights']))%p;valid=X*Y%p==1
        groups=np.bincount(X[valid],minlength=p);positive=groups[groups!=0]
        count=int(valid.sum())
        if not 0<count<=2048:continue
        inventory.append(dict(source_record_index=index,geometry_key=key,variables=n,
            valid_words=count,singleton_units=int(np.count_nonzero(positive==1)),
            shared_decoder_ports=sum(bool(a and b)for a,b in zip(chart['left_weights'],chart['right_weights']))))
    ranked=sorted(inventory,key=lambda r:(r['variables'],r['singleton_units'],r['shared_decoder_ports'],-r['valid_words'],r['source_record_index']))
    return ranked[:maximum],inventory


def replay(report,source_loader=None):
    ref=report['source'];raw=source_loader(ref['path'])if source_loader else(ROOT/ref['path']).read_bytes()
    if hashlib.sha256(raw).hexdigest()!=ref['sha256']:raise ValueError('ANY window source changed')
    data=json.loads(raw);selected,inventory=select(data,len(report['selected_chart_records']))
    if selected!=report['selected_chart_records']or inventory!=report['source_chart_inventory']:
        raise ValueError('ANY window selection changed')
    chosen={r['source_record_index']for r in selected};seen=set();positives=negatives=0
    for row in report['records']:
        index=row['source_record_index']
        if index not in chosen or index in seen:raise ValueError('unknown or repeated ANY window')
        seen.add(index);chart=data['records'][index]['chart'];child=row['ANY_result']
        for stored in (row['chart'],child['chart']):
            for field in ('modulus','target','variables','left_offset','right_offset',
                          'left_weights','right_weights','mapped_source_zero_words'):
                # A published leaf need not retain a fixed teacher section.
                # ANY has no such requirement; compare the optional provenance
                # only when present, not by inventing a new fixed zero face.
                actual,wanted=stored.get(field),chart.get(field)
                if isinstance(wanted,(list,tuple)):actual,wanted=list(actual),list(wanted)
                if actual!=wanted:raise ValueError('ANY window chart provenance changed')
        proof=replay_ANY(child);negatives+=int(proof['scoped_negative_verified'])
        point=row.get('candidate')
        if point is not None:
            seed=child['candidate']
            if seed is None:raise ValueError('ANY polish has no integer-feasible seed')
            audit=verify_shared_leaf(point)
            if audit['all_zero_words']!=gray_audit(point)['all_zero_words']:raise ValueError('ANY window integer oracles disagree')
            care,_=teacher_words_in_current_frame(point,audit['all_zero_words'])
            mask=point.get('selected_complement_gauge_word',0)if point.get('cell_chart_is_before_complement')else 0
            if care!=sorted(w^mask for w in seed['mapped_source_zero_words']):raise ValueError('ANY window selected face changed')
            unflipped=complement_shared_leaf(point,mask)if mask else point
            for field in ('left_offset','right_offset','left_weights','right_weights'):
                actual,wanted=unflipped[field],seed[field]
                if isinstance(wanted,(list,tuple)):actual,wanted=list(actual),list(wanted)
                if actual!=wanted:raise ValueError('ANY window polished decoder changed')
            positives+=1
    if seen!=chosen:raise ValueError('terminal ANY continuation omitted a selected chart')
    return dict(full_native_ANY_charts_replayed=len(seen),integer_ANY_positives_replayed=positives,
        exact_ANY_negatives_replayed=negatives,all_valid_representatives_available=True)


def run(source,output,*,maximum=3,seconds=40):
    import gurobipy as gp
    if output.exists()or not 1<=maximum<=4 or not 1<=seconds<=90:raise ValueError('fresh finite ANY continuation required')
    raw=source.read_bytes();data=json.loads(raw);selected,inventory=select(data,maximum);records=[];started=time.monotonic()
    for item in selected:
        index=item['source_record_index'];child=output.with_name(output.stem+f'_ANY_{index}.json')
        result=run_ANY(data['records'][index]['chart'],child,seconds=seconds,maximum_lps=250)
        row=dict(item,chart=result['chart'],ANY_result=result,candidate=result['candidate'])
        if row['candidate']is not None:
            seed=row['candidate']
            with gp.Env(params={'OutputFlag':0,'ThreadLimit':1})as env:
                row['polish_after_integer_feasibility']=solve_chart(seed,env,time.monotonic()+8,seed=seed,
                    maxQ_seconds=5,secondary=False)
            row['candidate']=row['polish_after_integer_feasibility']['candidate']
        records.append(row)
        atomic_json(output,dict(status='running',records=records))
    result=dict(format='cryptoqubo.full-native-ANY-window-continuation.v1',
        status='finite_full_native_ANY_window_continuation_complete',records=records,
        source=dict(path=source.resolve().relative_to(ROOT).as_posix(),sha256=hashlib.sha256(raw).hexdigest()),
        source_chart_inventory=inventory,selected_chart_records=selected,
        verified_candidate_parent_portfolio=data.get('verified_candidate_parent_portfolio',[]),
        fixed_source_zero_face_NOT_required=True,public_catalog_mutated=False,
        uniform_linear_recurrence_proved=False,seconds=time.monotonic()-started)
    result['independent_replay']=replay(result);atomic_json(output,result);return result


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--source',type=Path,required=True)
    p.add_argument('--output',type=Path,required=True);p.add_argument('--maximum',type=int,default=3)
    p.add_argument('--seconds',type=float,default=40);a=p.parse_args();run(a.source,a.output,maximum=a.maximum,seconds=a.seconds)
