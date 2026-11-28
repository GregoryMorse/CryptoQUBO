"""Exact finite-inventory closure with explicit decoder gauge witnesses.

The statement is ONLY about the retained arithmetic decoder inventory,
not all radices or coordinate functions. Every raw readout is mapped by a
checked cube bijection and modular-unit port transform to a question with
an exact mandatory-zero or full-native ANY refutation. Coefficients are
unrestricted; NOT gauges need not preserve a bounded raw coefficient cap.
"""
from pathlib import Path
import argparse, hashlib, json, sys
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT)not in sys.path:sys.path.insert(0,str(ROOT))
from compiler.affine_decoder_equivalence import canonical_decoder_witness,apply_decoder_transform
from scripts.screen_complete_window_inventory import replay as replay_screen,previous_negatives
from scripts.polish_streaming_fixed_leaf import atomic_json


def read(path,source_loader=None):
    return source_loader(path)if source_loader else(ROOT/path).read_bytes()


def inputs(screen_path,negative_paths,source_loader=None):
    raw=read(screen_path,source_loader);screen=json.loads(raw);checked=replay_screen(screen,source_loader)
    if not checked['complete_within_retained_inventory']:raise ValueError('partial screen cannot close inventory')
    source=json.loads(read(screen['source']['path'],source_loader))
    anchors,refs=previous_negatives([Path(p)for p in dict.fromkeys(
        [*screen['previous_negative_sources'],*negative_paths])],source_loader)
    return screen,source,anchors,refs,checked,hashlib.sha256(raw).hexdigest()


def anchor_chart(anchor,source_loader=None):
    data=json.loads(read(anchor['path'],source_loader));row=data['records'][anchor['record_index']]
    return(row.get('native_result')or row.get('ANY_result'))['chart']


def replay(report,source_loader=None):
    screen,source,anchors,refs,checked,digest=inputs(report['screen']['path'],report['additional_negative_sources'],source_loader)
    if digest!=report['screen']['sha256']or refs!=report['verified_negative_sources']:
        raise ValueError('closure sources changed')
    questions=screen['question_inventory'];rows=screen['records'];raw_inventory=source['window_inventory']
    if len(report['questions'])!=len(questions)or len(report['raw_readouts'])!=len(raw_inventory):
        raise ValueError('closure omitted a retained question or readout')
    targets=[];mandatory=native=0
    for index,(question,row,proof)in enumerate(zip(questions,rows,report['questions'])):
        if proof['question_index']!=index:raise ValueError('closure question order changed')
        target=apply_decoder_transform(question['chart'],proof['representative_gauge'])
        if target!=proof['representative_gauge']['canonical_geometry']:raise ValueError('question gauge changed')
        targets.append(target)
        if(row.get('mandatory_audit')or{}).get('proof')is not None:
            if proof['exclusion_kind']!='replayed_mandatory_zero_refutation':raise ValueError('mandatory proof kind changed')
            mandatory+=1
        else:
            anchor=anchors.get(question['geometry_key'])
            if(anchor is None or proof['exclusion_kind']!='replayed_native_ANY_refutation'or
               proof['negative_anchor']!=anchor):raise ValueError('unresolved question cannot be closed')
            if apply_decoder_transform(anchor_chart(anchor,source_loader),proof['negative_anchor_gauge'])!=target:
                raise ValueError('negative decoder not explicitly gauge-equivalent')
            native+=1
    owners={raw_index:i for i,q in enumerate(questions)for raw_index in q['equivalent_inventory_indices']}
    for index,(item,proof)in enumerate(zip(raw_inventory,report['raw_readouts'])):
        if proof['inventory_index']!=index or proof['question_index']!=owners[index]:
            raise ValueError('raw readout ownership changed')
        if apply_decoder_transform(item['chart'],proof['gauge'])!=targets[owners[index]]:
            raise ValueError('raw readout not explicitly equivalent to refuted question')
    return dict(retained_readouts_exactly_excluded=len(raw_inventory),unique_questions_exactly_excluded=len(questions),
                mandatory_refuted_questions=mandatory,native_ANY_refuted_questions=native,
                every_raw_readout_has_exact_cube_and_port_gauge=True,
                arbitrary_radix_or_coordinate_exhaustion_NOT_claimed=True,
                coefficients_unbounded_in_refuted_questions=True)


def run(screen_path,output,negative_paths=()):
    if output.exists():raise ValueError('fresh finite-inventory closure required')
    screen,source,anchors,refs,checked,digest=inputs(screen_path.as_posix(),[p.as_posix()for p in negative_paths])
    questions=[];raw_readouts=[]
    for index,(question,row)in enumerate(zip(screen['question_inventory'],screen['records'])):
        proof=dict(question_index=index,representative_gauge=canonical_decoder_witness(question['chart']))
        if(row.get('mandatory_audit')or{}).get('proof')is not None:
            proof['exclusion_kind']='replayed_mandatory_zero_refutation'
        else:
            anchor=anchors.get(question['geometry_key'])
            if anchor is None:raise ValueError('unresolved question prevents finite closure')
            proof.update(exclusion_kind='replayed_native_ANY_refutation',negative_anchor=anchor,
                negative_anchor_gauge=canonical_decoder_witness(anchor_chart(anchor)))
        questions.append(proof)
    owners={raw_index:i for i,q in enumerate(screen['question_inventory'])for raw_index in q['equivalent_inventory_indices']}
    for index,item in enumerate(source['window_inventory']):
        raw_readouts.append(dict(inventory_index=index,question_index=owners[index],
                                gauge=canonical_decoder_witness(item['chart'])))
    report=dict(format='cryptoqubo.complete-retained-window-closure.v1',
        status='finite_retained_decoder_inventory_exactly_excluded',
        screen=dict(path=screen_path.as_posix(),sha256=digest),
        additional_negative_sources=[p.as_posix()for p in negative_paths],verified_negative_sources=refs,
        questions=questions,raw_readouts=raw_readouts,
        scope='Only the exact retained window inventory; NOT all width11 encodings, arbitrary radices or all coordinate functions',
        public_catalog_mutated=False,uniform_linear_recurrence_proved=False)
    report['independent_replay']=replay(report);atomic_json(output,report)
    print('EXACT_FINITE_CLOSURE',report['independent_replay'],flush=True);return report


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--screen',type=Path,required=True)
    p.add_argument('--output',type=Path,required=True);p.add_argument('--negative-sources',type=Path,nargs='*',default=[])
    a=p.parse_args();run(a.screen,a.output,a.negative_sources)
