"""Derive sound PARTIAL QUBOs by wiring a decoder-zero state to a live bit.

The source must have an independently certified nonnegative QUBO. An exact
integer-root pullback followed by a literal restriction adds no variables.
It is NOT a complete leaf: missing inverse-prefix groups must still be filled.
This grammar retains only the inherited witnesses consistent with that wire.
"""
from pathlib import Path
import argparse, hashlib, json, sys, time

ROOT=Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:sys.path.insert(0,str(ROOT))

from sat_qubo.integer_qubo_rechart import boolean_root_coordinate_pullback,permute_qubo_coordinates
from sat_qubo.shared_inverse_leaf import restrict_coefficients
from scripts.polish_streaming_fixed_leaf import atomic_json
from scripts.rechart_collective_release_states import transform_word
from scripts.search_port_root_master import load_case
from scripts.verify_collective_release_rechart import verify_record


def evaluate(q,word,n):
    value=q[-1]+sum(q[i]*(word>>i&1) for i in range(n));index=n
    for i in range(n):
        for j in range(i+1,n):
            value+=q[index]*(word>>i&1)*(word>>j&1);index+=1
    return value


def wire_words(source_case,record,axis,phase):
    """Exactly those inherited projected witnesses satisfying the proposed wire."""
    n=record['case']['width'];d=record['derivations'][0]
    if (source_case['width']!=n+1 or len(d['retired_axes'])!=1 or len(d['forms'])!=1
            or type(axis) is not int or not 0<=axis<n or phase not in (0,1)):
        raise ValueError('one native-state retirement and a bounded literal wire required')
    order=(*d['kept_old_axes'],*d['retired_axes'])
    mapped=tuple(transform_word(w,d['pivots'],d['forms'],order) for w in source_case['selected'])
    if len(set(mapped))!=len(mapped):raise ValueError('unimodular map lost a source witness')
    projected={w&((1<<n)-1) for w in mapped}
    if projected!=set(record['case']['selected']):raise ValueError('different inherited projected teacher')
    kept=tuple(sorted(w&((1<<n)-1) for w in mapped if (w>>n&1)==((w>>axis&1)^phase)))
    if len(set(kept))!=len(kept):raise ValueError('wire restriction collapsed distinct required witnesses')
    return kept


def run(source,reference,output):
    started=time.monotonic();data=json.loads(source.read_text());base,q=load_case(reference)
    if base!=data['source_case']:raise ValueError('root geometries refer to a different source')
    proof=json.loads(reference.read_text());audit=proof['native_audit']
    if audit['status']!='verified' or set(audit['all_zero_words'])!=set(base['selected']):
        raise ValueError('an exact complete source zero certificate is required')
    slices=[]
    for k,record in enumerate(data['cases']):
        d=record['derivations'][0];forms=d['forms'];verify_record(base,forms,record)
        if len(forms)!=1 or len(d['retired_axes'])!=1:raise ValueError('finite single-root retirement grammar required')
        c,row=forms[0];pulled,transfer=boolean_root_coordinate_pullback(q,d['pivots'][0],row,c)
        full=permute_qubo_coordinates(pulled,(*d['kept_old_axes'],*d['retired_axes']));n=record['case']['width']
        candidates=[]
        for axis in range(n):
            for phase in (0,1):
                kept=wire_words(base,record,axis,phase)
                aliases=tuple((i,0,1) for i in range(n))+((axis,phase,1-2*phase),)
                partial=restrict_coefficients(full,aliases,n)
                if any(evaluate(partial,w,n)!=0 for w in kept):raise ValueError('wire slice lost a matched source zero')
                candidates.append(dict(case_index=k,axis=axis,phase=phase,matched_zero_words=kept,
                    missing_inherited_words=len(base['selected'])-len(kept),partial_coefficients=partial,
                    partial_maxQ=max(map(abs,partial[:-1])),partial_nnz=sum(bool(v) for v in partial[:-1]),
                    partial_L1=sum(map(abs,partial[:-1])),algebraic_transfer=transfer))
        best=max(len(c['matched_zero_words']) for c in candidates)
        slices.extend(c for c in candidates if len(c['matched_zero_words'])==best)
    slices.sort(key=lambda c:(c['missing_inherited_words'],c['partial_maxQ'],c['partial_nnz'],c['partial_L1'],c['case_index'],c['axis'],c['phase']))
    result=dict(format='cryptoqubo.literal-wire-retirement-slices.v1',status='sound_PARTIAL_QUBOs_NOT_complete_leaves',
        source_sha256=hashlib.sha256(source.read_bytes()).hexdigest(),reference_sha256=hashlib.sha256(reference.read_bytes()).hexdigest(),
        source=source.as_posix(),reference=reference.as_posix(),slices=slices,
        physical_auxiliaries_added=0,uniform_recurrence_proved=False,public_catalog_mutated=False,
        full_native_cube_enumerated_by_this_builder=False,seconds=time.monotonic()-started)
    atomic_json(output,result)
    print(dict(status=result['status'],slices=len(slices),matched_counts=sorted({len(s['matched_zero_words']) for s in slices}),seconds=result['seconds']),flush=True)
    return result


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for name in ('source','reference','output'):p.add_argument('--'+name,type=Path,required=True)
    a=p.parse_args();run(a.source,a.reference,a.output)
